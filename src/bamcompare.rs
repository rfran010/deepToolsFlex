use crate::calc::{calc_ratio, median};
use crate::covcalc::{
    Region, TempZip, align_region_bins, bam_normalization_stats, bam_pileup, full_binned_total,
    parse_regions, region_divider,
};
use crate::filehandler::{bam_ispaired, is_bed_or_gtf, read_bedfile, write_covfile};
use crate::filtering::Alignmentfilters;
use crate::normalization::scale_factor_bamcompare;
use bigtools::Value;
use itertools::Itertools;
use pyo3::prelude::*;
use pyo3::types::PyList;
use rayon::ThreadPoolBuilder;
use rayon::prelude::*;
use std::fs::File;
use std::io::BufReader;
use std::io::prelude::*;
use tempfile::TempPath;

#[pyfunction(signature = (
    bamifile1, bamifile2, ofile, ofiletype, norm, effective_genome_size, scalefactorsmethod,
    given_sf1, given_sf2, operation, pseudocount1, pseudocount2, extendreads, extendreadslen,
    centerreads, blacklist, minmappingquality, samflaginclude, samflagexclude, minfraglen,
    maxfraglen, nproc, _ignorechr, skip_non_covered_regions, skip_zero_over_zero, binsize,
    smoothlength, supregion, verbose, collapse, transform, transform_pseudocount, absolutely_not=false
))]
pub fn r_bamcompare(
    py: Python,
    // input and output
    bamifile1: &str, // input bamfile 1
    bamifile2: &str, // input bamfile 2
    ofile: &str,     // output file
    ofiletype: &str, // ouput file type, bedgraph or bigwig
    // norm options
    norm: &str,
    effective_genome_size: u64,
    scalefactorsmethod: &str,
    given_sf1: Option<f32>,
    given_sf2: Option<f32>,
    operation: &str,
    pseudocount1: f32,
    pseudocount2: f32,
    // filtering options
    extendreads: bool,   // if 0, no extension
    extendreadslen: u32, // length of extension (0 if PE or if not extending)
    centerreads: bool,
    blacklist: &str,       // path to blacklist filename, or 'None'
    minmappingquality: u8, //
    samflaginclude: u16,
    samflagexclude: u16,
    minfraglen: u32,
    maxfraglen: u32,
    nproc: usize,
    _ignorechr: Py<PyList>,
    skip_non_covered_regions: bool,
    skip_zero_over_zero: bool,
    binsize: u32,
    smoothlength: u32,
    supregion: &str,
    verbose: bool,
    collapse: bool,
    transform: &str,
    transform_pseudocount: &str,
    absolutely_not: bool,
) -> PyResult<()> {
    let ispe1 = bam_ispaired(bamifile1);
    let ispe2 = bam_ispaired(bamifile2);

    if verbose {
        println!("Sample1: {} is-paired: {}", bamifile1, ispe1);
        println!("Sample2: {} is-paired: {}", bamifile2, ispe2);
    }
    let ignorechr: Vec<String> = _ignorechr
        .extract(py)
        .expect("Failed to retrieve ignorechr.");

    // Parse regions & calculate coverage. Note that
    let (mut regions, chromsizes) = parse_regions(supregion, vec![bamifile1, bamifile2])
        .map_err(pyo3::exceptions::PyValueError::new_err)?;
    let requested_range = (supregion != "None").then(|| {
        let region = &mut regions[0];
        let length = chromsizes[&region.chrom];
        align_region_bins(region, binsize, length, smoothlength)
    });
    let regionblocks = region_divider(&regions);

    // If there is a blacklist, read it.
    let mut blacklistregions: Option<Vec<Region>> = None;
    if blacklist != "None" {
        // Check if it's a bed or gtf file
        let isbed = is_bed_or_gtf(blacklist)?;
        match isbed.as_str() {
            "gtf" => panic!("Error: Please provide a bed file for the blacklist."),
            "bed" => {
                let (bls, _) = read_bedfile(&blacklist.to_string(), false, &chromsizes)?;
                blacklistregions = Some(bls);
            }
            _ => panic!("Error: Cannot determine filetype of blacklist file."),
        }
    }
    //
    // Set alignment filters
    let mut filter1 = Alignmentfilters::new(
        blacklistregions,
        Some(minmappingquality),
        Some(samflaginclude),
        Some(samflagexclude),
        Some(minfraglen),
        Some(maxfraglen),
        None, // No MNase mode.
        None, // No offset
        None, // No strand filtering.
        Some(extendreads),
        Some(extendreadslen),
        Some(centerreads),
    );
    let mut filter2 = filter1.clone();
    if filter1.extendreads && filter1.extendreadslen == 0 && !ispe1 {
        panic!(
            "Error: Extendreads is set, but not to a specific length (and library is single end). Specify the length with the --extendReads parameter."
        );
    }
    if filter2.extendreads && filter2.extendreadslen == 0 && !ispe2 {
        panic!(
            "Error: Extendreads is set, but not to a specific length (and library is single end). Specify the length with the --extendReads parameter."
        );
    }
    let infer_extension = filter1.extendreads && filter1.extendreadslen == 0;
    let full_regions = if infer_extension && requested_range.is_some() {
        Some(
            parse_regions("None", vec![bamifile1, bamifile2])
                .map_err(pyo3::exceptions::PyValueError::new_err)?
                .0,
        )
    } else {
        None
    };
    let extension_regions = full_regions.as_ref().unwrap_or(&regions);
    if infer_extension {
        // We need a pass over the bamfile already to get the mean fragment length.
        filter1.set_extendreadslen(bamifile1, nproc, extension_regions);
        if verbose {
            println!(
                "fragment length for read extension set as: {} for bamfile 1",
                filter1.extendreadslen
            );
        }
        filter2.set_extendreadslen(bamifile2, nproc, extension_regions);
        if verbose {
            println!(
                "fragment length for read extension set as: {} for bamfile 2",
                filter2.extendreadslen
            );
        }
    }

    let pool = ThreadPoolBuilder::new()
        .num_threads(nproc)
        .build()
        .unwrap_or_else(|e| {
            panic!(
                "Failed to build a thread pool with {} threads: {}",
                nproc, e
            )
        });

    // Set up the bam files in a Vec.
    let bamfiles: Vec<(&str, bool, &Alignmentfilters)> =
        vec![(bamifile1, ispe1, &filter1), (bamifile2, ispe2, &filter2)];

    let mut covcalcs: Vec<ParsedBamFile> = pool.install(|| {
        bamfiles
            .par_iter()
            .map(|(bamfile, ispe, alfilter)| {
                let (bg, mapped, unmapped, readlen, fraglen, binned_total) = regionblocks
                    .par_iter()
                    .map(|i| {
                        bam_pileup(
                            bamfile,
                            &i,
                            &binsize,
                            &binsize,
                            &ispe,
                            &ignorechr,
                            alfilter,
                            false,
                            false,
                            true,
                            smoothlength,
                            false,
                        )
                    })
                    .reduce(
                        || (vec![], 0, 0, vec![], vec![], 0),
                        |(mut _bg, mut _mapped, mut _unmapped, mut _readlen, mut _fraglen, total),
                         (bg, mapped, unmapped, readlen, fraglen, binned_total)| {
                            _bg.extend(bg);
                            _readlen.extend(readlen);
                            _fraglen.extend(fraglen);
                            _mapped += mapped;
                            _unmapped += unmapped;
                            (_bg, _mapped, _unmapped, _readlen, _fraglen, total + binned_total)
                        },
                    );
                ParsedBamFile {
                    bamfile: bamfile,
                    binned_total,
                    ispe: *ispe,
                    bg: bg,
                    mapped: mapped,
                    unmapped: unmapped,
                    readlen: median(readlen),
                    fraglen: median(fraglen),
                }
            })
            .collect()
    });
    if supregion != "None"
        && given_sf1.is_none()
        && (norm != "None" || scalefactorsmethod == "readCount")
    {
        for (coverage, (_, _, filters)) in covcalcs.iter_mut().zip(&bamfiles) {
            let (mapped, lengths) = bam_normalization_stats(coverage.bamfile, &ignorechr, filters)
                .map_err(pyo3::exceptions::PyValueError::new_err)?;
            coverage.mapped = mapped;
            coverage.readlen = median(lengths);
        }
    }
    if norm == "BPM" && requested_range.is_some() && given_sf1.is_none() {
        let (regions, _) = parse_regions("None", vec![bamifile1, bamifile2])
            .map_err(pyo3::exceptions::PyValueError::new_err)?;
        let blocks = region_divider(&regions);
        for (coverage, (_, paired, filters)) in covcalcs.iter_mut().zip(&bamfiles) {
            coverage.binned_total = pool.install(|| {
                full_binned_total(
                    coverage.bamfile,
                    &blocks,
                    binsize,
                    *paired,
                    &ignorechr,
                    filters,
                )
            });
        }
    }
    // Print out some stats if verbose
    if verbose {
        println!("bamfile\tPE\tmapped\tunmapped\tmed_readlen\tmed_fraglen");
        println!(
            "{}\t{}\t{}\t{}\t{}\t{}",
            covcalcs[0].bamfile,
            covcalcs[0].ispe,
            covcalcs[0].mapped,
            covcalcs[0].unmapped,
            covcalcs[0].readlen,
            covcalcs[0].fraglen
        );
        println!(
            "{}\t{}\t{}\t{}\t{}\t{}",
            covcalcs[1].bamfile,
            covcalcs[1].ispe,
            covcalcs[1].mapped,
            covcalcs[1].unmapped,
            covcalcs[1].readlen,
            covcalcs[1].fraglen
        );
    }
    // Calculate scale factors.
    let sf = if let (Some(given_sf1), Some(given_sf2)) = (given_sf1, given_sf2) {
        if verbose {
            println!("Using given scale factors: {} and {}", given_sf1, given_sf2);
        }
        (given_sf1, given_sf2)
    } else {
        let to_py = |e: crate::normalization::NormalizationError| {
            pyo3::exceptions::PyValueError::new_err(e.to_string())
        };
        let method: crate::normalization::ScaleFactorsMethod =
            scalefactorsmethod.parse().map_err(to_py)?;
        let norm_method: crate::normalization::Normalization = norm.parse().map_err(to_py)?;
        let stats = |i: usize| crate::normalization::SampleStats {
            mapped: covcalcs[i].mapped,
            binned_total: covcalcs[i].binned_total,
            readlen: covcalcs[i].readlen,
        };
        let (sf1, sf2) = scale_factor_bamcompare(
            method,
            [stats(0), stats(1)],
            binsize,
            effective_genome_size,
            norm_method,
        )
        .map_err(to_py)?;
        if verbose {
            println!("scale factor1 = {}, scale factor2 = {}", sf1, sf2);
        }
        (sf1, sf2)
    };

    // Extract both vecs of TempPaths into a single vector
    let its = vec![
        covcalcs[0].bg.drain(..).collect::<Vec<_>>(),
        covcalcs[1].bg.drain(..).collect::<Vec<_>>(),
    ];
    let its: Vec<_> = its.iter().map(|x| x.into_iter()).collect();
    let zips = TempZip { iterators: its };
    let zips_vec: Vec<_> = zips.collect();

    let raw_lines = zips_vec.into_iter().flat_map(|c| {
        let readers: Vec<_> = c
            .into_iter()
            .map(|x| {
                BufReader::new(File::open(&x).unwrap_or_else(|e| {
                    panic!(
                        "Failed to open internal temp bedgraph file '{}': {}",
                        x.display(),
                        e
                    )
                }))
                .lines()
            })
            .collect();
        let temp_zip = TempZip { iterators: readers };
        temp_zip.into_iter().filter_map(move |_l| {
            let mut iter = _l.into_iter();
            let s0 = iter
                .next()
                .expect("Internal temp bedgraph zip is missing a line for bam file 1")
                .expect("Failed to read a line from bam file 1's internal temp bedgraph");
            let s1 = iter
                .next()
                .expect("Internal temp bedgraph zip is missing a line for bam file 2")
                .expect("Failed to read a line from bam file 2's internal temp bedgraph");

            let mut p0 = s0.split('\t');
            let chr0: &str = p0
                .next()
                .unwrap_or_else(|| panic!("Malformed internal bedgraph line (no chrom): '{}'", s0));
            let start0: u32 = p0
                .next()
                .unwrap_or_else(|| panic!("Malformed internal bedgraph line (no start): '{}'", s0))
                .parse()
                .unwrap_or_else(|e| {
                    panic!(
                        "Failed to parse start position in bedgraph line '{}': {}",
                        s0, e
                    )
                });
            let end0: u32 = p0
                .next()
                .unwrap_or_else(|| panic!("Malformed internal bedgraph line (no end): '{}'", s0))
                .parse()
                .unwrap_or_else(|e| {
                    panic!(
                        "Failed to parse end position in bedgraph line '{}': {}",
                        s0, e
                    )
                });
            let cov0: f32 = p0
                .next()
                .unwrap_or_else(|| {
                    panic!("Malformed internal bedgraph line (no coverage): '{}'", s0)
                })
                .parse()
                .unwrap_or_else(|e| {
                    panic!(
                        "Failed to parse coverage value in bedgraph line '{}': {}",
                        s0, e
                    )
                });

            let mut p1 = s1.split('\t');
            let chr1: &str = p1
                .next()
                .unwrap_or_else(|| panic!("Malformed internal bedgraph line (no chrom): '{}'", s1));
            let start1: u32 = p1
                .next()
                .unwrap_or_else(|| panic!("Malformed internal bedgraph line (no start): '{}'", s1))
                .parse()
                .unwrap_or_else(|e| {
                    panic!(
                        "Failed to parse start position in bedgraph line '{}': {}",
                        s1, e
                    )
                });
            let end1: u32 = p1
                .next()
                .unwrap_or_else(|| panic!("Malformed internal bedgraph line (no end): '{}'", s1))
                .parse()
                .unwrap_or_else(|e| {
                    panic!(
                        "Failed to parse end position in bedgraph line '{}': {}",
                        s1, e
                    )
                });
            let cov1: f32 = p1
                .next()
                .unwrap_or_else(|| {
                    panic!("Malformed internal bedgraph line (no coverage): '{}'", s1)
                })
                .parse()
                .unwrap_or_else(|e| {
                    panic!(
                        "Failed to parse coverage value in bedgraph line '{}': {}",
                        s1, e
                    )
                });

            assert_eq!(
                chr0, chr1,
                "Error: Chromosome mismatch in bam files. {} != {}",
                chr0, chr1
            );
            assert_eq!(
                start0, start1,
                "Error: Start position mismatch in bam files. {} != {}",
                start0, start1
            );
            assert_eq!(
                end0, end1,
                "Error: End position mismatch in bam files. {} != {}",
                end0, end1
            );

            if cov0.is_nan() || cov1.is_nan() {
                return Some((
                    chr0.to_string(),
                    Value {
                        start: start0,
                        end: end0,
                        value: f32::NAN,
                    },
                ));
            }
            if skip_zero_over_zero && cov0 == 0.0 && cov1 == 0.0 {
                return None;
            } else if skip_non_covered_regions && cov0 == 0.0 {
                return None;
            } else if skip_non_covered_regions && cov1 == 0.0 {
                return None;
            } else {
                let cov = calc_ratio(
                    cov0,
                    cov1,
                    &sf.0,
                    &sf.1,
                    &pseudocount1,
                    &pseudocount2,
                    operation,
                );
                (!cov.is_nan()).then_some((
                    chr0.to_string(),
                    Value {
                        start: start0,
                        end: end0,
                        value: cov,
                    },
                ))
            }
        })
    });

    let lines: Box<dyn Iterator<Item = (String, Value)>> = if collapse {
        Box::new(raw_lines.coalesce(|p, c| {
            if p.1.value == c.1.value && p.0 == c.0 && p.1.end == c.1.start {
                Ok((
                    p.0,
                    Value {
                        start: p.1.start,
                        end: c.1.end,
                        value: p.1.value,
                    },
                ))
            } else {
                Err((p, c))
            }
        }))
    } else {
        Box::new(raw_lines)
    };
    let lines = lines.filter_map(|(chrom, mut value)| {
        if let Some(bounds) = &requested_range {
            value.start = value.start.max(bounds.start);
            value.end = value.end.min(bounds.end);
        }
        (value.start < value.end).then_some((chrom, value))
    });
    write_covfile(
        lines,
        ofile,
        ofiletype,
        chromsizes,
        transform,
        transform_pseudocount,
        absolutely_not,
    )?;
    Ok(())
}

pub struct ParsedBamFile<'a> {
    pub bamfile: &'a str,
    pub ispe: bool,
    pub bg: Vec<TempPath>,
    pub mapped: u32,
    pub binned_total: u64,
    pub unmapped: u32,
    pub readlen: f32,
    pub fraglen: f32,
}
