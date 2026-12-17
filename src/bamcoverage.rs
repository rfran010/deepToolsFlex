use crate::calc::median;
use crate::covcalc::{
    Region, align_region_bins, bam_normalization_stats, bam_pileup, full_binned_total,
    parse_regions, region_divider,
};
use crate::filehandler::{bam_ispaired, is_bed_or_gtf, read_bedfile, write_covfile};
use crate::filtering::Alignmentfilters;
use crate::normalization::scale_factor;
use bigtools::Value;
use core::panic;
use pyo3::prelude::*;
use pyo3::types::PyList;
use rayon::ThreadPoolBuilder;
use rayon::prelude::*;
use std::fs::File;
use std::io::BufReader;
use std::io::prelude::*;

#[pyfunction(signature = (
    bamifile, ofile, ofiletype, norm, effectivegenomesize, scalefactor, mnase, _offset,
    extendreads, extendreadslen, centerreads, filterrnastrand, blacklist, _ignorechr,
    skipnoncovregions, smoothlength, binsize, minmappingquality, samflaginclude, samflagexclude,
    minfraglen, maxfraglen, nproc, supregion, verbose, collapse, transform, transform_pseudocount,
    absolutely_not=false
))]
pub fn r_bamcoverage(
    py: Python,
    // input and output
    bamifile: &str,  // input bamfile
    ofile: &str,     // output file
    ofiletype: &str, // output file type, bedgraph or bigwig
    // norm options
    norm: &str,               // normalization mode RPKM, CPM, BPM, RPGC
    effectivegenomesize: u64, // default is 0, when not set.
    scalefactor: f32,         // default 1.0
    // processing options
    mnase: bool,
    _offset: Py<PyList>, // list of 2 [offset 5', offset 3'], if no offset is required we have [0, 0]
    extendreads: bool,   // true for extension of reads
    extendreadslen: u32, // if extendreads is set, and SE, this length is used for extension.
    centerreads: bool,   // to center the reads or not.
    filterrnastrand: &str, // forward, reverse or 'None'
    blacklist: &str,     // path to blacklist filename, or 'None'
    _ignorechr: Py<PyList>, // list of chromosomes to ignore. Is empty if none.
    skipnoncovregions: bool,
    smoothlength: u32, // 0 = no smoothing, else it's a strictly larger then binsize
    binsize: u32,
    // filtering options
    minmappingquality: u8, //
    samflaginclude: u16,
    samflagexclude: u16,
    mut minfraglen: u32, // default 0 -> no filter
    mut maxfraglen: u32, // defualt 0 -> no filter
    nproc: usize,
    supregion: &str,
    verbose: bool,
    collapse: bool,
    transform: &str,
    transform_pseudocount: &str,
    absolutely_not: bool,
) -> PyResult<()> {
    let offsetv: Vec<i32> = _offset.extract(py).expect("Failed to retrieve offset");

    let offset = match offsetv.as_slice() {
        [a, b] => (*a, *b),
        _ => panic!(
            "Error: Offset should be a list of 2. Received: {:?}",
            offsetv
        ),
    };

    let ignorechr: Vec<String> = _ignorechr
        .extract(py)
        .expect("Failed to retrieve ignorechr");
    let ispe = bam_ispaired(bamifile);

    // If mnase, library should be PE !
    if mnase && !ispe {
        panic!("Error: MNase-seq requires paired-end data.");
    }
    let norm_method: crate::normalization::Normalization =
        norm.parse()
            .map_err(|e: crate::normalization::NormalizationError| {
                pyo3::exceptions::PyValueError::new_err(e.to_string())
            })?;
    // A preset scale factor (--scaleFactor) does not need the effective genome size.
    if norm_method == crate::normalization::Normalization::Rpgc && effectivegenomesize == 0 {
        return Err(pyo3::exceptions::PyValueError::new_err(
            crate::normalization::NormalizationError::MissingEffectiveGenomeSize.to_string(),
        ));
    }

    if mnase && offset != (0, 0) {
        println!("Warning: Both MNase and offset are set. The offset will be ignored !");
    }
    if offset != (0, 0) {
        if offset.1 > 0 && offset.1 < offset.0 {
            panic!("Right side offset cannot be smaller than the left side offset.");
        }
    }
    if extendreads && extendreadslen == 0 && !ispe {
        panic!(
            "Error: Extendreads is set, but not to a specific length (and library is single end). Specify the length with the --extendReads parameter."
        );
    }
    if centerreads && !extendreads {
        println!(
            "Warning: Centerreads is set, but extendreads is not. Centering will do nothing in this case."
        );
    }

    if verbose {
        println!("Chromosomes to ignore for normalization: {:?}", ignorechr);
    }

    let normalization_fragment_limits = (minfraglen, maxfraglen);
    // if mnase, set the min / max fragment lengths if these are not set.
    if mnase {
        if minfraglen == 0 {
            minfraglen = 130;
        } else if minfraglen != 130 {
            println!(
                "Note that MNase mode is set, but minfraglen is set at {}. Recommended is 130.",
                minfraglen
            );
        }
        if maxfraglen == 0 {
            maxfraglen = 200;
        } else if maxfraglen != 200 {
            println!(
                "Note that MNase mode is set, but maxfraglen is set at {}. Recommended is 200.",
                maxfraglen
            );
        }
        if binsize != 1 {
            println!(
                "Note that MNase mode is set, but binsize is set at {}. Recommended is 1.",
                binsize
            );
        }
    }
    if verbose {
        println!("Sample: {} is-paired: {}", bamifile, ispe);
    }
    // Parse regions & calculate coverage
    let (mut regions, chromsizes) = parse_regions(supregion, vec![bamifile])
        .map_err(pyo3::exceptions::PyValueError::new_err)?;
    let requested_range = (supregion != "None").then(|| {
        let region = &mut regions[0];
        let length = chromsizes[&region.chrom];
        align_region_bins(region, binsize, length, smoothlength)
    });
    let regionblocks = region_divider(&regions);

    // If there is a blacklist, read it.
    let mut backlistregions: Option<Vec<Region>> = None;
    if blacklist != "None" {
        // Check if it's a bed or gtf file
        let isbed = is_bed_or_gtf(blacklist)?;
        match isbed.as_str() {
            "gtf" => panic!("Error: Please provide a bed file for the blacklist."),
            "bed" => {
                let (bls, _) = read_bedfile(&blacklist.to_string(), false, &chromsizes)?;
                backlistregions = Some(bls);
            }
            _ => panic!("Error: Cannot determine filetype of blacklist file."),
        }
    }
    // Set alignment filters
    let mut filters = Alignmentfilters::new(
        backlistregions,
        Some(minmappingquality),
        Some(samflaginclude),
        Some(samflagexclude),
        Some(minfraglen),
        Some(maxfraglen),
        Some(mnase),
        Some(offset),
        Some(filterrnastrand.to_string()),
        Some(extendreads),
        Some(extendreadslen),
        Some(centerreads),
    );
    // If extendreads, extendreadslen & ispe, we need a pass over the bamfile already now to get the mean fraglen.
    if filters.extendreads && filters.extendreadslen == 0 && ispe {
        let full_regions = if requested_range.is_some() {
            Some(
                parse_regions("None", vec![bamifile])
                    .map_err(pyo3::exceptions::PyValueError::new_err)?
                    .0,
            )
        } else {
            None
        };
        filters.set_extendreadslen(bamifile, nproc, full_regions.as_ref().unwrap_or(&regions));
        if verbose {
            println!(
                "fragment length for read extension set as: {}",
                filters.extendreadslen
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
    let (bg, mapped, _unmapped, readlen, fraglen, binned_total) = pool.install(|| {
        regionblocks
            .par_iter()
            .map(|i| {
                bam_pileup(
                    bamifile,
                    &i,
                    &binsize,
                    &binsize,
                    &ispe,
                    &ignorechr,
                    &filters,
                    collapse,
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

                    (
                        _bg,
                        _mapped,
                        _unmapped,
                        _readlen,
                        _fraglen,
                        total + binned_total,
                    )
                },
            )
    });

    let (mapped, readlen) = if norm_method != crate::normalization::Normalization::None
        && (supregion != "None" || mnase)
    {
        let mut normalization_filters = filters.clone();
        (
            normalization_filters.minfraglen,
            normalization_filters.maxfraglen,
        ) = normalization_fragment_limits;
        bam_normalization_stats(bamifile, &ignorechr, &normalization_filters)
            .map_err(pyo3::exceptions::PyValueError::new_err)?
    } else {
        (mapped, readlen)
    };
    let mut readlen = median(readlen);
    if filters.extendreads {
        if verbose {
            println!(
                "extend reads option on, overriding readlen from {} to {}",
                readlen, filters.extendreadslen
            );
        }
        readlen = filters.extendreadslen as f32;
    }
    let fraglen = median(fraglen);
    if verbose {
        println!("Read stats with ignorechr: {:?}", ignorechr);
        println!("Mapped: {} Unmapped: {}", mapped, _unmapped);
        println!("Readlen: {}, Fraglen: {}", readlen, fraglen);
    }

    let preset = if scalefactor != 1.0 {
        Some(scalefactor)
    } else {
        None
    };
    let binned_total = if norm_method == crate::normalization::Normalization::Bpm
        && requested_range.is_some()
    {
        let (regions, _) = parse_regions("None", vec![bamifile])
            .map_err(pyo3::exceptions::PyValueError::new_err)?;
        let blocks = region_divider(&regions);
        pool.install(|| full_binned_total(bamifile, &blocks, binsize, ispe, &ignorechr, &filters))
    } else {
        binned_total
    };
    let sf = scale_factor(
        norm_method,
        mapped,
        binned_total,
        binsize,
        effectivegenomesize,
        readlen,
        preset,
    )
    .map_err(|e| pyo3::exceptions::PyValueError::new_err(e.to_string()))?;
    if verbose {
        println!("Scale factor: {}", sf);
    }

    // Create output stream
    let lines = bg.into_iter().flat_map(|bg| {
        let reader = BufReader::new(File::open(&bg).unwrap_or_else(|e| {
            panic!(
                "Failed to open internal temp bedgraph file '{}': {}",
                bg.display(),
                e
            )
        }));
        reader.lines().filter_map(|l| {
            let l = l.expect("Failed to read a line from internal temp bedgraph file");
            let fields: Vec<&str> = l.split('\t').collect();
            if skipnoncovregions && fields[3] == "0" {
                None
            } else {
                Some((
                    fields[0].to_string(),
                    Value {
                        start: fields[1].parse::<u32>().unwrap_or_else(|e| {
                            panic!(
                                "Failed to parse start position in bedgraph line '{}': {}",
                                l, e
                            )
                        }),
                        end: fields[2].parse::<u32>().unwrap_or_else(|e| {
                            panic!(
                                "Failed to parse end position in bedgraph line '{}': {}",
                                l, e
                            )
                        }),
                        value: fields[3].parse::<f32>().unwrap_or_else(|e| {
                            panic!(
                                "Failed to parse coverage value in bedgraph line '{}': {}",
                                l, e
                            )
                        }) * sf,
                    },
                ))
            }
        })
    });
    if verbose {
        println!("Writing output to: {}", ofile);
    }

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
