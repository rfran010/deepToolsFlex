use crate::calc::{
    max_float, mean_float, median_float, min_float, scale_signal_percent, sum_float,
    warn_zero_minimum,
};
use crate::covcalc::{Bin, Gtfparse, Region, Scalingregions};
use crate::filehandler::{
    FileHandlerError, bwintervals, chrombounds_from_bw, chromosome_aliases, is_bed_or_gtf,
    read_bedfile, read_grouped_bedfile, read_gtffile,
};
use crate::filtering::BlacklistIndex;
use crate::matrix::header::header_matrix;
use crate::matrix::writer::{write_matrix, write_matrix_values, write_sorted_regions_bed};
use itertools::Itertools;
use pyo3::prelude::*;
use pyo3::types::PyList;
use rayon::ThreadPoolBuilder;
use rayon::prelude::*;
use std::collections::{HashMap, HashSet};
use std::path::Path;
use std::sync::Arc;

#[derive(Clone, Copy, Debug)]
enum SignalKind {
    Unstranded,
    Combined,
    Sense,
    Antisense,
}

#[derive(Clone, Debug)]
struct SignalSample {
    label: String,
    parent_index: usize,
    group_index: usize,
    unstranded: Vec<String>,
    plus: Vec<String>,
    minus: Vec<String>,
    kind: SignalKind,
}

#[derive(Clone, Copy, Debug)]
struct ValuePolicy {
    use_absolute: bool,
}

#[derive(Clone, Copy, Debug)]
struct TransformParameters {
    method: &'static str,
    pseudocount: f32,
    mean: f32,
    standard_deviation: f32,
    minimum: f32,
    maximum: f32,
    anchor_zero: bool,
}

#[pyfunction(signature = (
    mode, regionlis, signallis, signalpluslis, signalminuslis, replicatesummary,
    strandsummary, replicatevariation, sense, antisense, absolutevalues, nonegation,
    transform, transformpseudocount, transformscope, sampleslabel, samplegroupindices,
    upstream, downstream,
    unscaled5prime, unscaled3prime, regionbodylength, binsize, missingdatazero, metagene,
    txnid, exonid, txniddesignator, scale, nanafterend, skipzeros, minthresh, maxthresh,
    blacklist, averagetypebins, sortregions, sortusing, sortusingsamples, referencepoint,
    nproc, verbose, ofile, outfilenamematrix, outfilenamevariation, outfilesortedregions,
    startlabel, endlabel, regionslabel=None, transformgroups=None
))]
pub fn r_computematrix(
    py: Python,
    mode: &str,                 // reference-point or scale-regions
    regionlis: Py<PyList>,      // python list of region files (bed or gtf)
    signallis: Py<PyList>,      // unstranded samples containing replicate paths
    signalpluslis: Py<PyList>,  // plus-strand samples containing replicate paths
    signalminuslis: Py<PyList>, // minus-strand samples containing replicate paths
    replicatesummary: &str,     // none, mean, or sum replicate handling
    strandsummary: &str,        // mean or sum plus/minus aggregation
    replicatevariation: &str,   // none, sd, or sem
    sense: bool,
    antisense: bool,
    absolutevalues: &str, // auto, always, or never
    nonegation: bool,
    transform: &str,
    transformpseudocount: &str,
    transformscope: &str,
    sampleslabel: Py<PyList>, // python list of sample labels, if empty, use bigwig file names.
    samplegroupindices: Py<PyList>, // source sample group for each replicate-expanded sample.
    upstream: u32,            // upstream region to consider
    downstream: u32,          // downstream region to consider
    unscaled5prime: u32, // unscaled region 5' of the anchorpoint, only used in scale-regions mode.
    unscaled3prime: u32, // unscaled region 3' of the anchorpoint, only used in scale-regions mode.
    regionbodylength: u32, // length of the region body (after scaling), only used in scale-regions mode.
    binsize: u32,          // binsize to use for the matrix
    missingdatazero: bool, // Encode missing data as 0. Default is false (and will be encoded as NA).
    metagene: bool,        // If set, 'exons' are stitched together to form a metagene
    txnid: &str,           // transcript id to use when parsing GTF file
    exonid: &str,          // exon id to use when parsing GTF file
    txniddesignator: &str, // designator to use when parsing GTF file
    scale: f32,            // scaling factor for writing out values. default is 1.0 (no scaling)
    nanafterend: bool,     // end regions will treated as nans. Default is false.
    skipzeros: bool,       // skip regions with all zeros. Default is false.
    minthresh: Option<f32>, // minimum threshold to keep a region
    maxthresh: Option<f32>, // maximum threshold to keep a region
    blacklist: &str,       // path to blacklist BED file, or "None"
    averagetypebins: &str, // operation to summarize values over bins. Default is mean.
    sortregions: &str, // either ascend, descend or keep. Default is keep (and ignores sortusing).
    sortusing: &str, // metric to sort on. Either mean median max min sum region_length. Default is mean.
    sortusingsamples: Py<PyList>, // list of samples to sort on. If empty, use all samples.
    referencepoint: &str, // reference point to use. Either TSS, TES or center. Default is TSS. Only used in reference-point mode.
    nproc: usize,         // number of threads.
    verbose: bool,        // verbose output.
    ofile: &str,          // npz file to write to.
    outfilenamematrix: Option<String>, // optional raw matrix tab output file
    outfilenamevariation: Option<String>, // optional replicate variation matrix
    outfilesortedregions: Option<String>, // optional sorted/filtered BED output file
    startlabel: Option<String>, // label for start of region (default "TSS")
    endlabel: Option<String>, // label for end of region (default "TES")
    regionslabel: Option<Vec<String>>,
    transformgroups: Option<Vec<String>>,
) -> PyResult<()> {
    // Extract the bed and bigwig files from pyList to Vec.
    let region_files: Vec<String> = regionlis
        .extract(py)
        .expect("Failed to retrieve bed files.");

    let signal_groups: Vec<Vec<String>> = signallis
        .extract(py)
        .expect("Failed to retrieve unstranded signal groups.");
    let plus_groups: Vec<Vec<String>> = signalpluslis
        .extract(py)
        .expect("Failed to retrieve plus-strand signal groups.");
    let minus_groups: Vec<Vec<String>> = signalminuslis
        .extract(py)
        .expect("Failed to retrieve minus-strand signal groups.");

    let mut samples_label: Vec<String> = sampleslabel
        .extract(py)
        .expect("Failed to retrieve samples label.");
    let sample_group_indices: Vec<usize> = samplegroupindices
        .extract(py)
        .expect("Failed to retrieve sample group indices.");

    let sort_using_samples: Vec<u32> = sortusingsamples
        .extract(py)
        .expect("Failed to retrieve the samples to sort on.");
    assert!(["none", "mean", "sum"].contains(&replicatesummary));
    assert!(["mean", "sum"].contains(&strandsummary));
    assert!(["none", "sd", "sem"].contains(&replicatevariation));
    assert!(["auto", "always", "never"].contains(&absolutevalues));
    assert!(["none", "log2", "log10", "zscore", "minmax", "min", "max"].contains(&transform));
    if !["local", "global", "scaleGroups"].contains(&transformscope) {
        return Err(pyo3::exceptions::PyValueError::new_err(
            "Unknown transform scope.",
        ));
    }
    assert!(
        plus_groups.is_empty()
            || minus_groups.is_empty()
            || plus_groups.len() == minus_groups.len(),
        "--signal-plus and --signal-minus must contain the same number of samples."
    );

    let base_sample_count = if !signal_groups.is_empty() {
        signal_groups.len()
    } else {
        plus_groups.len().max(minus_groups.len())
    };
    assert!(
        base_sample_count > 0,
        "No signal files were provided to computeMatrix"
    );
    assert_eq!(
        sample_group_indices.len(),
        base_sample_count,
        "Number of sample group indices does not match number of signal samples."
    );

    // Assert that samples_label equals the biological sample count, before sense/antisense expansion.
    if !samples_label.is_empty() {
        assert_eq!(
            samples_label.len(),
            base_sample_count,
            "Number of sample labels does not match number of signal samples."
        );
    }

    let signal_paths = signal_groups
        .iter()
        .chain(&plus_groups)
        .chain(&minus_groups)
        .flatten()
        .unique();
    let mut chromsizes = HashMap::<String, u32>::new();
    for path in signal_paths {
        for (chrom, length) in chrombounds_from_bw(path) {
            for name in chromosome_aliases(&chrom) {
                chromsizes
                    .entry(name)
                    .and_modify(|old| *old = (*old).max(length))
                    .or_insert(length);
            }
        }
    }
    // compute number of columns
    let bpsum = &upstream + &downstream + &unscaled5prime + &unscaled3prime + &regionbodylength;

    // region / binsize divisibility validation
    assert!(
        regionbodylength % binsize == 0,
        "The --regionBodyLength has to be a multiple of --binSize."
    );
    assert!(
        downstream % binsize == 0,
        "Length of region after the body has to be a multiple of --binSize."
    );
    assert!(
        upstream % binsize == 0,
        "Length of region before the body has to be a multiple of --binSize."
    );
    assert!(
        unscaled5prime % binsize == 0,
        "Length of the unscaled 5 prime region has to be a multiple of --binSize."
    );
    assert!(
        unscaled3prime % binsize == 0,
        "Length of the unscaled 3 prime region has to be a multiple of --binSize."
    );

    // Reference-point validation
    let valid_referencepoint = if mode == "reference-point" {
        assert!(
            ["TSS", "TES", "center"].contains(&referencepoint),
            "referencepoint must be one of 'TSS', 'TES', or 'center'. Got '{}'",
            referencepoint
        );
        referencepoint.to_string()
    } else {
        String::new()
    };

    // nanAfterEnd validation only valid in reference-point mode
    if mode != "reference-point" {
        assert!(
            !nanafterend,
            "--nanAfterEnd is only valid in reference-point mode."
        )
    }

    // If there is a blacklist, read it and build an index.
    let blacklist_index: Option<Arc<BlacklistIndex>> = if blacklist != "None" {
        let isbed = is_bed_or_gtf(blacklist)?;
        match isbed.as_str() {
            "gtf" => panic!("Error: Please provide a bed file for the blacklist."),
            "bed" => {
                let (bls, _) = read_bedfile(&blacklist.to_string(), false, &chromsizes)?;
                let idx = BlacklistIndex::from_regions(&bls);
                Some(Arc::new(idx))
            }
            _ => panic!("Error: Cannot determine filetype of blacklist file."),
        }
    } else {
        None
    };

    // Get the 'basepaths' of the bed files to use as labels later on
    let mut regionlabels: Vec<String> = Vec::new();
    for bed in region_files.iter() {
        let entryname = Path::new(bed)
            .file_stem()
            .unwrap_or_else(|| {
                panic!(
                    "Could not determine a file stem/label for region file '{}'",
                    bed
                )
            })
            .to_string_lossy()
            .into_owned();
        regionlabels.push(entryname);
    }
    if let Some(labels) = regionslabel {
        if labels.len() != region_files.len()
            || labels
                .iter()
                .any(|label| label.trim().is_empty() || label.chars().any(|ch| ch.is_control()))
        {
            return Err(pyo3::exceptions::PyValueError::new_err(
                "--regionsLabel requires one nonempty label per region file, without control characters",
            ));
        }
        regionlabels = labels;
    }
    if samples_label.is_empty() {
        for index in 0..base_sample_count {
            let path = if !signal_groups.is_empty() {
                signal_groups[index].first()
            } else {
                plus_groups
                    .get(index)
                    .and_then(|group| group.first())
                    .or_else(|| minus_groups.get(index).and_then(|group| group.first()))
            }
            .unwrap_or_else(|| panic!("Signal sample {} has no plus or minus files", index + 1));
            let entryname = Path::new(path)
                .file_stem()
                .unwrap_or_else(|| {
                    panic!(
                        "Could not determine a sample label for signal file '{}'",
                        path
                    )
                })
                .to_string_lossy()
                .into_owned();
            samples_label.push(entryname);
        }
    }

    let mut signal_samples: Vec<SignalSample> = Vec::new();
    if !signal_groups.is_empty() {
        for (index, group) in signal_groups.iter().enumerate() {
            signal_samples.push(SignalSample {
                label: samples_label[index].clone(),
                parent_index: index,
                group_index: sample_group_indices[index],
                unstranded: group.clone(),
                plus: Vec::new(),
                minus: Vec::new(),
                kind: SignalKind::Unstranded,
            });
        }
    } else {
        for index in 0..base_sample_count {
            let plus = plus_groups.get(index).cloned().unwrap_or_default();
            let minus = minus_groups.get(index).cloned().unwrap_or_default();
            let base_label = &samples_label[index];
            if sense {
                signal_samples.push(SignalSample {
                    label: if antisense {
                        format!("{}_sense", base_label)
                    } else {
                        base_label.clone()
                    },
                    parent_index: index,
                    group_index: sample_group_indices[index],
                    unstranded: Vec::new(),
                    plus: plus.clone(),
                    minus: minus.clone(),
                    kind: SignalKind::Sense,
                });
            }
            if antisense {
                signal_samples.push(SignalSample {
                    label: if sense {
                        format!("{}_antisense", base_label)
                    } else {
                        base_label.clone()
                    },
                    parent_index: index,
                    group_index: sample_group_indices[index],
                    unstranded: Vec::new(),
                    plus: plus.clone(),
                    minus: minus.clone(),
                    kind: SignalKind::Antisense,
                });
            }
            if !sense && !antisense {
                signal_samples.push(SignalSample {
                    label: base_label.clone(),
                    parent_index: index,
                    group_index: sample_group_indices[index],
                    unstranded: Vec::new(),
                    plus,
                    minus,
                    kind: SignalKind::Combined,
                });
            }
        }
    }
    let output_sample_count = signal_samples.len();
    let transform_groups = transformgroups.as_deref().unwrap_or_default();
    if transformscope == "scaleGroups" && transform_groups.len() != output_sample_count {
        return Err(pyo3::exceptions::PyValueError::new_err(
            "Grouped transformation requires one resolved scale group per output sample.",
        ));
    }
    assert!(
        sort_using_samples.len() <= output_sample_count,
        "Number of samples to sort on is larger than number of output samples."
    );
    let output_labels = signal_samples
        .iter()
        .map(|sample| sample.label.clone())
        .collect();
    // Define the scaling regions in a struct
    let mut scale_regions = Scalingregions {
        upstream: upstream,
        downstream: downstream,
        unscaled5prime: unscaled5prime,
        unscaled3prime: unscaled3prime,
        regionbodylength: regionbodylength,
        binsize: binsize,
        cols_expected: ((output_sample_count * bpsum as usize) / binsize as usize),
        bpsum: bpsum,
        missingdata_as_zero: missingdatazero,
        scale: scale,
        nan_after_end: nanafterend,
        skipzero: skipzeros,
        minthresh: minthresh,
        maxthresh: maxthresh,
        referencepoint: valid_referencepoint,
        mode: mode.to_string(),
        bwfiles: output_sample_count,
        avgtype: averagetypebins.to_string(),
        verbose: verbose,
        proc_number: nproc,
        regionlabels: regionlabels,
        bwlabels: output_labels,
        startlabel: startlabel.unwrap_or_else(|| "TSS".to_string()),
        endlabel: endlabel.unwrap_or_else(|| "TES".to_string()),
        sample_kinds: signal_samples
            .iter()
            .map(|sample| {
                match sample.kind {
                    SignalKind::Unstranded => "unstranded",
                    SignalKind::Combined => "combined",
                    SignalKind::Sense => "sense",
                    SignalKind::Antisense => "antisense",
                }
                .to_string()
            })
            .collect(),
        sample_parent_indices: signal_samples
            .iter()
            .map(|sample| sample.parent_index)
            .collect(),
        sample_group_indices: signal_samples
            .iter()
            .map(|sample| sample.group_index)
            .collect(),
        replicate_summary: replicatesummary.to_string(),
        strand_summary: strandsummary.to_string(),
        absolute_values: absolutevalues.to_string(),
        antisense_negated: !nonegation,
        transform: transform.to_string(),
        transform_pseudocount: transformpseudocount.to_string(),
        transform_scope: transformscope.to_string(),
    };
    let gtfparse = Gtfparse {
        metagene: metagene,
        txnid: txnid.to_string(),
        exonid: exonid.to_string(),
        txniddesignator: txniddesignator.to_string(),
    };
    if verbose {
        println!("Region files: {:?}", &region_files);
        println!("Signal samples: {:?}", &signal_samples);
        println!("Samples labels: {:?}", scale_regions.bwlabels);
        println!("Sort using samples: {:?}", &sort_using_samples);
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

    // Parse regions from bed files. Note that we retain the name of the bed file (in case there are more then 1)
    // Additionaly, score and strand are also retained, if it's a 3-column bed file we just fill in '.'
    let mut regions: Vec<Region> = Vec::new();
    // Pre-allocate capacity for regions to avoid multiple reallocations
    let total_regions_estimate = region_files
        .iter()
        .map(|r| {
            let ftype = is_bed_or_gtf(r)?;
            Ok(match ftype.as_str() {
                "gtf" => 1000, // rough estimate for GTF files
                "bed" => 1000, // rough estimate for BED files
                _ => 0,
            })
        })
        .collect::<Result<Vec<usize>, FileHandlerError>>()?
        .into_iter()
        .sum::<usize>();

    regions.reserve(total_regions_estimate);

    // Collect region data in parallel and then merge
    let region_data: Vec<_> = region_files
        .par_iter()
        .map(|path| match is_bed_or_gtf(path)?.as_str() {
            "gtf" => {
                let (regions, (_, entries)) = read_gtffile(path, &gtfparse, &chromsizes)?;
                Ok((regions, vec![(String::new(), entries as usize)]))
            }
            "bed" => read_grouped_bedfile(path, metagene, &chromsizes, true),
            _ => Err(FileHandlerError::InvalidBed { line: path.clone() }),
        })
        .collect::<Result<Vec<_>, FileHandlerError>>()?;

    let file_labels = std::mem::take(&mut scale_regions.regionlabels);
    let mut group_of_region = Vec::new();
    for ((file_regions, boundaries), file_label) in region_data.into_iter().zip(file_labels) {
        let mut previous_end = 0;
        for (label, end) in boundaries {
            let group = scale_regions.regionlabels.len();
            scale_regions.regionlabels.push(if label.is_empty() {
                file_label.clone()
            } else {
                label
            });
            group_of_region.extend(std::iter::repeat_n(group, end - previous_end));
            previous_end = end;
        }
        regions.extend(file_regions);
    }

    if regions.is_empty() {
        return Err(pyo3::exceptions::PyValueError::new_err(
            "No regions match any signal chromosome. Check region coordinates and reference genome.",
        ));
    }

    if sense || antisense {
        let mut skipped = vec![0usize; scale_regions.regionlabels.len()];
        let mut kept_regions = Vec::with_capacity(regions.len());
        let mut kept_groups = Vec::with_capacity(group_of_region.len());
        for (region, group_idx) in regions.into_iter().zip(group_of_region.into_iter()) {
            if region.strand == "." {
                skipped[group_idx] += 1;
            } else {
                kept_regions.push(region);
                kept_groups.push(group_idx);
            }
        }
        regions = kept_regions;
        group_of_region = kept_groups;
        for (group_idx, count) in skipped.into_iter().enumerate() {
            if count > 0 {
                eprintln!(
                    "WARNING: Skipped {} regions without an explicit strand in {} because sense/antisense mapping requires '+' or '-'.",
                    count, scale_regions.regionlabels[group_idx]
                );
            }
        }
    }

    // Define slop regions, which contain the actual 'bins' to query the bigwig files.
    let slopregions = pool.install(|| {
        regions
            .par_iter()
            .map(|region| slop_region(&region, &scale_regions, &chromsizes))
            .collect::<Vec<_>>()
    });

    // Discriminate between reference-point and scale-regions mode.

    let signal_files: Vec<String> = signal_samples
        .iter()
        .flat_map(|sample| {
            sample
                .unstranded
                .iter()
                .chain(sample.plus.iter())
                .chain(sample.minus.iter())
        })
        .unique()
        .cloned()
        .collect();
    let filtering_rows = skipzeros || minthresh.is_some() || maxthresh.is_some();
    let magnitudes_before_binning = transform != "none" && absolutevalues != "never";
    let track_bins = pool.install(|| {
        signal_files
            .par_iter()
            .map(|path| {
                let values = bwintervals(
                    path,
                    &regions,
                    &slopregions,
                    &scale_regions,
                    blacklist_index.as_deref(),
                    magnitudes_before_binning,
                    filtering_rows && magnitudes_before_binning,
                );
                (path.clone(), values)
            })
            .collect::<Vec<_>>()
    });
    let mut file_matrices = HashMap::new();
    let mut raw_matrices = HashMap::new();
    let mut signs = HashMap::new();
    for (path, bins) in track_bins {
        if let Some(raw) = bins.raw_values {
            raw_matrices.insert(path.clone(), raw);
        }
        signs.insert(path.clone(), (bins.has_positive, bins.has_negative));
        file_matrices.insert(path, bins.values);
    }
    let value_policies = build_value_policies(&signal_samples, &signs, absolutevalues, nonegation);
    let width = scale_regions.cols_expected / scale_regions.bwfiles;
    let aggregate = |tracks, variation| {
        pool.install(|| {
            aggregate_signal_matrices(
                &signal_samples,
                &regions,
                tracks,
                &value_policies,
                replicatesummary,
                strandsummary,
                variation,
                width,
            )
        })
    };
    let (mut matrix, variation_matrix) = aggregate(&file_matrices, replicatevariation);
    let keep_indices: Vec<usize> = if filtering_rows {
        let raw_matrix;
        let filter_matrix = if magnitudes_before_binning {
            raw_matrix = aggregate(&raw_matrices, "none").0;
            &raw_matrix
        } else {
            &matrix
        };
        filter_matrix
            .iter()
            .enumerate()
            .filter_map(|(index, row)| (!should_skip_row(row, &scale_regions)).then_some(index))
            .collect()
    } else {
        (0..regions.len()).collect()
    };
    if keep_indices.is_empty() && filtering_rows {
        return Err(pyo3::exceptions::PyValueError::new_err(
            "All regions were removed by --skipZeros or matrix thresholds.",
        ));
    }
    if transform != "none" {
        let parameters = build_transform_parameters(
            &signal_samples,
            &matrix,
            &keep_indices,
            width,
            transform,
            transformpseudocount,
            transformscope,
            transform_groups,
            nonegation,
        );
        if parameters.iter().any(|parameters| {
            parameters.anchor_zero && parameters.maximum > 0.0 && parameters.pseudocount <= 0.0
        }) {
            return Err(pyo3::exceptions::PyValueError::new_err(
                "Stranded log transformations require a positive --transform-pseudocount (use 'auto' or FLOAT > 0).",
            ));
        }
        for &index in &keep_indices {
            for (sample_index, (bins, params)) in matrix[index]
                .chunks_exact_mut(width)
                .zip(&parameters)
                .enumerate()
            {
                for value in bins {
                    *value = transform_value(*value, params);
                    if !nonegation
                        && transform == "max"
                        && value.is_finite()
                        && matches!(
                            signal_samples[sample_index].kind,
                            SignalKind::Sense | SignalKind::Antisense
                        )
                    {
                        *value = value.max(0.0);
                    }
                }
            }
        }
    }
    if !nonegation {
        for &index in &keep_indices {
            for (bins, sample) in matrix[index].chunks_exact_mut(width).zip(&signal_samples) {
                if matches!(sample.kind, SignalKind::Antisense) {
                    for value in bins {
                        *value = -*value;
                    }
                }
            }
        }
    }
    if transform == "zscore" && !nonegation {
        let width = scale_regions.cols_expected / scale_regions.bwfiles;
        for (sample_index, sample) in signal_samples.iter().enumerate() {
            let start = sample_index * width;
            let range = start..start + width;
            let values = keep_indices
                .iter()
                .flat_map(|&row| matrix[row][range.clone()].iter().copied())
                .filter(|value| value.is_finite());
            let edge = match sample.kind {
                SignalKind::Sense => values.reduce(f32::min),
                SignalKind::Antisense => values.reduce(f32::max),
                _ => None,
            };
            if let Some(edge) = edge {
                for row in &mut matrix {
                    for value in &mut row[range.clone()] {
                        *value -= edge;
                    }
                }
            }
        }
    }
    // Run in the -p sized pool so the parallel matrix writer honours --numberOfProcessors.
    pool.install(|| {
        matrix_dump(
            sortregions,
            sortusing,
            sort_using_samples,
            regions,
            group_of_region,
            matrix,
            variation_matrix,
            keep_indices,
            scale_regions,
            ofile,
            outfilenamematrix,
            outfilenamevariation,
            outfilesortedregions,
            verbose,
        )
    });

    Ok(())
}

fn slop_region(
    region: &Region,
    scale_regions: &Scalingregions,
    chromsizes: &HashMap<String, u32>,
) -> Vec<Bin> {
    // Idea is to create a vector Bins (Conbin or Catbin) which encodes start and end of every bin (binsize passed by computeMatrix).
    // Catbin takes care of the situation where one needs metagenes, and thus multiple start/end per bin are possible.
    // The number of columns is predetermined
    // Note that the before / after could mean that we run out of chromosome.
    // Invalid regions (later to be encoded as NA or 0), will be pushed as (0,0) tuples.
    // Note that if nan_after_end is set to true, we will push (0,0) tuples after the end of the region.

    // Get the chromosome end for a specific region, and assert that the region stays within the chromosome boundary.
    // Note that only a right check is needed, as positions are u32.
    // Note that we know &region.chrom is inside chromsizes already, since this filtering is done at the region reading stage.
    let chromend: u32 = *chromsizes.get(&region.chrom).unwrap_or_else(|| {
        panic!(
            "Region on chromosome '{}' has no matching entry in the bigwig chromosome sizes",
            region.chrom
        )
    });
    region.assert_end(chromend);
    region.get_anchor_bins(scale_regions, chromend)
}

fn should_skip_row(row: &[f32], scale_regions: &Scalingregions) -> bool {
    if scale_regions.skipzero
        && row
            .iter()
            .filter(|value| !value.is_nan())
            .all(|&value| value * scale_regions.scale == 0.0)
    {
        return true;
    }
    !row.iter().any(|value| value.is_nan())
        && (scale_regions
            .minthresh
            .is_some_and(|min| row.iter().any(|&value| value <= min))
            || scale_regions
                .maxthresh
                .is_some_and(|max| row.iter().any(|&value| value >= max)))
}

fn summarize(values: &[f32], method: &str) -> f32 {
    let finite: Vec<f32> = values
        .iter()
        .copied()
        .filter(|value| value.is_finite())
        .collect();
    if finite.is_empty() {
        return f32::NAN;
    }
    match method {
        "none" => {
            assert_eq!(
                finite.len(),
                1,
                "replicate summary 'none' requires singleton replicate samples"
            );
            finite[0]
        }
        "mean" => finite.iter().sum::<f32>() / finite.len() as f32,
        "sum" => finite.iter().sum(),
        _ => panic!("Unknown signal summary method: {}", method),
    }
}

fn variation(values: &[f32], method: &str) -> f32 {
    let finite: Vec<f32> = values
        .iter()
        .copied()
        .filter(|value| value.is_finite())
        .collect();
    if finite.len() < 2 {
        return f32::NAN;
    }
    let mean = finite.iter().sum::<f32>() / finite.len() as f32;
    let variance = finite
        .iter()
        .map(|value| (value - mean).powi(2))
        .sum::<f32>()
        / (finite.len() - 1) as f32;
    let sd = variance.sqrt();
    match method {
        "sd" => sd,
        "sem" => sd / (finite.len() as f32).sqrt(),
        _ => f32::NAN,
    }
}

fn row_for_file<'a>(
    file_matrices: &'a HashMap<String, Vec<Vec<f32>>>,
    path: &str,
    region_index: usize,
) -> &'a [f32] {
    &file_matrices
        .get(path)
        .unwrap_or_else(|| panic!("Signal matrix missing for file '{}'", path))[region_index]
}

fn build_value_policies(
    samples: &[SignalSample],
    signs: &HashMap<String, (bool, bool)>,
    mode: &str,
    no_negation: bool,
) -> HashMap<String, ValuePolicy> {
    let stranded_paths: HashSet<&str> = samples
        .iter()
        .filter(|sample| matches!(sample.kind, SignalKind::Sense | SignalKind::Antisense))
        .flat_map(|sample| sample.plus.iter().chain(&sample.minus).map(String::as_str))
        .collect();
    signs.iter().map(|(path, &(has_positive, has_negative))| {
            if has_positive && has_negative {
                eprintln!(
                    "WARNING: Signal '{}' contains both positive and negative values and may already be z-scored or log transformed.",
                    path
                );
            }
            if mode == "never" && has_negative {
                eprintln!("WARNING: Signal '{}' contains negative values with --absolutely-not or --absolute-values never.", path);
            }
            let use_absolute = match mode {
                "always" => true,
                "never" => false,
                "auto" => (!no_negation && stranded_paths.contains(path.as_str())) || (has_negative && !has_positive),
                _ => unreachable!(),
            };
            (path.clone(), ValuePolicy { use_absolute })
        })
        .collect()
}

fn processed_values(
    paths: &[String],
    file_matrices: &HashMap<String, Vec<Vec<f32>>>,
    policies: &HashMap<String, ValuePolicy>,
    region_index: usize,
    bin: usize,
) -> Vec<f32> {
    paths
        .iter()
        .map(|path| {
            let value = row_for_file(file_matrices, path, region_index)[bin];
            if policies
                .get(path)
                .unwrap_or_else(|| panic!("Missing value policy for '{}'", path))
                .use_absolute
            {
                value.abs()
            } else {
                value
            }
        })
        .collect()
}

fn strand_paths<'a>(sample: &'a SignalSample, region: &Region) -> &'a [String] {
    match (sample.kind, region.strand == "+") {
        (SignalKind::Sense, true) | (SignalKind::Antisense, false) => &sample.plus,
        (SignalKind::Sense, false) | (SignalKind::Antisense, true) => &sample.minus,
        _ => unreachable!(),
    }
}

fn transform_parameters(
    method: &str,
    pseudocount_setting: &str,
    values: &[f32],
    anchor_zero: bool,
) -> TransformParameters {
    let positive_min = values
        .iter()
        .copied()
        .filter(|value| value.is_finite() && *value > 0.0)
        .reduce(f32::min)
        .unwrap_or(0.0);
    let pseudocount = match pseudocount_setting {
        "none" => 0.0,
        "auto" => positive_min / 2.0,
        value => value
            .parse::<f32>()
            .unwrap_or_else(|error| panic!("Invalid transform pseudocount '{}': {}", value, error)),
    };
    let finite: Vec<f32> = values
        .iter()
        .copied()
        .filter(|value| value.is_finite())
        .collect();
    let mean = if finite.is_empty() {
        f32::NAN
    } else {
        finite.iter().sum::<f32>() / finite.len() as f32
    };
    let standard_deviation = if finite.is_empty() {
        f32::NAN
    } else {
        (finite
            .iter()
            .map(|value| (value - mean).powi(2))
            .sum::<f32>()
            / finite.len() as f32)
            .sqrt()
    };
    TransformParameters {
        method: match method {
            "none" => "none",
            "log2" => "log2",
            "log10" => "log10",
            "zscore" => "zscore",
            "minmax" => "minmax",
            "min" => "min",
            "max" => "max",
            _ => unreachable!(),
        },
        pseudocount,
        mean,
        standard_deviation,
        minimum: finite.iter().copied().reduce(f32::min).unwrap_or(f32::NAN),
        maximum: finite.iter().copied().reduce(f32::max).unwrap_or(f32::NAN),
        anchor_zero,
    }
}

fn build_transform_parameters(
    samples: &[SignalSample],
    matrix: &[Vec<f32>],
    keep_indices: &[usize],
    width: usize,
    method: &str,
    pseudocount: &str,
    scope: &str,
    scale_groups: &[String],
    no_negation: bool,
) -> Vec<TransformParameters> {
    let groups: Vec<(String, Vec<usize>)> = match scope {
        "global" => vec![("global scope".to_owned(), (0..samples.len()).collect())],
        "local" => samples
            .iter()
            .enumerate()
            .map(|(index, sample)| (format!("sample '{}'", sample.label), vec![index]))
            .collect(),
        "scaleGroups" => {
            let mut group_indices = HashMap::new();
            let mut groups: Vec<(String, Vec<usize>)> = Vec::new();
            for (index, label) in scale_groups.iter().enumerate() {
                let group = *group_indices.entry(label).or_insert_with(|| {
                    groups.push((format!("scale group '{label}'"), Vec::new()));
                    groups.len() - 1
                });
                groups[group].1.push(index);
            }
            groups
        }
        _ => unreachable!("Transform scope was validated"),
    };

    let mut parameters_by_sample = vec![None; samples.len()];
    for (label, indices) in groups {
        let values: Vec<_> = keep_indices
            .iter()
            .flat_map(|&row| {
                indices.iter().flat_map(move |&index| {
                    matrix[row][index * width..(index + 1) * width]
                        .iter()
                        .copied()
                })
            })
            .collect();
        let parameters = transform_parameters(method, pseudocount, &values, false);
        if method == "min" {
            warn_zero_minimum(parameters.minimum.into(), parameters.maximum.into(), &label);
        }
        for index in indices {
            parameters_by_sample[index] = Some(TransformParameters {
                anchor_zero: !no_negation
                    && matches!(method, "log2" | "log10")
                    && matches!(
                        samples[index].kind,
                        SignalKind::Sense | SignalKind::Antisense
                    ),
                ..parameters
            });
        }
    }
    parameters_by_sample
        .into_iter()
        .map(|params| params.expect("Each sample has a transform group"))
        .collect()
}

fn raw_transform_value(value: f32, parameters: &TransformParameters) -> f32 {
    match parameters.method {
        "none" => value,
        "log2" => (value + parameters.pseudocount).log2(),
        "log10" => (value + parameters.pseudocount).log10(),
        "zscore" => {
            if parameters.standard_deviation == 0.0 {
                0.0
            } else {
                (value - parameters.mean) / parameters.standard_deviation
            }
        }
        "minmax" | "min" | "max" => scale_signal_percent(
            parameters.method,
            f64::from(value),
            f64::from(parameters.minimum),
            f64::from(parameters.maximum),
        ) as f32,
        _ => unreachable!(),
    }
}

fn transform_value(value: f32, parameters: &TransformParameters) -> f32 {
    if !value.is_finite() {
        return f32::NAN;
    }
    if parameters.anchor_zero && parameters.pseudocount == 0.0 && value == 0.0 {
        return 0.0;
    }
    let transformed = raw_transform_value(value, parameters);
    if !transformed.is_finite() || !parameters.anchor_zero || parameters.method == "none" {
        return transformed;
    }
    let zero = raw_transform_value(0.0, parameters);
    if !zero.is_finite() {
        return f32::NAN;
    }
    (transformed - zero).max(0.0)
}

fn aggregate_signal_matrices(
    samples: &[SignalSample],
    regions: &[Region],
    file_matrices: &HashMap<String, Vec<Vec<f32>>>,
    value_policies: &HashMap<String, ValuePolicy>,
    replicate_summary: &str,
    strand_summary: &str,
    replicate_variation: &str,
    bins_per_sample: usize,
) -> (Vec<Vec<f32>>, Option<Vec<Vec<f32>>>) {
    let with_variation = replicate_variation != "none";
    let rows: Vec<(Vec<f32>, Option<Vec<f32>>)> = regions
        .par_iter()
        .enumerate()
        .map(|(region_index, region)| {
            let mut signal_row = Vec::with_capacity(samples.len() * bins_per_sample);
            let mut variation_row =
                with_variation.then(|| Vec::with_capacity(samples.len() * bins_per_sample));
            for sample in samples {
                for bin in 0..bins_per_sample {
                    let (signal, variation_values) = match sample.kind {
                        SignalKind::Unstranded => {
                            let values = processed_values(
                                &sample.unstranded,
                                file_matrices,
                                value_policies,
                                region_index,
                                bin,
                            );
                            (summarize(&values, replicate_summary), values)
                        }
                        SignalKind::Combined => {
                            let plus = processed_values(
                                &sample.plus,
                                file_matrices,
                                value_policies,
                                region_index,
                                bin,
                            );
                            let minus = processed_values(
                                &sample.minus,
                                file_matrices,
                                value_policies,
                                region_index,
                                bin,
                            );
                            let strand_values: Vec<f32> = [
                                (!plus.is_empty()).then(|| summarize(&plus, replicate_summary)),
                                (!minus.is_empty()).then(|| summarize(&minus, replicate_summary)),
                            ]
                            .into_iter()
                            .flatten()
                            .collect();
                            let mut observations = plus;
                            observations.extend(minus);
                            (summarize(&strand_values, strand_summary), observations)
                        }
                        SignalKind::Sense | SignalKind::Antisense => {
                            let values = processed_values(
                                strand_paths(sample, region),
                                file_matrices,
                                value_policies,
                                region_index,
                                bin,
                            );
                            (summarize(&values, replicate_summary), values)
                        }
                    };
                    signal_row.push(signal);
                    if let Some(ref mut row) = variation_row {
                        row.push(variation(&variation_values, replicate_variation));
                    }
                }
            }
            (signal_row, variation_row)
        })
        .collect();

    let (signal, variation_rows): (Vec<_>, Vec<_>) = rows.into_iter().unzip();
    let variation = with_variation.then(|| {
        variation_rows
            .into_iter()
            .map(|row| row.expect("variation row missing"))
            .collect()
    });
    (signal, variation)
}

fn group_counts_and_slices(
    group_of_region: &[usize],
    group_count: usize,
) -> (Vec<u32>, Vec<(usize, usize)>) {
    let mut counts = vec![0u32; group_count];
    for &group_idx in group_of_region {
        *counts
            .get_mut(group_idx)
            .unwrap_or_else(|| panic!("Region group index {} is out of range", group_idx)) += 1;
    }

    // Regions remain grouped by input file after filtering, so build slices in file order.
    let mut slices: Vec<(usize, usize)> = Vec::new();
    let mut cursor = 0usize;
    for &count in &counts {
        let count = count as usize;
        if count > 0 {
            slices.push((cursor, cursor + count - 1));
            cursor += count;
        }
    }
    assert_eq!(
        cursor,
        group_of_region.len(),
        "Region group counts do not cover all retained regions"
    );

    (counts, slices)
}

fn matrix_dump(
    sortregions: &str,
    sortusing: &str,
    sort_using_samples: Vec<u32>,
    regions: Vec<Region>,
    group_of_region: Vec<usize>,
    mut matrix: Vec<Vec<f32>>,
    mut variation_matrix: Option<Vec<Vec<f32>>>,
    keep_indices: Vec<usize>,
    scale_regions: Scalingregions,
    ofile: &str,
    outfilenamematrix: Option<String>,
    outfilenamevariation: Option<String>,
    outfilesortedregions: Option<String>,
    verbose: bool,
) {
    if verbose {
        println!(
            "Filtering: {} regions -> {} regions",
            regions.len(),
            keep_indices.len()
        );
    }

    // Each retained index occurs once, so move its row buffer instead of copying it.
    let mut filtered_matrix: Vec<Vec<f32>> = keep_indices
        .iter()
        .map(|&i| std::mem::take(&mut matrix[i]))
        .collect();
    let mut filtered_variation: Option<Vec<Vec<f32>>> = variation_matrix.as_mut().map(|matrix| {
        keep_indices
            .iter()
            .map(|&i| std::mem::take(&mut matrix[i]))
            .collect()
    });
    drop(matrix);
    let filtered_regions: Vec<Region> = keep_indices.iter().map(|&i| regions[i].clone()).collect();
    let filtered_group_of_region: Vec<usize> =
        keep_indices.iter().map(|&i| group_of_region[i]).collect();
    let (filtered_region_counts, filtered_regionslices) =
        group_counts_and_slices(&filtered_group_of_region, scale_regions.regionlabels.len());

    let variation_header = || {
        let mut metadata = scale_regions.clone();
        metadata.transform = "none".to_owned();
        metadata.antisense_negated = false;
        header_matrix(&metadata, &filtered_region_counts, sortregions, sortusing)
    };

    if sortregions != "keep" {
        if verbose {
            println!(
                "Sorting output matrix with settings: sortRegions: {}, sortUsing {}",
                sortregions, sortusing
            );
        }
        let mut cols_of_interest: Vec<usize> = Vec::new();
        if !sort_using_samples.is_empty() {
            let cols_per_sample = scale_regions.cols_expected / scale_regions.bwfiles;
            for sample_ix in sort_using_samples.iter() {
                let start = (sample_ix - 1) * cols_per_sample as u32;
                let end = start + cols_per_sample as u32;
                cols_of_interest.extend(start as usize..end as usize);
            }
        }
        if verbose {
            println!(
                "regionslices: {} slices for {} regions",
                filtered_regionslices.len(),
                filtered_regions.len()
            );
        }
        let sortedix: Vec<usize>;
        if sortregions == "no" {
            if verbose && (sortusing != "mean" || !sort_using_samples.is_empty()) {
                println!(
                    "sortRegions is 'no': sorting by genomic coordinates (chrom, start, end). sortUsing/sortUsingSamples are ignored."
                );
            }
            sortedix = filtered_regionslices
                .iter()
                .flat_map(|(start, end)| {
                    let rslice = &filtered_regions[*start..*end + 1];
                    rslice
                        .iter()
                        .enumerate()
                        .map(|(ix, region)| (ix + *start, region))
                        .sorted_by(|a, b| {
                            a.1.chrom
                                .cmp(&b.1.chrom)
                                .then_with(|| a.1.start.start_key().cmp(&b.1.start.start_key()))
                                .then_with(|| a.1.end.end_key().cmp(&b.1.end.end_key()))
                        })
                        .map(|(ix, _)| ix)
                        .collect::<Vec<usize>>()
                })
                .collect();
        } else if sortusing == "region_length" {
            if !sort_using_samples.is_empty() && verbose {
                println!(
                    "Sort using samples is set ({:?}), but is not used when sorting on region_length. It is thus ignored.",
                    sort_using_samples
                );
            }
            sortedix = filtered_regionslices
                .iter()
                .flat_map(|(start, end)| {
                    let rslice = &filtered_regions[*start..*end+1];
                    let tix = rslice
                        .iter()
                        .enumerate()
                        .map(|(ix, region)| {
                            (ix + *start, region.regionlength)
                        })
                        .collect::<Vec<_>>()
                        .iter()
                        .sorted_by(|ix, metric| {
                            ix.1.partial_cmp(&metric.1).unwrap_or_else(|| {
                                panic!(
                                    "Cannot compare region lengths {} and {} for sorting (unexpected NaN?)",
                                    ix.1, metric.1
                                )
                            })
                        })
                        .map(|(ix, _)| *ix)
                        .collect::<Vec<usize>>();
                    match sortregions {
                        "ascend" => tix,
                        "descend" => tix.into_iter().rev().collect(),
                        _ => panic!("If sortRegions is not keep, it should be either ascend or descend. Not {}", sortregions),
                    }
                })
                .collect();
        } else {
            sortedix = filtered_regionslices
                .iter()
                .flat_map(|(start, end)| {
                    let rslice = &filtered_matrix[*start..*end+1];
                    let tix = rslice
                        .iter()
                        .enumerate()
                        .map(|(ix, vals)| {
                            let subset: Vec<_> = if cols_of_interest.is_empty() {
                                vals.iter().collect()
                            } else {
                                cols_of_interest
                                    .iter()
                                    .filter_map(|&index| vals.get(index))
                                    .collect()
                            };
                            let all_missing = subset.iter().all(|v| !v.is_finite());
                            let metric = if all_missing {
                                f32::NAN
                            } else {
                                match sortusing {
                                    "mean" => mean_float(&subset),
                                    "median" => median_float(&subset),
                                    "max" if scale_regions.scale < 0.0 => min_float(&subset),
                                    "max" => max_float(&subset),
                                    "min" if scale_regions.scale < 0.0 => max_float(&subset),
                                    "min" => min_float(&subset),
                                    "sum" => sum_float(&subset),
                                    _ => panic!("Sortusing should be either mean, median, max, min, sum or region_length. Not {}", sortusing),
                                }
                            };
                            (ix + *start, scale_regions.scale * metric)
                        })
                        .collect::<Vec<_>>()
                        .iter()
                        .sorted_by(|a, b| match (a.1.is_nan(), b.1.is_nan()) {
                            (true, true) => std::cmp::Ordering::Equal,
                            // NaN metrics (all-missing rows) sort last in ascending order,
                            // matching numpy's argsort behavior for nan-containing arrays.
                            (true, false) => std::cmp::Ordering::Greater,
                            (false, true) => std::cmp::Ordering::Less,
                            (false, false) => a.1.partial_cmp(&b.1).unwrap_or_else(|| {
                                panic!(
                                    "Cannot compare sort metrics {} and {} (unexpected NaN despite is_nan check)",
                                    a.1, b.1
                                )
                            }),
                        })
                        .map(|(ix, _)| *ix)
                        .collect::<Vec<usize>>();
                    match sortregions {
                        "ascend" => tix,
                        "descend" => tix.into_iter().rev().collect(),
                        _ => panic!("If sortRegions is not keep, it should be either ascend or descend. Not {}", sortregions),
                    }
                })
                .collect();
        }
        assert_eq!(
            sortedix.len(),
            filtered_matrix.len(),
            "Length of sorted indices does not match matrix length: {} != {}",
            sortedix.len(),
            filtered_matrix.len()
        );
        assert_eq!(
            sortedix.len(),
            filtered_regions.len(),
            "Length of sorted indices does not match regions length: {} ! = {}",
            sortedix.len(),
            filtered_regions.len()
        );

        let sortedmatrix: Vec<Vec<f32>> = sortedix
            .iter()
            .map(|ix| std::mem::take(&mut filtered_matrix[*ix]))
            .collect();
        let sortedvariation: Option<Vec<Vec<f32>>> = filtered_variation.as_mut().map(|matrix| {
            sortedix
                .iter()
                .map(|ix| std::mem::take(&mut matrix[*ix]))
                .collect()
        });
        let sortedregions: Vec<Region> = sortedix
            .into_iter()
            .map(|ix| filtered_regions[ix].clone())
            .collect();
        write_matrix(
            header_matrix(
                &scale_regions,
                &filtered_region_counts,
                sortregions,
                sortusing,
            ),
            &sortedmatrix,
            ofile,
            &sortedregions,
            &scale_regions,
        );
        if let (Some(file_name), Some(matrix)) = (&outfilenamevariation, &sortedvariation) {
            write_matrix(
                variation_header(),
                matrix,
                file_name,
                &sortedregions,
                &scale_regions,
            );
        }

        if let Some(ref matrix_file) = outfilenamematrix {
            write_matrix_values(
                matrix_file,
                &sortedmatrix,
                &scale_regions,
                &filtered_region_counts,
            );
        }

        if let Some(ref bed_file) = outfilesortedregions {
            write_sorted_regions_bed(
                bed_file,
                &sortedregions,
                &scale_regions,
                &filtered_region_counts,
            );
        }
    } else {
        write_matrix(
            header_matrix(
                &scale_regions,
                &filtered_region_counts,
                sortregions,
                sortusing,
            ),
            &filtered_matrix,
            ofile,
            &filtered_regions,
            &scale_regions,
        );
        if let (Some(file_name), Some(matrix)) = (&outfilenamevariation, &filtered_variation) {
            write_matrix(
                variation_header(),
                matrix,
                file_name,
                &filtered_regions,
                &scale_regions,
            );
        }

        if let Some(ref matrix_file) = outfilenamematrix {
            write_matrix_values(
                matrix_file,
                &filtered_matrix,
                &scale_regions,
                &filtered_region_counts,
            );
        }

        if let Some(ref bed_file) = outfilesortedregions {
            write_sorted_regions_bed(
                bed_file,
                &filtered_regions,
                &scale_regions,
                &filtered_region_counts,
            );
        }
    }
}

#[cfg(test)]
mod signal_tests {
    use super::{
        group_counts_and_slices, summarize, transform_parameters, transform_value, variation,
    };

    #[test]
    fn region_group_counts_do_not_depend_on_unique_display_labels() {
        let (counts, slices) = group_counts_and_slices(&[0, 0, 1, 1, 1], 2);
        assert_eq!(counts, vec![2, 3]);
        assert_eq!(slices, vec![(0, 1), (2, 4)]);
    }

    #[test]
    fn replicate_summary_ignores_missing_values() {
        let values = [1.0, f32::NAN, 3.0];
        assert_eq!(summarize(&values, "mean"), 2.0);
        assert_eq!(summarize(&values, "sum"), 4.0);
        assert_eq!(summarize(&[f32::NAN, 3.0], "none"), 3.0);
    }

    #[test]
    fn replicate_sd_and_sem_use_sample_variance() {
        let values = [1.0, 3.0];
        let expected_sd = 2.0_f32.sqrt();
        assert!((variation(&values, "sd") - expected_sd).abs() < 1e-6);
        assert!((variation(&values, "sem") - 1.0).abs() < 1e-6);
    }

    #[test]
    fn ordinary_zscore_is_centered_but_stranded_zscore_is_zero_anchored() {
        let values = [1.0, 2.0, 3.0];
        let ordinary = transform_parameters("zscore", "auto", &values, false);
        let stranded = transform_parameters("zscore", "auto", &values, true);
        assert!(transform_value(1.0, &ordinary) < 0.0);
        assert_eq!(transform_value(0.0, &stranded), 0.0);
        assert!(transform_value(3.0, &stranded) > 0.0);
    }

    #[test]
    fn stranded_log_transform_starts_at_zero() {
        let values = [0.0, 1.0, 3.0];
        let parameters = transform_parameters("log2", "1", &values, true);
        assert_eq!(transform_value(0.0, &parameters), 0.0);
        assert_eq!(transform_value(1.0, &parameters), 1.0);
        assert_eq!(transform_value(3.0, &parameters), 2.0);
    }
}
