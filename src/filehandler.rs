use crate::calc::{
    max_float, mean_float, median_float, min_float, scale_signal_percent, std_float, sum_float,
    warn_zero_minimum,
};
use crate::covcalc::{Bin, Gtfparse, Region, Revalue, Scalingregions};
use bigtools::bed::bedparser::BedValueError;
use bigtools::beddata::BedParserStreamingIterator;
use bigtools::{BBIProcessError, BigWigRead, BigWigWrite, Value};
use flate2::read::MultiGzDecoder;
use pyo3::PyErr;
use pyo3::exceptions::{PyIOError, PyValueError};
use rust_htslib::bam::{IndexedReader, Read, Reader};
use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::prelude::*;
use std::io::{BufReader, BufWriter, Write};
use std::path::Path;

/// Errors from reading region inputs and writing coverage outputs.
#[derive(Debug, thiserror::Error)]
pub enum FileHandlerError {
    #[error("Failed to open file '{path}': {source}")]
    Open {
        path: String,
        source: std::io::Error,
    },
    #[error("Failed to seek in file '{path}': {source}")]
    Seek {
        path: String,
        source: std::io::Error,
    },
    #[error("Failed to read a line from '{path}': {source}")]
    Read {
        path: String,
        source: std::io::Error,
    },
    #[error("Failed to parse {field} in {format} line '{line}': {source}")]
    ParseBed {
        format: &'static str,
        field: &'static str,
        line: String,
        source: std::num::ParseIntError,
    },
    #[error("Invalid BED line '{line}': expected at least chromosome, start, and end columns")]
    InvalidBed { line: String },
    #[error("Invalid BED12 exon blocks in line '{line}': {reason}")]
    InvalidBedBlocks { line: String, reason: &'static str },
    #[error("Invalid GTF record in '{path}': {line}")]
    InvalidGtf { path: String, line: String },
    #[error("Could not determine a file stem/label for BED file '{path}'")]
    Label { path: String },
    #[error("Failed to create output {kind} '{path}': {source}")]
    CreateOutput {
        kind: &'static str,
        path: String,
        source: std::io::Error,
    },
    #[error("Failed to write bedgraph output '{path}': {source}")]
    WriteBedgraph {
        path: String,
        source: std::io::Error,
    },
    #[error("Failed to write output bigwig file '{path}': {source}")]
    WriteBigWig {
        path: String,
        source: BBIProcessError<BedValueError>,
    },
    #[error("Unable to create tokio runtime for bigWig writing: {source}")]
    Runtime { source: std::io::Error },
}

impl From<FileHandlerError> for PyErr {
    fn from(err: FileHandlerError) -> Self {
        let message = err.to_string();
        match err {
            FileHandlerError::Open { .. }
            | FileHandlerError::Seek { .. }
            | FileHandlerError::Read { .. }
            | FileHandlerError::CreateOutput { .. }
            | FileHandlerError::WriteBedgraph { .. }
            | FileHandlerError::WriteBigWig { .. }
            | FileHandlerError::Runtime { .. } => PyIOError::new_err(message),
            FileHandlerError::ParseBed { .. }
            | FileHandlerError::InvalidBed { .. }
            | FileHandlerError::InvalidBedBlocks { .. }
            | FileHandlerError::InvalidGtf { .. }
            | FileHandlerError::Label { .. } => PyValueError::new_err(message),
        }
    }
}

fn parse_bed_integer<T>(
    raw: &str,
    format: &'static str,
    field: &'static str,
    line: &str,
) -> Result<T, FileHandlerError>
where
    T: std::str::FromStr<Err = std::num::ParseIntError>,
{
    raw.parse::<T>()
        .map_err(|source| FileHandlerError::ParseBed {
            format,
            field,
            line: line.to_string(),
            source,
        })
}

pub fn bam_ispaired(bam_ifile: &str) -> bool {
    let mut bam = Reader::from_path(bam_ifile)
        .unwrap_or_else(|e| panic!("Failed to open BAM file '{}': {}", bam_ifile, e));
    let mut count = 0;
    const MAX_READS: usize = 1000;
    for record in bam.records() {
        let record = record.expect("Error parsing record.");
        if record.is_paired() {
            return true;
        }
        count += 1;
        if count >= MAX_READS {
            break;
        }
    }
    return false;
}

pub fn write_covfile<LI>(
    lines: LI,
    ofile: &str,
    filetype: &str,
    chromsizes: HashMap<String, u32>,
    transform: &str,
    transform_pseudocount: &str,
    absolutely_not: bool,
) -> Result<(), FileHandlerError>
where
    LI: Iterator<Item = (String, Value)>,
{
    if transform == "none" && !absolutely_not {
        return write_covfile_values(lines, ofile, filetype, chromsizes);
    }
    let mut collected: Vec<(String, Value)> = lines.collect();
    {
        let finite: Vec<_> = collected
            .iter()
            .filter(|(_, value)| value.value.is_finite() && value.start < value.end)
            .collect();
        if finite.iter().any(|(_, value)| value.value < 0.0)
            && finite.iter().any(|(_, value)| value.value > 0.0)
        {
            eprintln!(
                "WARNING: Signal '{}' contains both positive and negative values and may already be z-scored or log transformed.",
                ofile
            );
        }
        if absolutely_not && finite.iter().any(|(_, value)| value.value < 0.0) {
            eprintln!(
                "WARNING: Signal '{}' contains negative values with --absolutely-not.",
                ofile
            );
        }
        if transform == "none" {
            return write_covfile_values(collected.into_iter(), ofile, filetype, chromsizes);
        }
        let input = |value: f32| f64::from(if absolutely_not { value } else { value.abs() });
        let magnitudes: Vec<_> = finite
            .iter()
            .map(|(_, value)| (input(value.value), f64::from(value.end - value.start)))
            .collect();
        let pseudocount = match transform_pseudocount {
            "none" => 0.0,
            "auto" => {
                magnitudes
                    .iter()
                    .map(|&(value, _)| value)
                    .filter(|value| *value > 0.0)
                    .reduce(f64::min)
                    .unwrap_or(0.0)
                    / 2.0
            }
            value => value.parse::<f64>().unwrap_or_else(|error| {
                panic!("Invalid transform pseudocount '{}': {}", value, error)
            }),
        };
        let weight: f64 = magnitudes.iter().map(|&(_, weight)| weight).sum();
        let mean = magnitudes
            .iter()
            .map(|&(value, weight)| value * weight)
            .sum::<f64>()
            / weight;
        let std = (magnitudes
            .iter()
            .map(|&(value, weight)| (value - mean).powi(2) * weight)
            .sum::<f64>()
            / weight)
            .sqrt();
        let maximum = magnitudes
            .iter()
            .map(|&(value, _)| value)
            .reduce(f64::max)
            .unwrap_or(f64::NAN);
        let minimum = magnitudes
            .iter()
            .map(|&(value, _)| value)
            .reduce(f64::min)
            .unwrap_or(f64::NAN);
        if transform == "min" {
            warn_zero_minimum(minimum, maximum, &format!("output track '{ofile}'"));
        }
        collected.retain_mut(|(_, value)| {
            if !value.value.is_finite() {
                return value.value.is_nan();
            }
            let magnitude = input(value.value);
            value.value = match transform {
                "log2" => (magnitude + pseudocount).log2(),
                "log10" => (magnitude + pseudocount).log10(),
                "zscore" => {
                    if std == 0.0 {
                        0.0
                    } else {
                        (magnitude - mean) / std
                    }
                }
                "minmax" | "min" | "max" => {
                    scale_signal_percent(transform, magnitude, minimum, maximum)
                }
                _ => panic!("Unknown signal transform: {}", transform),
            } as f32;
            value.value.is_finite()
        });
    }
    write_covfile_values(collected.into_iter(), ofile, filetype, chromsizes)
}

fn write_covfile_values<LI>(
    lines: LI,
    ofile: &str,
    filetype: &str,
    chromsizes: HashMap<String, u32>,
) -> Result<(), FileHandlerError>
where
    LI: Iterator<Item = (String, Value)>,
{
    if filetype == "bedgraph" {
        // write output file, bedgraph
        let mut writer = BufWriter::new(File::create(ofile).map_err(|source| {
            FileHandlerError::CreateOutput {
                kind: "file",
                path: ofile.to_string(),
                source,
            }
        })?);
        let write_error = |source| FileHandlerError::WriteBedgraph {
            path: ofile.to_string(),
            source,
        };
        for (chrom, val) in lines {
            writeln!(
                writer,
                "{}\t{}\t{}\t{}",
                chrom, val.start, val.end, val.value
            )
            .map_err(write_error)?;
        }
        writer.flush().map_err(write_error)?;
    } else {
        let vals = BedParserStreamingIterator::wrap_infallible_iter(
            lines.filter(|(_, value)| !value.value.is_nan()),
            false,
        );
        let runtime = tokio::runtime::Builder::new_multi_thread()
            .worker_threads(1)
            .build()
            .map_err(|source| FileHandlerError::Runtime { source })?;
        let writer = BigWigWrite::create_file(ofile, chromsizes).map_err(|source| {
            FileHandlerError::CreateOutput {
                kind: "bigwig file",
                path: ofile.to_string(),
                source,
            }
        })?;
        writer
            .write(vals, runtime)
            .map_err(|source| FileHandlerError::WriteBigWig {
                path: ofile.to_string(),
                source,
            })?;
    }
    Ok(())
}

fn open_bed_or_gtf_reader(fp: &str) -> Result<BufReader<Box<dyn std::io::Read>>, FileHandlerError> {
    let mut file = File::open(fp).map_err(|source| FileHandlerError::Open {
        path: fp.to_string(),
        source,
    })?;
    let mut magic = [0u8; 2];
    let n =
        std::io::Read::read(&mut file, &mut magic).map_err(|source| FileHandlerError::Read {
            path: fp.to_string(),
            source,
        })?;
    std::io::Seek::seek(&mut file, std::io::SeekFrom::Start(0)).map_err(|source| {
        FileHandlerError::Seek {
            path: fp.to_string(),
            source,
        }
    })?;
    if n == 2 && magic[0] == 0x1f && magic[1] == 0x8b {
        Ok(BufReader::new(
            Box::new(MultiGzDecoder::new(file)) as Box<dyn std::io::Read>
        ))
    } else {
        Ok(BufReader::new(Box::new(file) as Box<dyn std::io::Read>))
    }
}

pub fn is_bed_or_gtf(fp: &str) -> Result<String, FileHandlerError> {
    // Check if file is a bed or gtf file.
    let reader = open_bed_or_gtf_reader(fp)?;
    // Get the first line that doesn't start with #
    for line in reader.lines() {
        let line = line.map_err(|source| FileHandlerError::Read {
            path: fp.to_string(),
            source,
        })?;
        if !line.starts_with('#') {
            let fields: Vec<&str> = line.split('\t').collect();
            let looks_like_bed = fields.len() >= 3
                && fields[1].parse::<u32>().is_ok()
                && fields[2].parse::<u32>().is_ok();
            let looks_like_gtf = fields.len() == 9
                && fields[3].parse::<u32>().is_ok()
                && fields[4].parse::<u32>().is_ok()
                && matches!(fields[6], "+" | "-" | ".");
            if looks_like_gtf && !looks_like_bed {
                return Ok("gtf".to_string());
            } else if looks_like_bed {
                return Ok("bed".to_string());
            }
        }
    }
    Ok("Unknown".to_string())
}

fn merge_intervals(mut intervals: Vec<(u32, u32)>) -> Vec<(u32, u32)> {
    intervals.sort_unstable();
    let mut merged: Vec<(u32, u32)> = Vec::with_capacity(intervals.len());
    for (start, end) in intervals {
        if let Some(last) = merged.last_mut().filter(|last| last.1 >= start) {
            last.1 = last.1.max(end);
        } else {
            merged.push((start, end));
        }
    }
    merged
}

fn gtf_attribute<'a>(attributes: &'a str, name: &str) -> Option<&'a str> {
    attributes.split(';').find_map(|attribute| {
        let (key, value) = attribute.trim().split_once(char::is_whitespace)?;
        (key == name)
            .then(|| value.trim().trim_matches('"'))
            .filter(|value| !value.is_empty())
    })
}

pub fn read_gtffile(
    gtf_file: &String,
    gtfparse: &Gtfparse,
    chroms: &HashMap<String, u32>,
) -> Result<(Vec<Region>, (String, u32)), FileHandlerError> {
    let mut regions = Vec::new();
    let mut names = HashMap::<String, u32>::new();
    let mut loci =
        HashMap::<(String, String, String), (Vec<(u32, u32)>, Option<(u32, u32)>)>::new();
    let mut locus_order = Vec::new();
    let gtffile = open_bed_or_gtf_reader(gtf_file)?;
    for line in gtffile.lines() {
        let line = line.map_err(|source| FileHandlerError::Read {
            path: gtf_file.clone(),
            source,
        })?;
        if line.trim().is_empty() || line.starts_with('#') {
            continue;
        }
        let invalid = || FileHandlerError::InvalidGtf {
            path: gtf_file.clone(),
            line: line.clone(),
        };
        let fields: Vec<_> = line.split('\t').collect();
        let [chrom, _, feature, start, end, score, strand, _, attributes] = fields.as_slice()
        else {
            return Err(invalid());
        };
        let is_exon = gtfparse.metagene && *feature == gtfparse.exonid;
        if !is_exon && *feature != gtfparse.txnid {
            continue;
        }
        let start = start
            .parse::<u32>()
            .map_err(|_| invalid())?
            .checked_sub(1)
            .ok_or_else(invalid)?;
        let end = end.parse::<u32>().map_err(|_| invalid())?;
        if end <= start {
            return Err(invalid());
        }
        let Some(&chromosome_length) = chroms.get(*chrom) else {
            continue;
        };
        let end = end.min(chromosome_length);
        if start >= end {
            continue;
        }
        let identifier = gtf_attribute(attributes, &gtfparse.txniddesignator);
        if gtfparse.metagene {
            let Some(identifier) = identifier else {
                if is_exon {
                    return Err(invalid());
                }
                continue;
            };
            let key = (
                identifier.to_string(),
                chrom.to_string(),
                strand.to_string(),
            );
            let (exons, transcript) = loci.entry(key.clone()).or_insert_with(|| {
                locus_order.push(key);
                (Vec::new(), None)
            });
            if is_exon {
                exons.push((start, end));
            } else {
                *transcript = Some(match *transcript {
                    Some((left, right)) => (start.min(left), end.max(right)),
                    None => (start, end),
                });
            }
        } else {
            let mut name = identifier
                .map(str::to_string)
                .unwrap_or_else(|| format!("{chrom}:{start}-{end}"));
            let count = names.entry(name.clone()).or_default();
            if *count > 0 {
                name = format!("{name}_r{count}");
            }
            *count += 1;
            regions.push(Region {
                chrom: chrom.to_string(),
                start: Revalue::U(start),
                end: Revalue::U(end),
                score: score.to_string(),
                strand: strand.to_string(),
                name,
                regionlength: end - start,
            });
        }
    }
    for key in locus_order {
        let (mut exons, transcript) = loci.remove(&key).expect("locus exists");
        let (name, chrom, strand) = key;
        if exons.is_empty() {
            exons.extend(transcript);
        }
        let merged = merge_intervals(exons);
        let regionlength = merged.iter().map(|&(start, end)| end - start).sum();
        let (starts, ends) = merged.into_iter().unzip();
        regions.push(Region {
            chrom,
            start: Revalue::V(starts),
            end: Revalue::V(ends),
            score: ".".to_string(),
            strand,
            name,
            regionlength,
        });
    }
    let filename = Path::new(gtf_file)
        .file_stem()
        .ok_or_else(|| FileHandlerError::Label {
            path: gtf_file.clone(),
        })?
        .to_string_lossy()
        .into_owned();
    let entries = regions.len() as u32;
    Ok((regions, (filename, entries)))
}

pub fn read_bedfile(
    bed_file: &String,
    metagene: bool,
    chroms: &HashMap<String, u32>,
) -> Result<(Vec<Region>, (String, u32)), FileHandlerError> {
    let (regions, _) = read_grouped_bedfile(bed_file, metagene, chroms, false)?;
    let name = Path::new(bed_file)
        .file_stem()
        .ok_or_else(|| FileHandlerError::Label {
            path: bed_file.clone(),
        })?
        .to_string_lossy()
        .into_owned();
    let count = regions.len() as u32;
    Ok((regions, (name, count)))
}

pub(crate) fn read_grouped_bedfile(
    bed_file: &String,
    metagene: bool,
    chroms: &HashMap<String, u32>,
    split_groups: bool,
) -> Result<(Vec<Region>, Vec<(String, usize)>), FileHandlerError> {
    let mut regions = Vec::new();
    let mut group_ends = Vec::new();
    let mut group_start = 0;
    let mut names = HashMap::<String, u32>::new();
    let mut record_number = 0;
    let bedfile = open_bed_or_gtf_reader(bed_file)?;

    for line in bedfile.lines() {
        let line = line.map_err(|source| FileHandlerError::Read {
            path: bed_file.to_string(),
            source,
        })?;
        if split_groups
            && let Some(label) = line.strip_prefix('#')
            && regions.len() > group_start
        {
            group_start = regions.len();
            group_ends.push((label.trim().to_string(), group_start));
            names.clear();
        }
        if line.trim().is_empty()
            || line.starts_with('#')
            || line.starts_with("track ")
            || line.starts_with("browser ")
        {
            continue;
        }
        let fields: Vec<&str> = line.split('\t').collect();
        if fields.len() < 3 {
            return Err(FileHandlerError::InvalidBed { line });
        }
        record_number += 1;
        let chrom = fields[0];
        let mut entryname = fields
            .get(3)
            .filter(|value| !value.is_empty() && **value != "." && !matches!(**value, "+" | "-"))
            .map(|value| (*value).to_string())
            .unwrap_or_else(|| format!("Reg{}", record_number));
        let strand_index =
            (3..fields.len().min(6)).find(|index| matches!(fields[*index], "+" | "-"));
        let strand = strand_index
            .map(|index| fields[index].to_string())
            .unwrap_or_else(|| ".".to_string());
        let score = fields
            .get(4)
            .filter(|value| {
                strand_index != Some(4)
                    && (strand_index == Some(5)
                        || strand_index.is_none()
                            && (**value == "." || value.parse::<f64>().is_ok()))
            })
            .map(|value| (*value).to_string())
            .unwrap_or_else(|| ".".to_string());
        let chromlen = match chroms.get(chrom) {
            Some(len) => *len,
            None => {
                println!(
                    "Warning, region {} not found in at least one of the bigwig/bam files. Skipping {}.",
                    chrom, entryname
                );
                continue;
            }
        };
        let feat_start: u32 = parse_bed_integer(fields[1], "BED", "start position", &line)?;
        let feat_end: u32 = parse_bed_integer(fields[2], "BED", "end position", &line)?;
        if feat_start >= feat_end {
            println!(
                "Warning, region {} has a start position ({}) that is not strictly less than its end position ({}). BED start/end must be 5' -> 3' (start < end); strand belongs in a separate column. Skipping.",
                entryname, feat_start, feat_end
            );
            continue;
        }
        if feat_start >= chromlen {
            println!(
                "Warning, region {} lies entirely beyond the end of {} ({}bp). Skipping.",
                entryname, chrom, chromlen
            );
            continue;
        }
        if names.contains_key(&entryname) {
            let count = names
                .get_mut(&entryname)
                .expect("Entry name vanished from names map between check and get");
            *count += 1;
            entryname = format!("{}_r{}", entryname, count);
        } else {
            names.insert(entryname.clone(), 0);
        }

        if metagene {
            let invalid_blocks = |reason| FileHandlerError::InvalidBedBlocks {
                line: line.clone(),
                reason,
            };
            if fields.len() < 12 || !matches!(fields[5], "+" | "-" | ".") {
                return Err(invalid_blocks("expected BED12 columns and a valid strand"));
            }
            let block_count: usize = parse_bed_integer(fields[9], "BED12", "blockCount", &line)?;
            let blocksizes: Vec<u32> = fields[10]
                .split(',')
                .filter(|x| !x.is_empty())
                .map(|x| parse_bed_integer(x, "BED12", "blockSizes", &line))
                .collect::<Result<Vec<_>, FileHandlerError>>()?;
            let blockstarts: Vec<u32> = fields[11]
                .split(',')
                .filter(|x| !x.is_empty())
                .map(|x| parse_bed_integer(x, "BED12", "blockStarts", &line))
                .collect::<Result<Vec<_>, FileHandlerError>>()?;
            if block_count == 0
                || blocksizes.len() != block_count
                || blockstarts.len() != block_count
            {
                return Err(invalid_blocks(
                    "blockCount must match the number of sizes and starts",
                ));
            }
            let mut intervals = Vec::with_capacity(block_count);
            for (offset, size) in blockstarts.into_iter().zip(blocksizes) {
                let span = feat_end - feat_start;
                if size == 0 || offset > span || size > span - offset {
                    return Err(invalid_blocks(
                        "blocks must have positive size and lie within chromStart/chromEnd",
                    ));
                }
                let start = feat_start + offset;
                if start < chromlen {
                    intervals.push((start, (start + size).min(chromlen)));
                }
            }
            if intervals.is_empty() {
                continue;
            }
            let (starts, ends): (Vec<_>, Vec<_>) = merge_intervals(intervals).into_iter().unzip();
            let length: u32 = starts.iter().zip(ends.iter()).map(|(s, e)| e - s).sum();
            regions.push(Region {
                chrom: fields[0].to_string(),
                start: Revalue::V(starts),
                end: Revalue::V(ends),
                score: fields[4].to_string(),
                strand: fields[5].to_string(),
                name: entryname,
                regionlength: length,
            });
        } else {
            let end = feat_end.min(chromlen);
            if feat_start >= end {
                println!(
                    "Warning, region {} has a start position ({}) that is not strictly less than its end position ({}). BED start/end must be 5' -> 3' (start < end); strand belongs in a separate column. Skipping.",
                    entryname, feat_start, end
                );
                continue;
            }
            regions.push(Region {
                chrom: chrom.to_string(),
                start: Revalue::U(feat_start),
                end: Revalue::U(end),
                score,
                strand,
                name: entryname,
                regionlength: end - feat_start,
            });
        }
    }

    if regions.len() > group_start || group_ends.is_empty() {
        group_ends.push((String::new(), regions.len()));
    }
    Ok((regions, group_ends))
}

pub fn chromosome_aliases(name: &str) -> Vec<String> {
    let mut aliases = vec![name.to_string()];
    if matches!(name, "M" | "MT" | "chrM" | "chrMT") {
        aliases.extend(
            ["chrM", "MT", "chrMT", "M"]
                .into_iter()
                .filter(|&alias| alias != name)
                .map(str::to_string),
        );
    } else if let Some(name) = name.strip_prefix("chr") {
        aliases.push(name.to_string());
    } else {
        aliases.push(format!("chr{name}"));
    }
    aliases
}

pub fn chrombounds_from_bw(bwfile: &str) -> HashMap<String, u32> {
    // define chromsizes hashmap
    let mut chromsizes: HashMap<String, u32> = HashMap::new();
    let bwf = File::open(bwfile)
        .unwrap_or_else(|e| panic!("Failed to open bigwig file '{}': {}", bwfile, e));
    let reader = BigWigRead::open(bwf)
        .unwrap_or_else(|e| panic!("Failed to parse bigwig file '{}': {}", bwfile, e));
    for chrom in reader.chroms() {
        chromsizes.insert(chrom.name.clone(), chrom.length);
    }
    chromsizes
}

pub fn chrombounds_from_bam(bamfiles: Vec<&str>) -> HashMap<String, u32> {
    let mut found_chroms: HashMap<String, usize> = HashMap::new();
    for bam in bamfiles.iter() {
        let bamreader = IndexedReader::from_path(bam)
            .unwrap_or_else(|e| panic!("Failed to open indexed BAM file '{}': {}", bam, e));
        let chroms: Vec<String> = bamreader
            .header()
            .target_names()
            .iter()
            .map(|x| {
                String::from_utf8(x.to_vec()).unwrap_or_else(|e| {
                    panic!(
                        "BAM header for '{}' has a non-UTF-8 chromosome name: {}",
                        bam, e
                    )
                })
            })
            .collect();
        for chrom in chroms.iter() {
            // if it's not in the hashmap, add it, else increment count
            if !found_chroms.contains_key(chrom) {
                found_chroms.insert(chrom.clone(), 1);
            } else {
                let count = found_chroms.get_mut(chrom).expect(
                    "Chromosome key vanished from found_chroms map between check and update",
                );
                *count += 1;
            }
        }
    }
    let mut validchroms: Vec<String> = Vec::new();
    // loop over all chroms in the hashmap, if the count is expected, include them
    for (chrom, count) in found_chroms.iter() {
        if *count == bamfiles.len() {
            validchroms.push(chrom.clone());
        } else {
            println!(
                "Chromosome {} is missing in at least one bam file, and thus ignored!",
                chrom
            );
        }
    }

    let mut chromsizes: HashMap<String, u32> = HashMap::new();
    for bamfile in bamfiles.iter() {
        let bamreader = IndexedReader::from_path(bamfile)
            .unwrap_or_else(|e| panic!("Failed to open indexed BAM file '{}': {}", bamfile, e));
        let header = bamreader.header().clone();
        for tid in 0..header.target_count() {
            let chromname = String::from_utf8(header.tid2name(tid).to_vec())
                .expect("Invalid UTF-8 in chromosome name");
            if !validchroms.contains(&chromname) {
                continue;
            }
            let chromlen = header
                .target_len(tid)
                .expect("Error retrieving length for chromosome") as u32;
            chromsizes
                .entry(chromname)
                .and_modify(|len| *len = (*len).min(chromlen))
                .or_insert(chromlen);
        }
    }
    chromsizes
}

pub struct BinnedBigWig {
    pub values: Vec<Vec<f32>>,
    pub raw_values: Option<Vec<Vec<f32>>>,
    pub has_positive: bool,
    pub has_negative: bool,
}

pub fn bwintervals(
    bwfile: &str,
    regions: &Vec<Region>,
    slopregions: &Vec<Vec<Bin>>,
    scale_regions: &Scalingregions,
    blacklist_index: Option<&crate::filtering::BlacklistIndex>,
    magnitudes: bool,
    keep_raw: bool,
) -> BinnedBigWig {
    // For a given bw file, a vector of slopregions (Bin enum))
    // return a vector with for every region a vector of f64.

    // Make sure regions and slopregions are of equal length
    assert_eq!(
        regions.len(),
        slopregions.len(),
        "Regions from bed file and parsed regions (slopped) do not have equal length. Something went wrong during computation."
    );

    // Define return vector, set up bw reader.
    let mut result = BinnedBigWig {
        values: Vec::with_capacity(regions.len()),
        raw_values: keep_raw.then(|| Vec::with_capacity(regions.len())),
        has_positive: false,
        has_negative: false,
    };
    let summarize = |values: &[f32]| {
        let values: Vec<_> = values.iter().collect();
        match scale_regions.avgtype.as_str() {
            "mean" => mean_float(&values),
            "median" => median_float(&values),
            "min" => min_float(&values),
            "max" => max_float(&values),
            "std" => std_float(&values),
            "sum" => sum_float(&values),
            _ => unreachable!("Unknown bin statistic"),
        }
    };
    let bwf = File::open(bwfile)
        .unwrap_or_else(|e| panic!("Failed to open bigwig file '{}': {}", bwfile, e));
    let mut reader = BigWigRead::open(bwf)
        .unwrap_or_else(|e| panic!("Failed to parse bigwig file '{}': {}", bwfile, e));
    let chromosomes: HashMap<_, _> = reader
        .chroms()
        .iter()
        .map(|chrom| (chrom.name.clone(), chrom.length))
        .collect();
    let mut warned_missing = HashSet::new();
    for (sls, region) in slopregions.iter().zip(regions.iter()) {
        let name = chromosome_aliases(&region.chrom)
            .into_iter()
            .find(|alias| chromosomes.contains_key(alias));
        let Some(name) = name else {
            if warned_missing.insert(region.chrom.as_str()) {
                eprintln!(
                    "WARNING: Chromosome '{}' is absent from bigWig '{}'; using missing signal.",
                    region.chrom, bwfile
                );
            }
            result.values.push(vec![f32::NAN; sls.len()]);
            if let Some(raw) = &mut result.raw_values {
                raw.push(vec![f32::NAN; sls.len()]);
            }
            continue;
        };
        let chrom_length = chromosomes[&name];
        let mut bwval = Vec::with_capacity(sls.len());
        let mut raw_row = keep_raw.then(|| Vec::with_capacity(sls.len()));
        // get 'min and max' to query
        // at some point this should become an impl but man am I tired.
        // (0, 0) Conbins are placeholders for invalid bins (off-chromosome or after the
        // region end with --nanAfterEnd); they must not widen the query interval.
        let (min, max) = sls
            .iter()
            .filter(|bin| !matches!(bin, Bin::Conbin(0, 0)))
            .flat_map(|bin| match bin {
                Bin::Conbin(a, b) => vec![*a, *b],
                Bin::PaddedConbin(a, b, _) => vec![*a, *b],
                Bin::Catbin(pairs) => pairs
                    .iter()
                    .flat_map(|(x, y)| vec![*x, *y])
                    .collect::<Vec<u32>>(),
                Bin::PaddedCatbin(pairs, _) => pairs
                    .iter()
                    .flat_map(|(x, y)| vec![*x, *y])
                    .collect::<Vec<u32>>(),
            })
            .fold((u32::MAX, u32::MIN), |(min, max), x| {
                (min.min(x), max.max(x))
            });
        // Every bin is a placeholder: nothing to query.
        let (min, max) = if min > max {
            (0, 0)
        } else {
            (min.min(chrom_length), max.min(chrom_length))
        };
        let binvals = reader.get_interval(&name, min, max).unwrap_or_else(|e| {
            panic!(
                "Failed to query bigwig '{}' for interval {}:{}-{}: {}",
                bwfile, region.chrom, min, max, e
            )
        });

        let span = max.saturating_sub(min) as usize;
        let mut bwvec: Vec<f32> = vec![f32::NAN; span];
        for interval in binvals {
            let interval = interval.unwrap_or_else(|e| {
                panic!("Failed to read an interval from bigwig '{}': {}", bwfile, e)
            });
            let start = (interval.start as u32).max(min);
            let end = (interval.end as u32).min(max);
            let val = interval.value as f32;
            if start < end {
                bwvec[(start - min) as usize..(end - min) as usize].fill(val);
            }
        }
        for bin in sls {
            let single;
            let (pairs, padding): (&[(u32, u32)], u32) = match bin {
                Bin::Conbin(start, end) => {
                    single = [(*start, *end)];
                    (&single, 0)
                }
                Bin::PaddedConbin(start, end, pad) => {
                    single = [(*start, *end)];
                    (&single, *pad)
                }
                Bin::Catbin(pairs) => (pairs, 0),
                Bin::PaddedCatbin(pairs, pad) => (pairs, *pad),
            };
            let outside = match bin {
                Bin::Conbin(start, end) | Bin::PaddedConbin(start, end, _) => {
                    start < end && *start >= chrom_length
                }
                _ => {
                    !pairs.is_empty()
                        && pairs
                            .iter()
                            .all(|&(start, end)| start == end || start >= chrom_length)
                }
            };
            let mut values = Vec::new();
            let (mut had_mask, mut had_unmasked_base) = (false, false);
            for &(start, end) in pairs {
                for base in start..end.min(chrom_length) {
                    if blacklist_index.is_some_and(|index| index.contains(&region.chrom, base)) {
                        had_mask = true;
                        continue;
                    }
                    had_unmasked_base = true;
                    let value = bwvec[(base - min) as usize];
                    if value.is_nan() {
                        if scale_regions.missingdata_as_zero {
                            values.push(0.0);
                        }
                    } else {
                        result.has_positive |= value.is_finite() && value > 0.0;
                        result.has_negative |= value.is_finite() && value < 0.0;
                        values.push(value);
                    }
                }
            }
            let fully_masked = outside || (had_mask && !had_unmasked_base);
            if scale_regions.missingdata_as_zero && !fully_masked {
                values.resize(values.len() + padding as usize, 0.0);
            }
            let empty_value = if scale_regions.missingdata_as_zero && !fully_masked {
                0.0
            } else {
                f32::NAN
            };
            if let Some(raw) = &mut raw_row {
                raw.push(if values.is_empty() {
                    empty_value
                } else {
                    summarize(&values)
                });
            }
            if magnitudes {
                for value in &mut values {
                    *value = value.abs();
                }
            }
            bwval.push(if values.is_empty() {
                empty_value
            } else {
                summarize(&values)
            });
        }
        assert_eq!(
            bwval.len(),
            scale_regions.cols_expected / scale_regions.bwfiles
        );
        result.values.push(bwval);
        if let Some((raw, row)) = result.raw_values.as_mut().zip(raw_row) {
            raw.push(row);
        }
    }
    result
}
