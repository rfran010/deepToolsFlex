use crate::calc::{max_float, mean_float, median_float, min_float, std_float, sum_float};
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
) -> Result<(), FileHandlerError>
where
    LI: Iterator<Item = (String, Value)>,
{
    if transform == "none" {
        return write_covfile_values(lines, ofile, filetype, chromsizes);
    }
    let mut collected: Vec<(String, Value)> = lines.collect();
    {
        let finite: Vec<f32> = collected
            .iter()
            .map(|(_, value)| value.value)
            .filter(|value| value.is_finite())
            .collect();
        if finite.iter().any(|value| *value < 0.0) && finite.iter().any(|value| *value > 0.0) {
            eprintln!(
                "WARNING: Signal '{}' contains both positive and negative values; transformations use their absolute magnitudes.",
                ofile
            );
        }
        let magnitudes: Vec<f32> = finite.iter().map(|value| value.abs()).collect();
        let pseudocount = match transform_pseudocount {
            "none" => 0.0,
            "auto" => {
                magnitudes
                    .iter()
                    .copied()
                    .filter(|value| *value > 0.0)
                    .reduce(f32::min)
                    .unwrap_or(0.0)
                    / 2.0
            }
            value => value.parse::<f32>().unwrap_or_else(|error| {
                panic!("Invalid transform pseudocount '{}': {}", value, error)
            }),
        };
        let mean = if magnitudes.is_empty() {
            f32::NAN
        } else {
            magnitudes.iter().sum::<f32>() / magnitudes.len() as f32
        };
        let std = if magnitudes.is_empty() {
            f32::NAN
        } else {
            (magnitudes
                .iter()
                .map(|value| (value - mean).powi(2))
                .sum::<f32>()
                / magnitudes.len() as f32)
                .sqrt()
        };
        let maximum = magnitudes
            .iter()
            .copied()
            .reduce(f32::max)
            .unwrap_or(f32::NAN);
        for (_, value) in collected.iter_mut() {
            let magnitude = value.value.abs();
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
                "minmax" => {
                    if maximum == 0.0 {
                        0.0
                    } else {
                        100.0 * magnitude / maximum
                    }
                }
                _ => panic!("Unknown signal transform: {}", transform),
            };
        }
        collected.retain(|(_, value)| value.value.is_finite());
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
        let vals = BedParserStreamingIterator::wrap_infallible_iter(lines, false);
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

pub fn read_gtffile(
    gtf_file: &String,
    gtfparse: &Gtfparse,
    chroms: Vec<&String>,
) -> (Vec<Region>, (String, u32)) {
    // At some point this zoo of String clones should be refactored. Not now though, We have a deadline.
    let mut regions: Vec<Region> = Vec::new();
    let mut names: HashMap<String, u32> = HashMap::new();
    let mut entries: u32 = 0;
    let mut txnids: Vec<(String, String, String)> = Vec::new();

    let gtffile = open_bed_or_gtf_reader(gtf_file).unwrap_or_else(|e| panic!("{e}"));

    if gtfparse.metagene {
        // metagene implementation - more work here.
        // The selected identifier is display metadata and need not be globally unique.
        // Keep loci on different chromosomes or strands as independent metagenes.
        let mut txn_hash: HashMap<(String, String, String), Vec<(u32, u32)>> = HashMap::new();
        // Store transcript-level coordinates as fallback when no exon entries exist.
        let mut txn_transcript: HashMap<(String, String, String), (u32, u32)> = HashMap::new();

        for line in gtffile.lines() {
            let line =
                line.unwrap_or_else(|e| panic!("Failed to read a line from '{}': {}", gtf_file, e));
            // skip comments
            if line.starts_with('#') {
                continue;
            }
            let fields: Vec<&str> = line.split('\t').collect();
            let feature = fields[2].to_string();
            let mut start: u32 = fields[3].parse().unwrap_or_else(|e| {
                panic!(
                    "Failed to parse start position in GTF line '{}': {}",
                    line, e
                )
            });
            if start >= 1 {
                start -= 1;
            }
            let end: u32 = fields[4].parse().unwrap_or_else(|e| {
                panic!("Failed to parse end position in GTF line '{}': {}", line, e)
            });
            let txnid: Option<String> = fields[8]
                .split(';')
                .find(|x| x.trim().starts_with(gtfparse.txniddesignator.as_str()))
                .and_then(|x| x.split('"').nth(1))
                .map(|s| s.to_string());

            if feature == gtfparse.exonid {
                let tid = txnid.unwrap_or_else(|| {
                    panic!(
                        "GTF line has an exon feature but no transcript id (attribute '{}') was found: '{}'",
                        gtfparse.txniddesignator, line
                    )
                });
                let key = (tid, fields[0].to_string(), fields[6].to_string());
                if !txnids.contains(&key) {
                    txnids.push(key.clone());
                }

                let txnentry = txn_hash.entry(key).or_default();
                txnentry.push((start, end));
            } else if feature == gtfparse.txnid {
                // Store transcript-level coordinates as fallback.
                if let Some(tid) = txnid {
                    let key = (tid, fields[0].to_string(), fields[6].to_string());
                    txn_transcript.insert(key, (start, end));
                }
            }
        }

        // Also pull in transcript IDs that have no exon entries.
        for key in txn_transcript.keys() {
            if !txnids.contains(key) {
                txnids.push(key.clone());
            }
        }

        for key in txnids.into_iter() {
            let has_exons = txn_hash.contains_key(&key);
            let has_transcript = txn_transcript.contains_key(&key);
            let (txnid, chrom, strand) = &key;

            if has_exons && !has_transcript {
                continue;
            }

            let (starts, ends) = if has_exons {
                let txnentry = txn_hash
                    .get_mut(&key)
                    .expect("Transcript id vanished from txn_hash map between check and get");
                txnentry.sort_by(|a, b| a.0.cmp(&b.0));
                txnentry.iter().map(|(s, e)| (*s, *e)).unzip()
            } else {
                // No exons, fall back to transcript-level coordinates.
                let (s, e) = txn_transcript
                    .get(&key)
                    .expect("Transcript id vanished from txn_transcript map between check and get");
                (vec![*s], vec![*e])
            };
            let length: u32 = starts.iter().zip(ends.iter()).map(|(s, e)| e - s).sum();
            if !chroms.contains(&chrom) {
                println!(
                    "Warning, region {} not found in at least one of the bigwig/bam files. Skipping {}.",
                    chrom, txnid
                );
            } else {
                regions.push(Region {
                    chrom: chrom.clone(),
                    start: Revalue::V(starts),
                    end: Revalue::V(ends),
                    score: ".".to_string(),
                    strand: strand.clone(),
                    name: txnid.clone(),
                    regionlength: length,
                });
                entries += 1;
            }
        }
    } else {
        // Take fields with col 3 == gtfparse.txnid, start, end
        for line in gtffile.lines() {
            let line =
                line.unwrap_or_else(|e| panic!("Failed to read a line from '{}': {}", gtf_file, e));
            // skip comments
            if line.starts_with('#') {
                continue;
            }

            let fields: Vec<&str> = line.split('\t').collect();
            if fields[2].to_string() == gtfparse.txnid {
                let mut start: u32 = fields[3].parse().unwrap_or_else(|e| {
                    panic!(
                        "Failed to parse start position in GTF line '{}': {}",
                        line, e
                    )
                });
                if start >= 1 {
                    start -= 1;
                }
                let end: u32 = fields[4].parse().unwrap_or_else(|e| {
                    panic!("Failed to parse end position in GTF line '{}': {}", line, e)
                });
                let mut entryname = fields[8]
                    .split(';')
                    .find(|x| x.trim().starts_with(gtfparse.txniddesignator.as_str()))
                    .and_then(|x| x.split('"').nth(1))
                    .map(|s| s.to_string())
                    .unwrap_or_else(|| format!("{}:{}-{}", fields[0], fields[1], fields[2]));

                if names.contains_key(&entryname) {
                    let count = names
                        .get_mut(&entryname)
                        .expect("Entry name vanished from names map between check and get");
                    *count += 1;
                    entryname = format!("{}_r{}", entryname, count);
                } else {
                    names.insert(entryname.clone(), 0);
                }
                if !chroms.contains(&&fields[0].to_string()) {
                    println!(
                        "Warning, region {} not found in at least one of the bigwig/bam files. Skipping {}.",
                        fields[0], entryname
                    );
                } else {
                    regions.push(Region {
                        chrom: fields[0].to_string(),  //chrom
                        start: Revalue::U(start),      //start
                        end: Revalue::U(end),          //end
                        score: fields[5].to_string(),  //score
                        strand: fields[6].to_string(), //strand
                        name: entryname,               //region name
                        regionlength: end - start,     // regionlength
                    });
                    entries += 1;
                }
            }
        }
    }
    let filename = Path::new(gtf_file)
        .file_stem()
        .unwrap_or_else(|| {
            panic!(
                "Could not determine a file stem/label for GTF file '{}'",
                gtf_file
            )
        })
        .to_string_lossy()
        .into_owned();

    return (regions, (filename, entries));
}

pub fn read_bedfile(
    bed_file: &String,
    metagene: bool,
    chroms: &HashMap<String, u32>,
) -> Result<(Vec<Region>, (String, u32)), FileHandlerError> {
    // read a provided bed_file into a vec of Region
    // Additional return is the filename and the number of entries (for sorting later on if needed).

    let mut regions: Vec<Region> = Vec::new();
    let mut names: HashMap<String, u32> = HashMap::new();
    let mut entries: u32 = 0;
    let mut record_number: u32 = 0;

    let bedfile = open_bed_or_gtf_reader(bed_file)?;

    for line in bedfile.lines() {
        let line = line.map_err(|source| FileHandlerError::Read {
            path: bed_file.to_string(),
            source,
        })?;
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
            if fields.len() != 12 {
                panic!(
                    "BED12 exon/metagene functionality requires exactly 12 columns; found {} in line '{}'.",
                    fields.len(),
                    line
                );
            }
            if !matches!(fields[5], "+" | "-" | ".") {
                panic!("Invalid BED12 strand '{}' in line '{}'.", fields[5], line);
            }
            let bed_score: u16 = parse_bed_integer(fields[4], "BED12", "score", &line)?;
            if bed_score > 1000 {
                panic!("BED12 score must be between 0 and 1000 in line '{}'.", line);
            }
            let thick_start: u32 = parse_bed_integer(fields[6], "BED12", "thickStart", &line)?;
            let thick_end: u32 = parse_bed_integer(fields[7], "BED12", "thickEnd", &line)?;
            if thick_start < feat_start || thick_end > feat_end || thick_start > thick_end {
                panic!(
                    "BED12 thickStart/thickEnd must lie within chromStart/chromEnd in line '{}'.",
                    line
                );
            }
            let item_rgb = fields[8];
            if item_rgb != "0" {
                let rgb: Vec<&str> = item_rgb.split(',').collect();
                if rgb.len() != 3 || rgb.iter().any(|value| value.parse::<u8>().is_err()) {
                    panic!("Invalid BED12 itemRgb '{}' in line '{}'.", item_rgb, line);
                }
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
                .map(|x| {
                    parse_bed_integer(x, "BED12", "blockStarts", &line)
                        .map(|start: u32| start + feat_start)
                })
                .collect::<Result<Vec<_>, FileHandlerError>>()?;
            if block_count == 0
                || blocksizes.len() != block_count
                || blockstarts.len() != block_count
            {
                panic!(
                    "BED12 blockCount ({}) does not match blockSizes ({}) and blockStarts ({}) in line '{}'.",
                    block_count,
                    blocksizes.len(),
                    blockstarts.len(),
                    line
                );
            }
            if blocksizes.iter().any(|size| *size == 0) {
                panic!("BED12 blockSizes must be positive in line '{}'.", line);
            }
            if blockstarts
                .iter()
                .zip(blocksizes.iter())
                .any(|(start, size)| *start < feat_start || *start + *size > feat_end)
            {
                panic!(
                    "BED12 blocks extend outside chromStart/chromEnd in line '{}'.",
                    line
                );
            }
            if blockstarts
                .windows(2)
                .zip(blocksizes.iter())
                .any(|(starts, size)| starts[0] + *size > starts[1])
            {
                panic!(
                    "BED12 blocks overlap or are out of order in line '{}'.",
                    line
                );
            }
            let (starts, ends): (Vec<u32>, Vec<u32>) = blocksizes
                .into_iter()
                .zip(blockstarts.into_iter())
                .map(|(size, start)| (start, start + size))
                .unzip();
            // Clip exons to the chromosome length: drop any exon that starts
            // beyond it, and truncate one that only partially overflows.
            let (starts, ends): (Vec<u32>, Vec<u32>) = starts
                .into_iter()
                .zip(ends.into_iter())
                .filter(|&(start, _)| start < chromlen)
                .map(|(start, end)| (start, end.min(chromlen)))
                .unzip();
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
            entries += 1;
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
            entries += 1;
        }
    }

    let filename = Path::new(bed_file)
        .file_stem()
        .ok_or_else(|| FileHandlerError::Label {
            path: bed_file.to_string(),
        })?
        .to_string_lossy()
        .into_owned();

    Ok((regions, (filename, entries)))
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

pub fn bwintervals(
    bwfile: &str,
    regions: &Vec<Region>,
    slopregions: &Vec<Vec<Bin>>,
    scale_regions: &Scalingregions,
    blacklist_index: Option<&crate::filtering::BlacklistIndex>,
) -> Vec<Vec<f32>> {
    // For a given bw file, a vector of slopregions (Bin enum))
    // return a vector with for every region a vector of f64.

    // Make sure regions and slopregions are of equal length
    assert_eq!(
        regions.len(),
        slopregions.len(),
        "Regions from bed file and parsed regions (slopped) do not have equal length. Something went wrong during computation."
    );

    // Define return vector, set up bw reader.
    let mut bwvals: Vec<Vec<f32>> = Vec::new();
    let bwf = File::open(bwfile)
        .unwrap_or_else(|e| panic!("Failed to open bigwig file '{}': {}", bwfile, e));
    let mut reader = BigWigRead::open(bwf)
        .unwrap_or_else(|e| panic!("Failed to parse bigwig file '{}': {}", bwfile, e));
    let chromosomes: HashSet<_> = reader
        .chroms()
        .iter()
        .map(|chrom| chrom.name.clone())
        .collect();
    let mut warned_missing = HashSet::new();
    let missing_value = if scale_regions.missingdata_as_zero {
        0.0
    } else {
        f32::NAN
    };

    // Iterate over regions and slopregions synchronously.
    for (sls, region) in slopregions.iter().zip(regions.iter()) {
        if !chromosomes.contains(&region.chrom) {
            if warned_missing.insert(region.chrom.as_str()) {
                eprintln!(
                    "WARNING: Chromosome '{}' is absent from bigWig '{}'; using missing signal.",
                    region.chrom, bwfile
                );
            }
            bwvals.push(vec![missing_value; sls.len()]);
            continue;
        }
        let mut bwval: Vec<f32> = Vec::new();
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
        let (min, max) = if min > max { (0, 0) } else { (min, max) };
        let binvals = reader
            .get_interval(&region.chrom, min as u32, max as u32)
            .unwrap_or_else(|e| {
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
        let gather_vals = |a: u32, b: u32, vals: &mut Vec<f32>| {
            for bp in a..b {
                if blacklist_index.is_some()
                    && blacklist_index
                        .expect("blacklist_index vanished between is_some() check and use")
                        .contains(&region.chrom, bp)
                {
                    continue;
                }
                let v = bwvec[(bp - min) as usize];
                if v.is_nan() {
                    if scale_regions.missingdata_as_zero {
                        vals.push(0.0);
                    }
                } else {
                    vals.push(v);
                }
            }
        };

        // Now we can iterate over the slopped regions, and get the values from the hashmap.
        for bin in sls {
            match bin {
                Bin::Conbin(a, b) => {
                    if a == b && *b == 0 {
                        if scale_regions.missingdata_as_zero {
                            bwval.push(0.0);
                        } else {
                            bwval.push(std::f32::NAN);
                        }
                    } else {
                        let mut vals: Vec<f32> = Vec::new();
                        gather_vals(*a, *b, &mut vals);
                        if vals.is_empty() {
                            if scale_regions.missingdata_as_zero {
                                bwval.push(0.0);
                            } else {
                                bwval.push(std::f32::NAN);
                            }
                        } else {
                            let valrefs: Vec<&f32> = vals.iter().collect();
                            let val = match scale_regions.avgtype.as_str() {
                                "mean" => mean_float(&valrefs),
                                "median" => median_float(&valrefs),
                                "min" => min_float(&valrefs),
                                "max" => max_float(&valrefs),
                                "std" => std_float(&valrefs),
                                "sum" => sum_float(&valrefs),
                                _ => panic!("Unknown avgtype."),
                            };
                            bwval.push(val);
                        }
                    }
                }
                Bin::PaddedConbin(a, b, pad) => {
                    let mut vals: Vec<f32> = Vec::new();
                    gather_vals(*a, *b, &mut vals);
                    if scale_regions.missingdata_as_zero && *pad > 0 {
                        vals.extend(std::iter::repeat(0.0f32).take(*pad as usize));
                    }
                    if vals.is_empty() {
                        if scale_regions.missingdata_as_zero {
                            bwval.push(0.0);
                        } else {
                            bwval.push(std::f32::NAN);
                        }
                    } else {
                        let valrefs: Vec<&f32> = vals.iter().collect();
                        let val = match scale_regions.avgtype.as_str() {
                            "mean" => mean_float(&valrefs),
                            "median" => median_float(&valrefs),
                            "min" => min_float(&valrefs),
                            "max" => max_float(&valrefs),
                            "std" => std_float(&valrefs),
                            "sum" => sum_float(&valrefs),
                            _ => panic!("Unknown avgtype."),
                        };
                        bwval.push(val);
                    }
                }
                Bin::Catbin(pairs) => {
                    let mut vals: Vec<f32> = Vec::new();

                    for (start, end) in pairs {
                        if start == end && *end == 0 {
                            continue;
                        }
                        gather_vals(*start, *end, &mut vals);
                    }

                    // Handle case where no valid values exist
                    if vals.is_empty() {
                        if scale_regions.missingdata_as_zero {
                            bwval.push(0.0);
                        } else {
                            bwval.push(std::f32::NAN);
                        }
                    } else {
                        let valrefs: Vec<&f32> = vals.iter().collect();
                        let val = match scale_regions.avgtype.as_str() {
                            "mean" => mean_float(&valrefs),
                            "median" => median_float(&valrefs),
                            "min" => min_float(&valrefs),
                            "max" => max_float(&valrefs),
                            "std" => std_float(&valrefs),
                            "sum" => sum_float(&valrefs),
                            _ => panic!("Unknown avgtype."),
                        };
                        bwval.push(val);
                    }
                }
                Bin::PaddedCatbin(pairs, pad) => {
                    let mut vals: Vec<f32> = Vec::new();

                    for (start, end) in pairs {
                        if start == end && *end == 0 {
                            continue;
                        }
                        gather_vals(*start, *end, &mut vals);
                    }
                    if scale_regions.missingdata_as_zero && *pad > 0 {
                        vals.extend(std::iter::repeat(0.0f32).take(*pad as usize));
                    }

                    if vals.is_empty() {
                        if scale_regions.missingdata_as_zero {
                            bwval.push(0.0);
                        } else {
                            bwval.push(std::f32::NAN);
                        }
                    } else {
                        let valrefs: Vec<&f32> = vals.iter().collect();
                        let val = match scale_regions.avgtype.as_str() {
                            "mean" => mean_float(&valrefs),
                            "median" => median_float(&valrefs),
                            "min" => min_float(&valrefs),
                            "max" => max_float(&valrefs),
                            "std" => std_float(&valrefs),
                            "sum" => sum_float(&valrefs),
                            _ => panic!("Unknown avgtype."),
                        };
                        bwval.push(val);
                    }
                }
            }
        }
        assert_eq!(
            bwval.len(),
            scale_regions.cols_expected / scale_regions.bwfiles
        );
        bwvals.push(bwval);
    }
    bwvals
}
