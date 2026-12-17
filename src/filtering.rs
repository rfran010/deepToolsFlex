use crate::calc::median;
use crate::covcalc::Region;
use rayon::ThreadPoolBuilder;
use rayon::prelude::*;
use rust_htslib::bam::{IndexedReader, Read, Record, ext::BamRecordExtensions};
use std::collections::HashMap;

#[derive(Clone)]
pub struct BlacklistIndex {
    // Maps chromosome name to sorted list of (start, end) tuples
    chroms: HashMap<String, Vec<(u32, u32)>>,
}

impl BlacklistIndex {
    pub fn from_regions(regions: &[Region]) -> Self {
        let mut chroms: HashMap<String, Vec<(u32, u32)>> = HashMap::new();
        for r in regions {
            chroms
                .entry(r.chrom.clone())
                .or_default()
                .push((r.get_startu(), r.get_endu()));
        }
        for intervals in chroms.values_mut() {
            intervals.sort_unstable();
            let mut merged: Vec<(u32, u32)> = Vec::with_capacity(intervals.len());
            for &(start, end) in intervals.iter() {
                if let Some(last) = merged.last_mut().filter(|last| last.1 >= start) {
                    last.1 = last.1.max(end);
                } else {
                    merged.push((start, end));
                }
            }
            *intervals = merged;
        }
        Self { chroms }
    }

    pub fn contains(&self, chrom: &str, pos: u32) -> bool {
        self.overlaps(chrom, pos, pos.saturating_add(1))
    }

    pub fn covers(&self, chrom: &str, start: u32, end: u32) -> bool {
        self.chroms.get(chrom).is_some_and(|intervals| {
            let index = intervals.partition_point(|&(_, right)| right <= start);
            start < end
                && intervals
                    .get(index)
                    .is_some_and(|&(left, right)| left <= start && end <= right)
        })
    }

    pub fn overlaps(&self, chrom: &str, start: u32, end: u32) -> bool {
        self.chroms.get(chrom).is_some_and(|intervals| {
            let index = intervals.partition_point(|&(_, right)| right <= start);
            start < end && intervals.get(index).is_some_and(|&(left, _)| left < end)
        })
    }
}

#[derive(Clone)]
pub struct Alignmentfilters {
    pub blacklist: Option<Vec<Region>>,
    pub(crate) blacklist_index: Option<BlacklistIndex>,
    pub minmappingquality: u8,
    pub samflaginclude: u16,
    pub samflagexclude: u16,
    pub minfraglen: u32,
    pub maxfraglen: u32,
    pub mnase: bool,
    pub offset: (i32, i32),
    pub filterrnastrand: String,
    pub extendreads: bool,
    pub extendreadslen: u32,
    pub extendreads_auto: bool,
    pub centerreads: bool,
    pub filter: bool,
    pub manipulate: bool,
}
impl Alignmentfilters {
    pub fn new(
        blacklist: Option<Vec<Region>>,
        minmappingquality: Option<u8>,
        samflaginclude: Option<u16>,
        samflagexclude: Option<u16>,
        minfraglen: Option<u32>,
        maxfraglen: Option<u32>,
        mnase: Option<bool>,
        offset: Option<(i32, i32)>,
        filterrnastrand: Option<String>,
        extendreads: Option<bool>,
        extendreadslen: Option<u32>,
        centerreads: Option<bool>,
    ) -> Self {
        // Go through the arguments, and if they are not set or have default values, we set a filter boolean to false.
        // Only when filtering needs to happen the filterrecord will be invoked, for performance.
        let mut filter: bool = false;
        let mut manipulate: bool = false;
        let _mmq = minmappingquality.unwrap_or(0);
        let _sfi = samflaginclude.unwrap_or(0);
        let _sfe = samflagexclude.unwrap_or(0);
        let _mifl = minfraglen.unwrap_or(0);
        let _mafl = maxfraglen.unwrap_or(0);
        let _mnase = mnase.unwrap_or(false);
        let _offset = offset.unwrap_or((0, 0));
        let _frs = filterrnastrand.unwrap_or(String::from("None"));
        let _extend = extendreads.unwrap_or(false);
        let _extendreadslen = extendreadslen.unwrap_or(0);
        let _extend_auto = _extend && _extendreadslen == 0;
        let _center = centerreads.unwrap_or(false);

        // Set the manipulate bool for a quick escape in case manipulation is not needed.
        if _offset != (0, 0) || _mnase || _extend {
            manipulate = true;
        }

        // Set the filter bool for a quick escape in case filtering is not needed.
        if _mmq > 0
            || _sfi > 0
            || _sfe > 0
            || _mifl > 0
            || _mafl > 0
            || _frs != "None"
            || blacklist.is_some()
        {
            filter = true;
        }

        let blacklist_index = if let Some(bl) = blacklist.as_ref() {
            Some(BlacklistIndex::from_regions(bl))
        } else {
            None
        };

        Self {
            blacklist_index,
            blacklist: blacklist,
            minmappingquality: _mmq,
            samflaginclude: _sfi,
            samflagexclude: _sfe,
            minfraglen: _mifl,
            maxfraglen: _mafl,
            mnase: _mnase,
            offset: _offset,
            filterrnastrand: _frs,
            extendreads: _extend,
            extendreadslen: _extendreadslen,
            extendreads_auto: _extend_auto,
            centerreads: _center,
            filter: filter,
            manipulate: manipulate,
        }
    }

    pub fn set_extendreadslen(&mut self, bamfile: &str, nproc: usize, regions: &Vec<Region>) {
        const FREAD: u16 = 0x40;
        let pool = ThreadPoolBuilder::new()
            .num_threads(nproc)
            .build()
            .unwrap_or_else(|e| {
                panic!(
                    "Failed to build a thread pool with {} threads: {}",
                    nproc, e
                )
            });
        let fraglens: Vec<u32> = pool.install(|| {
            regions
                .par_iter()
                .flat_map(|i| {
                    let mut bam = IndexedReader::from_path(bamfile).unwrap_or_else(|e| {
                        panic!("Failed to open indexed BAM file '{}': {}", bamfile, e)
                    });
                    bam.fetch((i.chrom.as_str(), i.get_startu(), i.get_endu()))
                        .expect(&format!("Error fetching region: {:?}", i));
                    let mut fraglens: Vec<u32> = vec![];
                    for record in bam.records() {
                        let record = record.expect("Error parsing record.");
                        if record.is_paired()
                            && record.is_proper_pair()
                            && (record.flags() & FREAD != 0)
                        {
                            fraglens.push(record.insert_size().abs() as u32);
                        }
                    }
                    fraglens
                })
                .collect()
        });
        if fraglens.len() > 0 {
            let medlen = median(fraglens);
            self.extendreadslen = medlen.ceil() as u32;
        } else {
            panic!("No proper pairs found in the given regions. Please check your input.");
        }
    }

    pub fn filter_record(&self, rec: &Record, chrom: &str) -> bool {
        // Decides filtering of a record. The bool return is used to 'continue', i.e. skip the record.
        if rec.is_unmapped() {
            return true;
        } else if !self.filter {
            return false;
        } else {
            // True filtering.
            // quality > samflags > min/max fraglen
            // quality
            if rec.mapq() < self.minmappingquality {
                return true;
            }
            // samflags
            if self.samflaginclude > 0 {
                if (rec.flags() & self.samflaginclude) != self.samflaginclude {
                    return true;
                }
            }
            if self.samflagexclude > 0 {
                if (rec.flags() & self.samflagexclude) != 0 {
                    return true;
                }
            }
            // min/max fraglen
            if self.minfraglen != 0 || self.maxfraglen != 0 {
                let maxfraglen = if self.maxfraglen == 0 {
                    u32::MAX
                } else {
                    self.maxfraglen
                };
                let template = rec.insert_size().unsigned_abs();
                let length = if rec.is_paired() && template > 0 {
                    template
                } else if rec.is_paired() {
                    use rust_htslib::bam::record::Cigar;
                    rec.cigar()
                        .iter()
                        .filter_map(|op| match *op {
                            Cigar::Match(length)
                            | Cigar::Del(length)
                            | Cigar::Equal(length)
                            | Cigar::Diff(length) => Some(u64::from(length)),
                            _ => None,
                        })
                        .sum()
                } else {
                    rec.aligned_blocks()
                        .map(|[start, end]| (end - start) as u64)
                        .sum()
                };
                if length < u64::from(self.minfraglen) || length > u64::from(maxfraglen) {
                    return true;
                }
            }
            // filterrnastrand
            if self.filterrnastrand.as_str() != "None" {
                match (self.filterrnastrand.as_str(), rec.is_paired()) {
                    ("forward", true) => {
                        if !((rec.flags() & 144 == 128) || (rec.flags() & 96 == 64)) {
                            return true;
                        }
                    }
                    ("forward", false) => {
                        if !(rec.flags() & 16 == 16) {
                            return true;
                        }
                    }
                    ("reverse", true) => {
                        if !((rec.flags() & 144 == 144) || (rec.flags() & 96 == 96)) {
                            return true;
                        }
                    }
                    ("reverse", false) => {
                        if !(rec.flags() & 16 == 0) {
                            return true;
                        }
                    }
                    _ => {
                        panic!(
                            "filterrnastrand should be either forward or reverse. {:?} is not supported.",
                            self.filterrnastrand
                        )
                    }
                }
            }
            if self.blacklist.is_some() {
                return self.rec_in_blacklist(rec, chrom);
            }
            false
        }
    }

    pub fn manipulate_record(&self, rec: &Record) -> Option<Vec<u32>> {
        // Not just simple yes - no filtering, but actually manipulating the record.
        // In general, this is the case for MNase mode, offset, extendreads and centerreads.
        if self.mnase {
            // MNase mode, take only middle bps of the fragment

            // only retain proper pairs and forward read.
            let rinsertsize = rec.insert_size().abs() as u32;
            if rec.is_proper_pair() && !rec.is_reverse() && rinsertsize > 1 {
                // Not sure why the insert size test is here, but note we always filter prior to manipulating.
                let recpos: u32 = rec.pos() as u32;
                let frag_start = (recpos + rinsertsize / 2).saturating_sub(1);

                // Even fragment length: the two central bases; odd: the central
                // base and its two neighbours (three bases, as documented).
                if rinsertsize % 2 == 0 {
                    return Some((frag_start..frag_start + 2).collect());
                } else {
                    return Some((frag_start..frag_start + 3).collect());
                }
            }
            return None;
        }
        if self.offset != (0, 0) {
            let mut blockvec: Vec<u32> = self.rec_blocks_for_offset(rec);

            let blocklen = blockvec.len() as i32;

            // Convert potential negative indices to positive indices
            // It could be that for the offset only one value is given, in which case we only use that site
            if self.offset.1 == 0 {
                let pos = if self.offset.0 < 0 {
                    blocklen + self.offset.0
                } else {
                    self.offset.0 - 1
                };
                if pos < 0 || pos >= blocklen {
                    return None;
                }

                if rec.is_reverse() {
                    blockvec.reverse();
                    blockvec = blockvec[pos as usize..pos as usize + 1].to_vec();
                    blockvec.reverse();
                    return Some(blockvec);
                } else {
                    blockvec = blockvec[pos as usize..pos as usize + 1].to_vec();
                    return Some(blockvec);
                }
            } else {
                let start = if self.offset.0 < 0 {
                    blocklen + self.offset.0
                } else {
                    self.offset.0 - 1
                };
                let end = if self.offset.1 < 0 {
                    blocklen + self.offset.1 + 1
                } else {
                    self.offset.1
                };

                let start = start.clamp(0, blocklen);
                let end = end.clamp(0, blocklen);
                if start >= end {
                    return None;
                }
                if rec.is_reverse() {
                    blockvec.reverse();
                    blockvec = blockvec[start as usize..end as usize].to_vec();
                    blockvec.reverse();
                    return Some(blockvec);
                } else {
                    blockvec = blockvec[start as usize..end as usize].to_vec();
                    return Some(blockvec);
                }
            }
        }
        if self.extendreads {
            // Extend reads
            let blockvec = self.rec_extension(rec);
            return Some(blockvec);
        }
        return None;
    }

    fn is_proper_pair_precise(&self, rec: &Record, max_paired_fragment_length: i64) -> bool {
        if !rec.is_proper_pair() || rec.is_mate_unmapped() || rec.insert_size() == 0 {
            return false;
        }
        if rec.tid() != rec.mtid() {
            return false;
        }
        if rec.insert_size().abs() > max_paired_fragment_length {
            return false;
        }
        if rec.is_reverse() == rec.is_mate_reverse() {
            return false;
        }
        if rec.is_reverse() {
            rec.pos() >= rec.mpos()
        } else {
            rec.pos() <= rec.mpos()
        }
    }

    pub fn rec_blocks_for_offset(&self, rec: &Record) -> Vec<u32> {
        let mut blocks: Vec<(i64, i64)> = rec
            .aligned_blocks()
            .map(|x| (x[0] as i64, x[1] as i64))
            .collect();

        if self.extendreads {
            let query_len: i64 = rec.seq_len_from_cigar(false) as i64;

            if self.is_proper_pair_precise(rec, self.paired_extension_limit() as i64) {
                if rec.is_reverse() {
                    let foo = (rec.mpos(), rec.reference_start());
                    if foo.0 < foo.1 {
                        blocks.insert(0, foo);
                    }
                } else {
                    let foo = (
                        rec.reference_end(),
                        rec.reference_end() + rec.insert_size().abs() - query_len,
                    );
                    if foo.0 < foo.1 {
                        blocks.push(foo);
                    }
                }
            } else {
                if rec.is_reverse() {
                    let mut start = rec.reference_start() - self.extendreadslen as i64 + query_len;
                    if start < 0 {
                        start = 0;
                    }
                    let foo = (start, rec.reference_start());
                    if foo.0 < foo.1 {
                        blocks.insert(0, foo);
                    }
                } else {
                    let foo = (
                        rec.reference_end(),
                        rec.reference_end() + self.extendreadslen as i64 - query_len,
                    );
                    if foo.0 < foo.1 {
                        blocks.push(foo);
                    }
                }
            }
        }

        let mut stretch: Vec<u32> = Vec::new();
        for (s, e) in blocks {
            stretch.extend((s.max(0) as u32)..(e.max(0) as u32));
        }

        stretch
    }

    pub fn rec_extension(&self, rec: &Record) -> Vec<u32> {
        let read_len: i64 = rec.seq_len_from_cigar(false) as i64;
        let is_pe = self.is_proper_pair_precise(rec, self.paired_extension_limit() as i64);

        if !self.extendreads_auto && (self.extendreadslen as i64) <= read_len {
            let mut blockvec: Vec<u32> = Vec::new();
            rec.aligned_blocks().for_each(|x| {
                blockvec.extend(x[0] as u32..x[1] as u32);
            });
            return blockvec;
        }

        let (mut fragment_start, mut fragment_end): (i64, i64) = if is_pe {
            if rec.is_reverse() {
                (rec.mpos(), rec.reference_end())
            } else {
                (
                    rec.reference_start(),
                    rec.reference_start() + rec.insert_size().abs(),
                )
            }
        } else if rec.is_reverse() {
            (
                rec.reference_end() - self.extendreadslen as i64,
                rec.reference_end(),
            )
        } else {
            (
                rec.reference_start(),
                rec.reference_start() + self.extendreadslen as i64,
            )
        };

        if self.centerreads && fragment_end > fragment_start {
            let fragment_center =
                fragment_end as f64 - (fragment_end - fragment_start) as f64 / 2.0;
            fragment_start = (fragment_center - read_len as f64 / 2.0).trunc() as i64;
            fragment_end = fragment_start + read_len;
        }

        (fragment_start.max(0) as u32..fragment_end.max(0) as u32).collect()
    }

    fn paired_extension_limit(&self) -> u32 {
        if self.maxfraglen > 0 {
            self.maxfraglen
        } else {
            self.extendreadslen.saturating_mul(4)
        }
    }

    pub fn max_extension(&self) -> u32 {
        self.paired_extension_limit().max(self.extendreadslen)
    }

    pub fn rec_in_blacklist(&self, rec: &Record, chrom: &str) -> bool {
        self.blacklist_index.as_ref().is_some_and(|index| {
            index.overlaps(
                chrom,
                rec.reference_start() as u32,
                rec.reference_end() as u32,
            )
        })
    }
}
