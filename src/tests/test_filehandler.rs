use crate::covcalc::Gtfparse;
use crate::covcalc::Revalue;
use crate::filehandler::{is_bed_or_gtf, read_bedfile, read_gtffile, write_covfile};
use bigtools::Value;
use std::collections::HashMap;
use std::io::Write;
use tempfile::{NamedTempFile, tempdir};

fn write_bed(contents: &str) -> NamedTempFile {
    let mut f = NamedTempFile::new().expect("Failed to create temp BED file");
    write!(f, "{}", contents).expect("Failed to write temp BED file");
    f
}

#[test]
fn test_metagene_keeps_duplicate_identifiers_on_different_chromosomes_separate() {
    let gtf = write_bed(
        "chr4\ttest\tgene\t101\t200\t.\t+\t.\tgene_name \"shared\";\n\
         chr4\ttest\texon\t101\t120\t.\t+\t.\tgene_name \"shared\";\n\
         GL456350.1\ttest\tgene\t301\t400\t.\t+\t.\tgene_name \"shared\";\n\
         GL456350.1\ttest\texon\t301\t330\t.\t+\t.\tgene_name \"shared\";\n",
    );
    let chrom_names = ["chr4".to_string(), "GL456350.1".to_string()];
    let gtfparse = Gtfparse {
        metagene: true,
        txnid: "gene".to_string(),
        exonid: "exon".to_string(),
        txniddesignator: "gene_name".to_string(),
    };

    let (regions, (_, entries)) = read_gtffile(
        &gtf.path().to_string_lossy().into_owned(),
        &gtfparse,
        chrom_names.iter().collect(),
    );

    assert_eq!(entries, 2);
    assert_eq!(regions.len(), 2);
    assert_eq!(regions[0].name, "shared");
    assert_eq!(regions[1].name, "shared");
    assert_eq!(regions[0].chrom, "chr4");
    assert_eq!(regions[1].chrom, "GL456350.1");
}

#[test]
fn test_read_bedfile_skips_start_ge_end_bed3() {
    let bed = write_bed("chr1\t100\t200\nchr1\t8000\t3000\nchr1\t300\t400\n");
    let mut chroms: HashMap<String, u32> = HashMap::new();
    chroms.insert("chr1".to_string(), 1_000_000);

    let (regions, (_label, entries)) =
        read_bedfile(&bed.path().to_string_lossy().into_owned(), false, &chroms)
            .expect("read_bedfile failed");

    assert_eq!(entries, 2);
    assert_eq!(regions.len(), 2);
    assert_eq!(regions[0].start, Revalue::U(100));
    assert_eq!(regions[0].end, Revalue::U(200));
    assert_eq!(regions[0].regionlength, 100);
    assert_eq!(regions[1].start, Revalue::U(300));
    assert_eq!(regions[1].end, Revalue::U(400));
    assert_eq!(regions[1].regionlength, 100);
}

#[test]
fn test_read_bedfile_skips_start_ge_end_bed6() {
    let bed = write_bed(
        "chr1\t100\t200\tgeneA\t.\t+\nchr1\t13714\t11649\tgeneB\t.\t-\nchr1\t300\t400\tgeneC\t.\t-\n",
    );
    let mut chroms: HashMap<String, u32> = HashMap::new();
    chroms.insert("chr1".to_string(), 1_000_000);

    let (regions, (_label, entries)) =
        read_bedfile(&bed.path().to_string_lossy().into_owned(), false, &chroms)
            .expect("read_bedfile failed");

    assert_eq!(entries, 2);
    assert_eq!(regions.len(), 2);
    assert_eq!(regions[0].name, "geneA");
    assert_eq!(regions[1].name, "geneC");
}

#[test]
fn test_read_bedfile_skips_start_eq_end() {
    let bed = write_bed("chr1\t100\t200\nchr1\t150\t150\n");
    let mut chroms: HashMap<String, u32> = HashMap::new();
    chroms.insert("chr1".to_string(), 1_000_000);

    let (regions, (_label, entries)) =
        read_bedfile(&bed.path().to_string_lossy().into_owned(), false, &chroms)
            .expect("read_bedfile failed");

    assert_eq!(entries, 1);
    assert_eq!(regions.len(), 1);
}

#[test]
fn test_read_bedfile_accepts_and_normalizes_arbitrary_columns() {
    let bed = write_bed(
        "chr1\t10\t20\tnamed\n\
         chr1\t20\t30\t+\textra\n\
         chr1\t30\t40\tnamed_minus\t-\textra\textra2\n\
         chr1\t35\t45\tbed_five\t7\n\
         chr1\t40\t50\tproper\t42\t-\textra\textra2\textra3\n\
         chr1\t50\t60\ttwelve_generic\t0\t+\tnot\ta\tvalid\tbed12\tblock\trecord\n",
    );
    let chroms = HashMap::from([("chr1".to_string(), 1_000)]);

    let (regions, (_, entries)) =
        read_bedfile(&bed.path().to_string_lossy().into_owned(), false, &chroms)
            .expect("read_bedfile failed");

    assert_eq!(entries, 6);
    assert_eq!(regions[0].name, "named");
    assert_eq!(regions[0].strand, ".");
    assert_eq!(regions[1].name, "Reg2");
    assert_eq!(regions[1].strand, "+");
    assert_eq!(regions[1].score, ".");
    assert_eq!(regions[2].name, "named_minus");
    assert_eq!(regions[2].strand, "-");
    assert_eq!(regions[2].score, ".");
    assert_eq!(regions[3].name, "bed_five");
    assert_eq!(regions[3].score, "7");
    assert_eq!(regions[3].strand, ".");
    assert_eq!(regions[4].name, "proper");
    assert_eq!(regions[4].strand, "-");
    assert_eq!(regions[4].score, "42");
    assert_eq!(regions[5].name, "twelve_generic");
    assert_eq!(regions[5].strand, "+");
}

#[test]
#[should_panic(expected = "BED12 exon/metagene functionality requires exactly 12 columns")]
fn test_metagene_requires_exactly_bed12() {
    let bed = write_bed("chr1\t10\t20\tname\t+\textra\textra\n");
    let chroms = HashMap::from([("chr1".to_string(), 1_000)]);
    let _ = read_bedfile(&bed.path().to_string_lossy().into_owned(), true, &chroms);
}

#[test]
fn test_metagene_validates_bed12_block_types() {
    let bed = write_bed("chr1\t10\t20\tname\t0\t+\t10\t20\t0\tbad\t10\t0\n");
    let chroms = HashMap::from([("chr1".to_string(), 1_000)]);
    let error = read_bedfile(&bed.path().to_string_lossy().into_owned(), true, &chroms)
        .expect_err("invalid BED12 blockCount should fail");
    assert!(error.to_string().contains("blockCount"));
}

#[test]
fn test_nine_column_bed_is_not_misclassified_as_gtf() {
    let bed = write_bed("chr1\t10\t20\tname\t0\t+\textra\textra\textra\n");
    assert_eq!(
        is_bed_or_gtf(&bed.path().to_string_lossy()).expect("file sniffing failed"),
        "bed".to_string()
    );
}

#[test]
fn test_region_reader_missing_file_is_err() {
    let directory = tempdir().expect("Failed to create temporary directory");
    let missing = directory.path().join("missing.bed");
    let chroms = HashMap::from([("chr1".to_string(), 1_000)]);

    assert!(read_bedfile(&missing.to_string_lossy().into_owned(), false, &chroms).is_err());
    assert!(is_bed_or_gtf(&missing.to_string_lossy()).is_err());
}

#[test]
fn test_read_bedfile_reports_non_numeric_start() {
    let bed = write_bed("chr1\tnot-a-number\t20\tname\n");
    let chroms = HashMap::from([("chr1".to_string(), 1_000)]);

    let error = read_bedfile(&bed.path().to_string_lossy().into_owned(), false, &chroms)
        .expect_err("invalid BED coordinate should fail");
    assert!(error.to_string().contains("chr1\tnot-a-number\t20\tname"));
}

#[test]
fn test_write_covfile_reports_missing_output_directory() {
    let directory = tempdir().expect("Failed to create temporary directory");
    let output = directory.path().join("missing").join("output.bg");
    let values = vec![(
        "chr1".to_string(),
        Value {
            start: 0,
            end: 10,
            value: 1.0,
        },
    )];

    assert!(
        write_covfile(
            values.into_iter(),
            &output.to_string_lossy(),
            "bedgraph",
            HashMap::new(),
            "none",
            "auto",
        )
        .is_err()
    );
}
