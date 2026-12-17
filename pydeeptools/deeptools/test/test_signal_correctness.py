import gzip
import json

import numpy as np
import pyBigWig
import pysam
import pytest

from deeptools import (
    bamCompare2,
    bamCoverage2,
    bigwigAverage,
    computeMatrix2,
    computeMatrixOperations,
    multiBamSummary2,
    multiBigwigSummary,
    plotPCA,
)


def bam_file(path, alignments, *, sequences=True):
    header = {"HD": {"SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 200}, {"SN": "chr2", "LN": 100}]}
    with pysam.AlignmentFile(path, "wb", header=header) as writer:
        for index, (chrom, start, cigar) in enumerate(alignments):
            read = pysam.AlignedSegment()
            read.query_name = f"read{index}"
            read.reference_id = chrom
            read.reference_start = start
            read.mapping_quality = 60
            read.cigarstring = cigar
            if sequences:
                read.query_sequence = "A" * read.infer_query_length()
            writer.write(read)
    pysam.index(str(path))
    return str(path)


def bedgraph(tool, tmp_path, args):
    path = tmp_path / "coverage.bg"
    tool.main([*args, "-o", str(path), "--outFileFormat", "bedgraph", "-p", "1"])
    return [(chrom, int(start), int(end), float(value))
            for chrom, start, end, value in (line.split() for line in path.read_text().splitlines())]


def bigwig(path, chrom, intervals):
    with pyBigWig.open(str(path), "w") as writer:
        writer.addHeader([(chrom, 200)])
        for start, end, value in intervals:
            writer.addEntries([chrom], [start], ends=[end], values=[value])
    return str(path)


def matrix_file(path):
    with gzip.open(path, "rt") as handle:
        header = json.loads(next(handle)[1:])
        rows = [line.rstrip().split("\t") for line in handle]
    return header, [row[3] for row in rows], np.array([row[6:] for row in rows], dtype=float)


def test_regional_coverage_matches_full_bam_normalization_and_bins(tmp_path):
    bam = bam_file(tmp_path / "test.bam", [(0, 42, "20M"), (1, 30, "20M")])
    args = ["-b", bam, "--binSize", "50", "--normalizeUsing", "CPM", "--scaleFactor", "0.000002"]
    whole = bedgraph(bamCoverage2, tmp_path, args)
    assert whole[:2] == [("chr1", 0, 100, 1.0), ("chr1", 100, 200, 0.0)]
    cropped = bedgraph(bamCoverage2, tmp_path, [*args, "--region", "chr1:47:80"])
    assert cropped == [("chr1", 47, 80, 1.0)]


def test_regional_coverage_infers_extension_from_pair_outside_region(tmp_path):
    path = tmp_path / "paired.bam"
    header = {"HD": {"SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 200}]}
    with pysam.AlignmentFile(path, "wb", header=header) as writer:
        for start, mate, flag, template_length in [(10, 70, 99, 70), (70, 10, 147, -70)]:
            read = pysam.AlignedSegment()
            read.query_name = "pair"
            read.flag = flag
            read.reference_id = read.next_reference_id = 0
            read.reference_start = start
            read.next_reference_start = mate
            read.template_length = template_length
            read.mapping_quality = 60
            read.cigarstring = "10M"
            read.query_sequence = "A" * 10
            writer.write(read)
    pysam.index(str(path))
    common = ["--binSize", "10", "--extendReads", "--region", "chr1:30:40"]
    expected = [("chr1", 30, 40, 2.0)]
    assert bedgraph(bamCoverage2, tmp_path, ["-b", str(path), *common]) == expected
    assert bedgraph(bamCompare2, tmp_path, ["-b1", str(path), "-b2", str(path), *common,
                                          "--scaleFactors", "1:1", "--operation", "first"]) == expected


def test_bam_smoothing_center_and_subcent_values(tmp_path):
    bam = bam_file(tmp_path / "test.bam", [(0, 0, "8M"), (0, 101, "8M")])
    common = ["-b", bam, "--binSize", "50", "--scaleFactor", "0.002"]
    plain = bedgraph(bamCoverage2, tmp_path, common)
    assert plain[0][-1] == pytest.approx(0.002)
    assert bedgraph(bamCoverage2, tmp_path, [*common, "--centerReads", "--smoothLength", "75"]) == plain
    compare = ["-b1", bam, "-b2", bam, "--binSize", "50", "--scaleFactors", "1:1", "--operation", "first"]
    separate = bedgraph(bamCompare2, tmp_path, [*compare, "--skipZeroOverZero"])
    assert separate == [("chr1", 0, 50, 1.0), ("chr1", 100, 150, 1.0)]
    smoothed = bedgraph(bamCompare2, tmp_path, [*compare, "--smoothLength", "100"])
    assert smoothed[1][-1] == pytest.approx(0.5)
    zeros = bedgraph(bamCompare2, tmp_path, [*compare, "--scaleFactors", "0:0"])
    assert all(value == 0 for *_, value in zeros)


def test_rpgc_without_sequence_and_offset_range(tmp_path):
    bam = bam_file(tmp_path / "stripped.bam", [(0, 10, "10M")], sequences=False)
    args = ["-b", bam, "--binSize", "10", "--normalizeUsing", "RPGC", "--effectiveGenomeSize", "100"]
    assert any(start == 10 and value == pytest.approx(10.0)
               for _, start, _, value in bedgraph(bamCoverage2, tmp_path, args))
    assert any(start == 10 and value == 1 for _, start, _, value in
               bedgraph(bamCoverage2, tmp_path, ["-b", bam, "--binSize", "10", "--Offset", "1", "60"]))


def test_metagene_counts_spliced_alignment_once_and_skips_introns(tmp_path):
    bam = bam_file(tmp_path / "spliced.bam", [(0, 10, "10M20N10M")])
    intervals = tmp_path / "intervals.bed"
    intervals.write_text("chr1\t25\t32\tintron\n")
    output = tmp_path / "counts.npz"
    args = ["BED-file", "--BED", str(intervals), "-b", bam, "-o", str(output), "-p", "1"]
    multiBamSummary2.main(args)
    np.testing.assert_array_equal(np.load(output)["matrix"], [[0]])
    intervals.write_text("chr1\t10\t50\tgene\t.\t+\t0\t0\t.\t3\t10,5,10\t30,0,0\n")
    multiBamSummary2.main([*args, "--metagene"])
    np.testing.assert_array_equal(np.load(output)["matrix"], [[1]])


def test_skip_zeros_thresholds_and_scaling_in_signal_space(tmp_path):
    signal = bigwig(tmp_path / "signal.bw", "chr1", [
        (10, 20, 0.0), (40, 50, -2.0), (50, 60, 2.0), (80, 100, 3.0),
    ])
    bed = tmp_path / "regions.bed"
    bed.write_text("chr1\t10\t30\tzero_missing\nchr1\t40\t60\tsigned\n"
                   "chr1\t60\t80\tmissing\nchr1\t80\t100\tpositive\n")
    out = tmp_path / "matrix.gz"
    args = ["reference-point", "-R", str(bed), "-S", signal, "-b", "0", "-a", "20", "-bs", "10",
            "--absoluteValues", "never", "-p", "1", "-o", str(out)]
    computeMatrix2.main([*args, "--skipZeros", "--scale", "-1", "--sortRegions", "ascend"])
    _, names, values = matrix_file(out)
    assert names == ["positive", "signed"]
    np.testing.assert_array_equal(values, [[-3, -3], [2, -2]])
    computeMatrix2.main([*args, "--skipZeros", "--minThreshold", "0"])
    header, names, _ = matrix_file(out)
    assert names == ["positive"]
    assert header["min threshold"] == 0 and header["thresholds applied"]
    with pytest.raises(ValueError, match="All regions were removed"):
        computeMatrix2.main([*args, "--skipZeros", "--scale", "0"])


@pytest.mark.parametrize("anchor, expected", [
    ("TSS", [[1, 1, 1, 1, 1, 1]]),
    ("TES", [[1, 1, 1, 1, 1, 1]]),
    ("center", [[1, 1, 1, 1, 1, 1]]),
])
def test_nanafterend_masks_correct_side_for_both_strands(tmp_path, anchor, expected):
    signal = bigwig(tmp_path / "signal.bw", "chr1", [(0, 200, 1.0)])
    bed = tmp_path / "regions.bed"
    bed.write_text("chr1\t50\t70\tplus\t0\t+\nchr1\t100\t120\tminus\t0\t-\n")
    out = tmp_path / "matrix.gz"
    computeMatrix2.main(["reference-point", "-R", str(bed), "-S", signal, "-b", "30", "-a", "30", "-bs", "10",
                         "--referencePoint", anchor, "--nanAfterEnd", "--sortRegions", "keep", "-o", str(out)])
    expected = np.asarray(expected, dtype=float)
    if anchor == "TSS":
        expected[0, -1] = np.nan
    elif anchor == "TES":
        expected[0, 0] = np.nan
    else:
        expected[0, [0, 1, 4, 5]] = np.nan
    np.testing.assert_allclose(matrix_file(out)[2], np.repeat(expected, 2, axis=0))


def test_inline_bed_groups_and_sort_round_trip(tmp_path):
    signal = bigwig(tmp_path / "signal.bw", "chrM", [(0, 200, 1.0)])
    bed = tmp_path / "regions.bed"
    bed.write_text("MT\t50\t60\n# first\nMT\t80\t90\tsecond\n# next\n")
    out = tmp_path / "matrix.gz"
    sorted_out = tmp_path / "sorted.gz"
    computeMatrix2.main(["reference-point", "-R", str(bed), "-S", signal, "-b", "0", "-a", "10", "-bs", "10",
                         "-p", "1", "-o", str(out)])
    computeMatrixOperations.main(["sort", "-m", str(out), "-R", str(bed), "-o", str(sorted_out)])
    header, names, values = matrix_file(sorted_out)
    assert header["group_labels"] == ["first", "next"]
    assert header["group_boundaries"] == [0, 1, 2]
    assert names == ["Reg1", "second"]
    np.testing.assert_array_equal(values, [[1], [1]])


def test_blacklist_masks_nested_intervals_and_keeps_the_end_base(tmp_path):
    signal = bigwig(tmp_path / "signal.bw", "chr1", [
        (13, 15, 99.0), (15, 18, 2.0), (25, 35, 99.0),
    ])
    bed = tmp_path / "regions.bed"
    bed.write_text("chr1\t13\t18\tleft\nchr1\t25\t30\tright\n")
    blacklist = tmp_path / "blacklist.bed"
    blacklist.write_text("chr1\t13\t15\nchr1\t20\t35\nchr1\t21\t24\n")
    out = tmp_path / "matrix.gz"
    computeMatrix2.main(["reference-point", "-R", str(bed), "-S", signal, "-b", "0", "-a", "5", "-bs", "5",
                         "-bl", str(blacklist), "--sortRegions", "keep", "-p", "1", "-o", str(out)])
    np.testing.assert_allclose(matrix_file(out)[2], [[2.0], [np.nan]])
    computeMatrix2.main(["reference-point", "-R", str(bed), "-S", signal, "-b", "0", "-a", "5", "-bs", "5",
                         "-bl", str(blacklist), "--sortRegions", "keep", "--missingDataAsZero", "-p", "1", "-o", str(out)])
    np.testing.assert_allclose(matrix_file(out)[2], [[2.0], [np.nan]])


def test_track_zscore_independent_of_interval_collapse(tmp_path):
    bam = bam_file(tmp_path / "weighted.bam", [(0, 10, "5M"), (0, 25, "5M")])
    args = ["-b", bam, "--binSize", "5", "--transform", "zscore"]
    collapsed = bedgraph(bamCoverage2, tmp_path, args)
    full = bedgraph(bamCoverage2, tmp_path, [*args, "--no_collapse"])
    def expand(rows):
        return [value for _, start, end, value in rows for _ in range(start, end)]
    assert len(collapsed) < len(full)
    np.testing.assert_allclose(expand(collapsed), expand(full))


def test_missing_replicate_chromosome_does_not_dilute_mean(tmp_path):
    present = bigwig(tmp_path / "present.bw", "chr1", [(0, 200, 8.0)])
    absent = bigwig(tmp_path / "absent.bw", "chr2", [(0, 200, 2.0)])
    bed = tmp_path / "regions.bed"
    bed.write_text("1\t50\t60\tgene\n")
    out = tmp_path / "matrix.gz"
    computeMatrix2.main(["reference-point", "-R", str(bed), "--signal", f"{absent},{present}",
                         "--missingDataAsZero", "-b", "0", "-a", "10", "-bs", "10", "-p", "1",
                         "-o", str(out)])
    header, names, values = matrix_file(out)
    assert header["group_boundaries"] == [0, 1]
    assert names == ["gene"]
    np.testing.assert_array_equal(values, [[8.0]])


def test_metagene_merges_nested_exons_without_transcript_record(tmp_path):
    signal = bigwig(tmp_path / "signal.bw", "chr1", [
        (10, 20, 2.0), (20, 40, 5.0), (40, 50, 3.0),
    ])
    gtf = tmp_path / "exons.gtf"
    gtf.write_text('chr1\tfixture\texon\t31\t35\t.\t+\t.\ttranscript_id "gene";\n'
                   'chr1\tfixture\texon\t21\t40\t.\t+\t.\ttranscript_id "gene";\n'
                   'chr1\tfixture\texon\t21\t40\t.\t+\t.\ttranscript_id "gene";\n')
    out = tmp_path / "matrix.gz"
    computeMatrix2.main(["scale-regions", "-R", str(gtf), "-S", signal, "--metagene",
                         "-b", "10", "-a", "10", "-m", "20", "-bs", "10", "-p", "1", "-o", str(out)])
    _, names, values = matrix_file(out)
    assert names == ["gene"]
    np.testing.assert_array_equal(values, [[2.0, 5.0, 5.0, 3.0]])


def test_plotters_do_not_reapply_raw_thresholds_to_antisense(tmp_path):
    plus = bigwig(tmp_path / "plus.bw", "chr1", [(0, 200, 2.0)])
    minus = bigwig(tmp_path / "minus.bw", "chr1", [(0, 200, -3.0)])
    bed = tmp_path / "regions.bed"
    bed.write_text("chr1\t40\t60\tgene\t0\t+\n")
    out = tmp_path / "matrix.gz"
    computeMatrix2.main(["reference-point", "-R", str(bed), "--signalPlus", plus, "--signalMinus", minus,
                         "--sense", "--antisense", "--minThreshold", "0", "-b", "0", "-a", "20", "-bs", "10",
                         "-p", "1", "-o", str(out)])
    np.testing.assert_array_equal(matrix_file(out)[2], [[2, 2, -3, -3]])
    from deeptools import plotHeatmap, plotProfile
    for tool in (plotHeatmap, plotProfile):
        image = tmp_path / f"{tool.__name__}.png"
        tool.main(["-m", str(out), "-out", str(image)])
        assert image.stat().st_size > 0


@pytest.mark.parametrize("legacy_labels", [False, True])
def test_same_stem_region_files_round_trip_through_sort(tmp_path, legacy_labels):
    signal = bigwig(tmp_path / "signal.bw", "chr1", [(0, 20, 1.0), (20, 40, 2.0)])
    first = tmp_path / "first" / "regions.bed"
    second = tmp_path / "second" / "regions.bed"
    literal_suffix = tmp_path / "regions_r1.bed"
    first.parent.mkdir()
    second.parent.mkdir()
    first.write_text("chr1\t0\t10\tshared\n")
    second.write_text("chr1\t20\t30\tshared\nchr1\t10\t20\tother\n")
    literal_suffix.write_text("chr1\t30\t40\tliteral\n")
    inputs = [str(first), str(second), str(literal_suffix)]
    matrix = tmp_path / "matrix.gz"
    ordered = tmp_path / "ordered.gz"
    computeMatrix2.main(["reference-point", "-R", *inputs, "-S", signal,
                         "-b", "0", "-a", "10", "-bs", "10", "-p", "1", "-o", str(matrix),
                         "--sortRegions", "ascend"])
    header, names, _ = matrix_file(matrix)
    assert header["group_labels"] == ["regions", "regions", "regions_r1"]
    assert header["group_boundaries"] == [0, 1, 3, 4]
    assert names == ["shared", "other", "shared", "literal"]
    expected_labels = ["regions", "regions_r1", "regions_r1_r1"] if legacy_labels else header["group_labels"]
    if legacy_labels:
        with gzip.open(matrix, "rt") as handle:
            next(handle)
            rows = handle.read()
        with gzip.open(matrix, "wt") as handle:
            header["group_labels"] = expected_labels
            handle.write("@" + json.dumps(header) + "\n" + rows)

    computeMatrixOperations.main(["sort", "-m", str(matrix), "-R", *inputs, "-o", str(ordered)])
    header, names, values = matrix_file(ordered)
    assert header["group_labels"] == expected_labels
    assert header["group_boundaries"] == [0, 1, 3, 4]
    assert names == ["shared", "shared", "other", "literal"]
    np.testing.assert_array_equal(values[:, 0], [1.0, 2.0, 1.0, 2.0])


def test_bpm_counts_bin_overlaps_and_uses_full_input_for_region(tmp_path):
    path = bam_file(tmp_path / "bpm.bam", [(0, 5, "20M"), (1, 0, "10M")])
    common = ["--binSize", "10", "--normalizeUsing", "BPM"]
    whole = bedgraph(bamCoverage2, tmp_path, ["-b", path, *common, "--skipNonCoveredRegions"])
    assert whole == [("chr1", 0, 30, 250000.0), ("chr2", 0, 10, 250000.0)]
    partial = [*common, "--region", "chr1:7:21"]
    expected = [("chr1", 7, 21, 250000.0)]
    assert bedgraph(bamCoverage2, tmp_path, ["-b", path, *partial]) == expected
    assert bedgraph(bamCompare2, tmp_path, ["-b1", path, "-b2", path, "--operation", "first", *partial]) == expected


def test_blacklist_retains_binned_coordinates_as_missing(tmp_path):
    bam = bam_file(tmp_path / "masked.bam", [(0, 0, "5M"), (0, 20, "5M")])
    bed = tmp_path / "blacklist.bed"
    bed.write_text("chr1\t12\t18\n")
    common = ["--binSize", "10", "--region", "chr1:0:30", "--blackListFileName", str(bed)]
    for tool, args in (
        (bamCoverage2, ["-b", bam]),
        (bamCompare2, ["-b1", bam, "-b2", bam, "--operation", "first", "--scaleFactors", "1:1"]),
    ):
        rows = bedgraph(tool, tmp_path, [*args, *common])
        assert [row[:3] for row in rows] == [("chr1", 0, 10), ("chr1", 10, 20), ("chr1", 20, 30)]
        np.testing.assert_array_equal([row[3] for row in rows], [1.0, np.nan, 1.0])
        output = tmp_path / "masked.bw"
        tool.main([*args, *common, "--outFileName", str(output), "-p", "1"])
        with pyBigWig.open(str(output)) as bw:
            np.testing.assert_array_equal(bw.values("chr1", 0, 30)[::10], [1.0, np.nan, 1.0])
    signal = bigwig(tmp_path / "blacklist-input.bw", "chr1", [(0, 200, 1.0)])
    output = tmp_path / "avg.bg"
    bigwigAverage.main(["-b", signal, *common, "-p", "1", "-of", "bedgraph", "-o", str(output)])
    assert output.read_text().splitlines() == ["chr1\t0\t10\t1", "chr1\t10\t20\tnan", "chr1\t20\t30\t1"]
    summary = tmp_path / "summary.npz"
    multiBigwigSummary.main(["bins", "-b", signal, "-bs", "10", "--region", "chr1:0:30",
                             "--blackListFileName", str(bed), "-p", "1", "-o", str(summary)])
    np.testing.assert_array_equal(np.load(summary)["matrix"][:, 0], [1.0, np.nan, 1.0])


def test_compute_matrix_stranded_zscore_and_signed_opt_out(tmp_path, capfd):
    plus = bigwig(tmp_path / "plus.bw", "chr1", [(10, 20, 2.0), (20, 30, 4.0)])
    minus = bigwig(tmp_path / "minus.bw", "chr1", [(10, 20, -13.0), (20, 30, -15.0)])
    bed = tmp_path / "stranded.bed"
    bed.write_text("chr1\t10\t30\tregion\t0\t+\n")
    output = tmp_path / "stranded.gz"
    args = ["reference-point", "-R", str(bed), "--signalPlus", plus, "--signalMinus", minus,
            "--sense", "--antisense", "-b", "0", "-a", "20", "-bs", "10", "-o", str(output)]
    computeMatrix2.main(args)
    np.testing.assert_array_equal(matrix_file(output)[2], [[2, 4, -13, -15]])
    computeMatrix2.main([*args, "--transform", "zscore", "--transform-scope", "local"])
    np.testing.assert_array_equal(matrix_file(output)[2], [[0, 2, 0, -2]])
    computeMatrix2.main([*args, "--transform", "zscore", "--transform-scope", "local", "--no-negation"])
    np.testing.assert_array_equal(matrix_file(output)[2], [[-1, 1, -1, 1]])
    computeMatrix2.main([*args, "--transform", "zscore", "--transform-scope", "global", "--no-negation"])
    np.testing.assert_allclose(matrix_file(output)[2],
                               (np.array([[2, 4, 13, 15]]) - 8.5) / np.std([2, 4, 13, 15]), rtol=1e-5)
    computeMatrix2.main([*args, "--transform", "minmax", "--transform-scope", "global", "--absolutely-not", "--no-negation"])
    assert "negative values with --absolutely-not" in capfd.readouterr().err
    np.testing.assert_allclose(matrix_file(output)[2], 100 * (np.array([[2, 4, -13, -15]]) + 15) / 19, rtol=1e-5)


def test_legacy_pca_exports_sample_loadings(tmp_path):
    matrix = np.array([[3., 1., 3.], [1., 4., 6.], [2., 6., 2.], [6., 3., 9.]])
    data = tmp_path / "legacy.npz"
    table = tmp_path / "loadings.tsv"
    np.savez(data, matrix=matrix, labels=["A", "B", "C"])
    plotPCA.main(["-in", str(data), "--outFileNameData", str(table), "--legacy-loadings"])
    actual = np.loadtxt(table, skiprows=1)
    _, singular_values, expected = np.linalg.svd((matrix - matrix.mean(0)) / matrix.std(0, ddof=1),
                                                  full_matrices=False)
    np.testing.assert_allclose(actual[:, -1], singular_values ** 2)
    np.testing.assert_allclose(np.abs(actual[:, 1:-1]), np.abs(expected))

def test_compute_matrix_takes_magnitudes_before_binning(tmp_path, capfd):
    signal = bigwig(tmp_path / "mixed.bw", "chr1", [(10, 15, -2.0), (15, 20, 2.0), (20, 30, 4.0)])
    bed = tmp_path / "mixed.bed"
    bed.write_text("chr1\t10\t30\tregion\t0\t+\n")
    output = tmp_path / "mixed.gz"
    args = ["reference-point", "-R", str(bed), "-S", signal, "-b", "0", "-a", "20", "-bs", "10",
            "--transform", "max", "-o", str(output)]
    computeMatrix2.main(args)
    np.testing.assert_array_equal(matrix_file(output)[2], [[50, 100]])
    assert "both positive and negative" in capfd.readouterr().err
    computeMatrix2.main([*args, "--absolutely-not"])
    np.testing.assert_array_equal(matrix_file(output)[2], [[0, 100]])


def test_compute_matrix_min_and_default_strand_sum(tmp_path):
    plus = bigwig(tmp_path / "plus.bw", "chr1", [(10, 20, 97.0), (20, 30, 105.0), (30, 40, 112.0)])
    minus = bigwig(tmp_path / "minus.bw", "chr1", [(10, 20, -97.0), (20, 30, -105.0), (30, 40, -112.0)])
    bed = tmp_path / "combined.bed"
    bed.write_text("chr1\t10\t40\tgene\t0\t+\n")
    output = tmp_path / "combined.gz"
    args = ["reference-point", "-R", str(bed), "--signalPlus", plus, "--signalMinus", minus,
            "-b", "0", "-a", "30", "-bs", "10", "-o", str(output)]
    computeMatrix2.main(args)
    np.testing.assert_array_equal(matrix_file(output)[2], [[194.0, 210.0, 224.0]])
    plus_rep = bigwig(tmp_path / "plus_rep.bw", "chr1", [(10, 20, 103.0), (20, 30, 105.0), (30, 40, 108.0)])
    unequal_replicates = [f"{plus},{plus_rep}" if arg == plus else arg for arg in args]
    computeMatrix2.main(unequal_replicates)
    np.testing.assert_array_equal(matrix_file(output)[2], [[197.0, 210.0, 222.0]])
    computeMatrix2.main([*args, "--transform", "min"])
    np.testing.assert_allclose(matrix_file(output)[2], [[0, 800 / 97, 1500 / 97]], rtol=1e-6)
    variation = tmp_path / "variation.gz"
    computeMatrix2.main([*unequal_replicates, "--transform", "log2", "--transform-pseudocount", "none",
                         "--replicate-variation", "sd", "--outFileNameVariation", str(variation)])
    np.testing.assert_allclose(matrix_file(output)[2], np.log2([[197.0, 210.0, 222.0]]), rtol=1e-6)
    header, _, values = matrix_file(variation)
    assert header["transform"] == "none"
    np.testing.assert_allclose(values[0], np.std([[97, 105, 112], [103, 105, 108], [97, 105, 112]],
                                                 axis=0, ddof=1), rtol=1e-6)
    computeMatrix2.main([*args, "--transform", "min", "--strand-summary", "mean"])
    np.testing.assert_allclose(matrix_file(output)[2], [[0, 800 / 97, 1500 / 97]], rtol=1e-6)


def test_rust_min_warns_for_zero_reference(tmp_path, capfd):
    bam = bam_file(tmp_path / "zero.bam", [(0, 10, "10M")])
    bedgraph(bamCoverage2, tmp_path, ["-b", bam, "--binSize", "10", "--transform", "min"])
    assert "observed a zero minimum for output track" in capfd.readouterr().err

    signal = bigwig(tmp_path / "zero.bw", "chr1", [(10, 20, 0.0), (20, 30, 2.0)])
    regions = tmp_path / "zero.bed"
    regions.write_text("chr1\t10\t30\tregion\n")
    output = tmp_path / "zero.gz"
    computeMatrix2.main(["reference-point", "-R", str(regions), "-S", signal, signal,
                         "-b", "0", "-a", "20", "-bs", "10", "-o", str(output),
                         "--transform", "min", "--transform-scope", "global"])
    assert capfd.readouterr().err.count("observed a zero minimum for global scope") == 1

def test_compute_matrix_min_ignores_missing_bins(tmp_path, capfd):
    signal = bigwig(tmp_path / "missing.bw", "chr1", [(0, 10, 2.0), (20, 30, 4.0)])
    bed = tmp_path / "missing.bed"
    bed.write_text("chr1\t0\t30\tgene\n")
    output = tmp_path / "missing.gz"
    computeMatrix2.main(["reference-point", "-R", str(bed), "-S", signal, "-b", "0", "-a", "30",
                         "-bs", "10", "-o", str(output), "--transform", "min"])
    np.testing.assert_array_equal(matrix_file(output)[2], [[0.0, np.nan, 100.0]])
    assert "observed a zero minimum" not in capfd.readouterr().err

def test_automatic_transform_scope_in_matrix_and_plot(tmp_path):
    signals = [
        bigwig(tmp_path / f"sample{index}.bw", "chr1", [(0, 10, 0.0), (10, 20, value)])
        for index, value in enumerate((2.0, 8.0, 16.0))
    ]
    bed = tmp_path / "scope.bed"
    bed.write_text("chr1\t0\t20\tgene\n")
    matrix = tmp_path / "scope.gz"
    args = ["reference-point", "-R", str(bed), "-S", *signals, "-b", "0", "-a", "20",
            "-bs", "10", "-p", "1", "-o", str(matrix)]
    transform = ["--transform", "log2"]
    groups = ["--scaleGroups", "a", "a", "b"]
    for options, scope, expected in [
        ([], "global", [0, 0, 0]),
        (groups, "scaleGroups", [0, 0, 3]),
        ([*groups, "--transform-scope", "local"], "local", [0, 2, 3]),
        ([*groups, "--transform-scope", "global"], "global", [0, 0, 0]),
    ]:
        computeMatrix2.main([*args, *transform, *options])
        header, _, values = matrix_file(matrix)
        assert header["transform_scope"] == scope
        np.testing.assert_array_equal(values[0, ::2], expected)

    from deeptools import plotHeatmap

    computeMatrix2.main(args)
    plotted = tmp_path / "plotted.gz"
    for options, expected in [([], [0, 0, 0]), (groups, [0, 0, 3])]:
        plotHeatmap.main(["-m", str(matrix), "-out", str(tmp_path / "scope.png"),
                          "--outFileNameMatrix", str(plotted), *transform, *options])
        np.testing.assert_array_equal(matrix_file(plotted)[2][0, ::2], expected)
