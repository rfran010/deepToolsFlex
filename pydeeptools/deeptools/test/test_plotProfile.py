import os
from tempfile import NamedTemporaryFile

import matplotlib
import numpy as np
import pytest
from matplotlib.testing.compare import compare_images

import deeptools.plotProfile
from deeptools import heatmapper
from deeptools.range_scaling import RangeScalingError

TEST_DATA = os.path.dirname(os.path.abspath(__file__)) + "/test_data/"
ROOT = os.path.dirname(os.path.abspath(__file__)) + "/test_plotProfile/"

# Headroom for anti-aliasing/text-hinting drift between matplotlib patch
# versions (e.g. 3.10.x vs 3.11.x render identical plots with slightly
# different sub-pixel edges); see matplotlib_defaults.py.
tolerance = 40


def run_plotProfile(args):
    """Run plotProfile and return generated plot file."""

    with NamedTemporaryFile(
        suffix='.png',
        prefix='deeptools_testfile_',
        delete=False
    ) as plotfile:
        args += [
            "--outFileName",
            plotfile.name,
            "--plotFileFormat",
            "png"
        ]

        deeptools.plotProfile.main(args)

        return plotfile.name


def cleanup(plotfile):
    if os.path.exists(plotfile):
        os.remove(plotfile)


def test_plotProfile_default():
    """Image comparison test for default plotProfile output."""

    args = (
        f"--matrixFile {TEST_DATA}computeMatrix_result1.gz "
        "--truncate-labels never --plotWidth 11"
    ).split()

    plotfile = run_plotProfile(args)

    try:
        res = compare_images(
            ROOT + "plotProfile_default.png",
            plotfile,
            tolerance
        )

        assert res is None, res

    finally:
        print(plotfile)


def test_plotProfile_ggplot():
    """Image comparison test for --ggplot output."""

    args = (
        f"--matrixFile {TEST_DATA}computeMatrix_result1.gz "
        "--ggplot --truncate-labels never --plotWidth 11"
    ).split()

    plotfile = run_plotProfile(args)

    try:
        res = compare_images(
            ROOT + "plotProfile_ggplot.png",
            plotfile,
            tolerance
        )

        assert res is None, res

    finally:
        print(plotfile)


def test_plotProfile_local_ranges_and_zero_bound():
    args = [
        "--matrixFile", f"{TEST_DATA}computeMatrix_result1.gz",
        "--scale-groups", "local", "--scale-min", "0",
        "--yMax", "auto",
    ]
    plotfile = run_plotProfile(args)
    try:
        assert os.path.getsize(plotfile) > 0
    finally:
        cleanup(plotfile)


def test_plotProfile_camel_case_rendering_aliases():
    plotfile = run_plotProfile([
        "--matrixFile", f"{TEST_DATA}computeMatrix_result1.gz",
        "--classicView", "--truncateLabels", "never",
    ])
    try:
        assert os.path.getsize(plotfile) > 0
    finally:
        cleanup(plotfile)


def test_per_group_heatmap_uses_each_group_range(tmp_path, monkeypatch):
    matrix = heatmapper._matrix(
        regions=[
            ["chr1", [(0, 2)], "g1", 1, "+", 0],
            ["chr1", [(2, 4)], "g2", 2, "+", 0],
        ],
        matrix=np.ma.asarray([
            [0, 1, 10, 11, 20, 21],
            [100, 101, 110, 111, 120, 121],
        ]),
        group_boundaries=[0, 1, 2], sample_boundaries=[0, 2, 4, 6],
        group_labels=["group1", "group2"],
        sample_labels=["sample1", "sample2", "sample3"])
    hm = type("HM", (), {})()
    hm.matrix = matrix
    hm.parameters = {
        "ref point": ["TSS"] * 3, "sample_kinds": ["unstranded"] * 3,
        "upstream": [1] * 3, "downstream": [1] * 3, "body": [0] * 3,
        "bin size": [1] * 3, "unscaled 5 prime": [0] * 3,
        "unscaled 3 prime": [0] * 3,
    }

    limits = []
    original = matplotlib.axes.Axes.imshow

    def capture_imshow(self, *args, **kwargs):
        limits.append((kwargs.get("vmin"), kwargs.get("vmax")))
        return original(self, *args, **kwargs)

    monkeypatch.setattr(matplotlib.axes.Axes, "imshow", capture_imshow)
    profile = deeptools.plotProfile.Profile(
        hm, str(tmp_path / "profile.png"), per_group=True,
        plot_type="heatmap", y_min=[None], y_max=[None],
        scale_groups=["local"])
    profile.plot_heatmap()

    assert len(limits) == 2
    assert limits[0][1] < limits[1][0]


@pytest.mark.parametrize("plot_type", ["lines", "heatmap", "overlapped_lines"])
def test_plotProfile_classic_view_render_modes(plot_type):
    args = [
        "--matrixFile", f"{TEST_DATA}computeMatrix_result1.gz",
        "--classic-view", "--truncate-labels", "always",
        "--plotType", plot_type,
    ]
    plotfile = run_plotProfile(args)
    try:
        assert os.path.getsize(plotfile) > 0
    finally:
        cleanup(plotfile)


def test_plotProfile_classic_preserves_zero_rotation():
    classic = deeptools.plotProfile.process_args([
        "--matrixFile", f"{TEST_DATA}computeMatrix_result1.gz",
        "--outFileName", "unused.png", "--classic-view",
    ])
    modern = deeptools.plotProfile.process_args([
        "--matrixFile", f"{TEST_DATA}computeMatrix_result1.gz",
        "--outFileName", "unused.png",
    ])
    assert classic.label_rotation == 0
    assert modern.label_rotation == 45
    assert modern.plotWidth == modern.plotHeight == 7


@pytest.fixture
def strand_matrix():
    hm = heatmapper.heatmapper()
    hm.matrix = heatmapper._matrix(
        regions=[
            ["chr1", [(0, 2)], "g1", 1, "+", 0],
            ["chr1", [(2, 4)], "g2", 2, "+", 0],
        ],
        matrix=np.ma.asarray([
            [3, -9, 1, 2, 6, 7, 4, 5],
            [4, -8, 2, 3, 7, 8, 5, 6],
        ]),
        group_boundaries=[0, 1, 2], sample_boundaries=[0, 2, 4, 6, 8],
        group_labels=["g1", "g2"],
        sample_labels=["sampleA_antisense", "sampleB_sense", "sampleA_sense", "other"])
    hm.parameters = {
        "sample_parent_indices": [8, 3, 8, 0],
        "sample_kinds": ["antisense", "sense", "sense", "unstranded"],
        "upstream": [1] * 4, "downstream": [1] * 4, "body": [0] * 4,
        "bin size": [1] * 4, "ref point": ["TSS"] * 4,
        "min threshold": None, "max threshold": None, "antisense_negated": False,
    }
    return hm


@pytest.mark.parametrize("per_group", [False, True])
@pytest.mark.parametrize("classic_view, linewidth", [(False, 0.8), (True, 1.5)])
def test_strand_overlay_renders_paired_and_unpaired_curves(tmp_path, strand_matrix, per_group, classic_view, linewidth):
    profile = deeptools.plotProfile.Profile(
        strand_matrix, str(tmp_path / "profile.png"), per_group=per_group,
        overlay_strands=True, plot_type="se", scale_local="plot", truncate_labels="never",
        color_list=["red", "blue", "green"], y_min=[-10], y_max=[10], classic_view=classic_view,
    )
    profile.plot_profile()

    assert len(profile.fig.axes) == (2 if per_group else 3)
    assert profile.sample_columns == [[0, 2], [1], [3]]
    assert profile.display_sample_labels == ["sampleA", "sampleB", "other"]
    axis = profile.fig.axes[0]
    anti, sense = axis.lines[:2]
    assert anti.get_linestyle() == "--"
    assert sense.get_linestyle() == "-"
    assert anti.get_color() == sense.get_color() == "red"
    assert anti.get_linewidth() == sense.get_linewidth() == linewidth
    np.testing.assert_array_equal(anti.get_ydata(), [3, -9])
    np.testing.assert_array_equal(sense.get_ydata(), [6, 7])
    assert axis.get_ylim() == (-10, 10)
    assert len(axis.collections) == 8
    handles = profile.fig.axes[-1].get_legend().get_texts()
    assert [text.get_text() for text in handles][-2:] == ["Sense", "Antisense"]


def test_strand_overlay_rejects_incompatible_coordinates(tmp_path, strand_matrix):
    strand_matrix.parameters["ref point"][2] = "TES"
    with pytest.raises(RangeScalingError, match="different coordinates"):
        deeptools.plotProfile.Profile(strand_matrix, str(tmp_path / "profile.png"), overlay_strands=True)


@pytest.mark.parametrize(("options", "message"), [
    ({"plot_type": "heatmap"}, "supports --plotType"),
    ({"scale_min_sense": [0]}, "shared y-axis"),
])
def test_strand_overlay_rejects_incompatible_options(tmp_path, strand_matrix, options, message):
    with pytest.raises(RangeScalingError, match=message):
        deeptools.plotProfile.Profile(
            strand_matrix, str(tmp_path / "profile.png"), overlay_strands=True, **options)


def test_strand_overlay_rejects_ambiguous_and_missing_pairs(strand_matrix):
    parameters = strand_matrix.parameters
    parameters["sample_kinds"][0] = "sense"
    with pytest.raises(RangeScalingError, match="multiple sense columns"):
        deeptools.plotProfile.strand_overlay_samples(strand_matrix.matrix, parameters)
    parameters["sample_kinds"][0] = "unstranded"
    with pytest.raises(RangeScalingError, match="no complete"):
        deeptools.plotProfile.strand_overlay_samples(strand_matrix.matrix, parameters)


def test_strand_overlay_cli_with_scale_groups(tmp_path, monkeypatch, strand_matrix):
    def read_matrix(hm, *args, **kwargs):
        hm.matrix = strand_matrix.matrix
        hm.parameters = strand_matrix.parameters

    monkeypatch.setattr(heatmapper.heatmapper, "read_matrix_file", read_matrix)
    output = tmp_path / "profile.png"
    manifest = tmp_path / "regions.tsv"
    manifest.write_text("regionsLabel\nPS_DownGenes\nPS_UpGenes\n")
    legends = []
    original_legend = matplotlib.axes.Axes.legend

    def record_legend(axis, *args, **kwargs):
        legend = original_legend(axis, *args, **kwargs)
        legends.append([text.get_text() for text in legend.get_texts()])
        return legend

    monkeypatch.setattr(matplotlib.axes.Axes, "legend", record_legend)
    with pytest.warns(UserWarning, match="ignored with --overlayStrands"):
        deeptools.plotProfile.main([
            "-m", f"{TEST_DATA}computeMatrix_result1.gz", "-out", str(output),
            "--overlay-strands", "--scaleGroups", "A", "B", "A", "other",
            "--scaleStrands", "separate",
            "--fileParameters", str(manifest),
        ])
    assert output.stat().st_size > 0
    assert legends == [["PS_DownGenes", "PS_UpGenes", "Sense", "Antisense"]]
