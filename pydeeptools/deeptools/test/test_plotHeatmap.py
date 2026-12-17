import os
import tempfile
from itertools import pairwise

import matplotlib
import matplotlib.pyplot as plt
import numpy as np
import pytest
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.testing.compare import compare_images

import deeptools.plotHeatmap
import deeptools.plotProfile
from deeptools import heatmapper
from deeptools.heatmapper_utilities import justify_text
from deeptools.label_utils import truncate_label as truncate_profile_label
from deeptools.plotHeatmap import LabelTruncator, smart_labels, truncate_label

TEST_DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "test_data")
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "test_plotHeatmap")

# Headroom for anti-aliasing/text-hinting drift between matplotlib patch
# versions (e.g. 3.10.x vs 3.11.x render identical plots with slightly
# different sub-pixel edges); see matplotlib_defaults.py.
tolerance = 25


@pytest.mark.parametrize("plot", [deeptools.plotHeatmap, deeptools.plotProfile])
@pytest.mark.parametrize("from_cut", [False, True])
def test_regions_label_from_manifest_and_legacy_cut(plot, from_cut, tmp_path, monkeypatch, capsys):
    manifest = tmp_path / "regions.tsv"
    manifest.write_text("regionsFileName\tregionsLabel\nunused.bed\tSelected Genes\n")
    labels_seen = []
    original_setter = heatmapper._matrix.set_group_labels

    def record_labels(matrix, labels):
        original_setter(matrix, labels)
        labels_seen.extend(labels)

    monkeypatch.setattr(heatmapper._matrix, "set_group_labels", record_labels)
    args = [
        "-m", os.path.join(TEST_DATA, "computeMatrix_result1.gz"),
        "-out", str(tmp_path / "plot.png"),
        "--fileParameters", str(manifest),
    ]
    if from_cut:
        args.extend(["--regionsLabel", "regionsLabel", "SelectedGenes"])

    plot.main(args)
    assert labels_seen == (["SelectedGenes"] if from_cut else ["Selected Genes"])
    assert ("Skipping the leading regionsLabel table header" in capsys.readouterr().err) == from_cut


def test_invalid_region_label_count_reports_expected_groups(tmp_path):
    with pytest.raises(SystemExit, match=r"--regionsLabel received 2 labels for 1 region groups"):
        deeptools.plotHeatmap.main([
            "-m", os.path.join(TEST_DATA, "computeMatrix_result1.gz"),
            "-out", str(tmp_path / "plot.png"),
            "--regionsLabel", "one", "two",
        ])


@pytest.mark.parametrize(("mode", "expected"), [
    ("always", "SelectedGenes.lo..."),
    ("never", justify_text("SelectedGenes.long_annotation.bw", 15)),
])
def test_profile_legends_format_manifest_labels_consistently(tmp_path, monkeypatch, mode, expected):
    manifest = tmp_path / "regions.tsv"
    manifest.write_text("regionsLabel\nSelectedGenes.long_annotation.bw.bed\n")
    labels = []

    def record_legend(original):
        def capture(parent, *args, **kwargs):
            legend = original(parent, *args, **kwargs)
            labels.extend(text.get_text() for text in legend.get_texts())
            return legend
        return capture

    for owner in (matplotlib.figure.Figure, matplotlib.axes.Axes):
        monkeypatch.setattr(owner, "legend", record_legend(owner.legend))
    for plotter, width in [(deeptools.plotHeatmap, "--heatmapWidth"),
                           (deeptools.plotProfile, "--plotWidth")]:
        plotter.main([
            "-m", os.path.join(TEST_DATA, "computeMatrix_result1.gz"),
            "-out", str(tmp_path / f"{plotter.__name__}.png"),
            "--fileParameters", str(manifest), "--truncateLabels", mode, width, "4",
        ])
    assert labels == [expected, expected]


def run_plotHeatmap(args):
    """Run plotHeatmap and return generated output file."""

    _fd, plotfile = tempfile.mkstemp(suffix=".png")
    # os.close(fd)

    args = args + [
        "--outFileName",
        plotfile
    ]

    plt.ioff()
    deeptools.plotHeatmap.main(args)

    return plotfile


# def run_plotHeatmap(args, Typ):

#     plotfile = os.path.join(
#         ROOT,
#         "debug"+ Typ + ".png"
#     )

#     if os.path.exists(plotfile):
#         os.remove(plotfile)

#     args = args + [
#         "--outFileName",
#         plotfile
#     ]

#     plt.ioff()
#     deeptools.plotHeatmap.main(args)

#     print("Generated:", plotfile)

#     return plotfile


def cleanup(plotfile):
    plt.close("all")
    if os.path.exists(plotfile):
        os.remove(plotfile)


def test_plotHeatmap_untruncated_rendering_regression():
    """Image comparison for the pre-truncation rendering."""

    args = (
        f"--matrixFile {TEST_DATA}/computeMatrix_result1.gz "
        "--truncate-labels never"
    ).split()

    plotfile = run_plotHeatmap(args)

    try:
        res = compare_images(
            os.path.join(ROOT, "plotHeatmap_default.png"),
            plotfile,
            tolerance
        )

        assert res is None, (
            f"{plotfile} doesn't match "
            f"{ROOT}/plotHeatmap_default.png"
        )

    finally:
        cleanup(plotfile)


def test_plotHeatmap_enables_image_resampling():
    """plotHeatmap enables Matplotlib resampling without external setup."""
    previous = matplotlib.rcParams["image.resample"]
    matplotlib.rcParams["image.resample"] = False

    args = (
        f"--matrixFile {TEST_DATA}/computeMatrix_result1.gz"
    ).split()

    plotfile = None
    try:
        plotfile = run_plotHeatmap(args)
        assert matplotlib.rcParams["image.resample"] is True
    finally:
        matplotlib.rcParams["image.resample"] = previous
        if plotfile is not None:
            cleanup(plotfile)


def test_plotHeatmap_grouped_ranges_and_zero_bounds():
    args = [
        "--matrixFile", f"{TEST_DATA}/computeMatrix_result1.gz",
        "--scaleGroups", "local", "--scaleLocal", "plot",
        "--scaleMin", "0", "--zMax", "auto",
    ]
    plotfile = run_plotHeatmap(args)
    try:
        assert os.path.getsize(plotfile) > 0
    finally:
        cleanup(plotfile)


def test_plotHeatmap_camel_case_rendering_aliases():
    plotfile = run_plotHeatmap([
        "--matrixFile", f"{TEST_DATA}/computeMatrix_result1.gz",
        "--classicView", "--truncateLabels", "never",
    ])
    try:
        assert os.path.getsize(plotfile) > 0
    finally:
        cleanup(plotfile)


def test_global_multisample_scale_uses_one_side_colorbar(monkeypatch):
    calls = []
    original = matplotlib.figure.Figure.colorbar

    def capture_colorbar(self, *args, **kwargs):
        calls.append(kwargs.get("orientation", "vertical"))
        return original(self, *args, **kwargs)

    monkeypatch.setattr(matplotlib.figure.Figure, "colorbar", capture_colorbar)
    plotfile = run_plotHeatmap([
        "--matrixFile", f"{TEST_DATA}/computeMatrixOperations.mat.gz",
        "--whatToShow", "heatmap and colorbar",
    ])
    try:
        assert calls == ["vertical"]
    finally:
        cleanup(plotfile)


def test_classic_horizontal_colorbars_leave_room_for_axis_labels(monkeypatch):
    pairs = []
    original = matplotlib.figure.Figure.colorbar

    def capture_colorbar(fig, mappable, **kwargs):
        colorbar = original(fig, mappable, **kwargs)
        pairs.append((mappable.axes, colorbar))
        return colorbar

    monkeypatch.setattr(matplotlib.figure.Figure, "colorbar", capture_colorbar)
    plotfile = run_plotHeatmap([
        "--matrixFile", f"{TEST_DATA}/computeMatrixOperations.mat.gz",
        "--classicView", "--colorMap", "viridis", "plasma",
    ])
    try:
        assert len(pairs) > 1
        fig = pairs[0][0].figure
        canvas = FigureCanvasAgg(fig)
        canvas.draw()
        renderer = canvas.get_renderer()
        axes_by_cell = {
            (ax.get_subplotspec().rowspan.start, ax.get_subplotspec().colspan.start): ax
            for ax in fig.axes
        }
        for heatmap, colorbar in pairs:
            assert colorbar.orientation == "horizontal"
            column = heatmap.get_subplotspec().colspan.start
            profile = axes_by_cell[0, column]
            top_heatmap = axes_by_cell[2, column]
            profile_gap = profile.xaxis.get_tightbbox(renderer).y0 - top_heatmap.bbox.y1
            colorbar_gap = heatmap.xaxis.get_tightbbox(renderer).y0 - colorbar.ax.bbox.y1
            assert colorbar_gap > 0
            assert colorbar_gap == pytest.approx(profile_gap, abs=1)
    finally:
        cleanup(plotfile)


def test_plotHeatmap_ggplot():
    """Check that --ggplot produces an output image."""

    args = (
        f"--matrixFile {TEST_DATA}/computeMatrix_result1.gz "
        "--ggplot"
    ).split()

    plotfile = run_plotHeatmap(args)

    try:
        res = compare_images(
            os.path.join(ROOT, "plotHeatmap_ggplot.png"),
            plotfile,
            tolerance
        )

        assert res is None, (
            f"{plotfile} doesn't match "
            f"{ROOT}/plotHeatmap_ggplot.png"
        )


    finally:
        cleanup(plotfile)

def _run_silhouette(method):
    """Run plotHeatmap with clustering + --silhouette and return the sorted-regions BED header."""
    _fd, bedfile = tempfile.mkstemp(suffix=".bed")
    args = (
        f"--matrixFile {TEST_DATA}/computeMatrix_result1.gz "
        f"{method} 2 --silhouette --outFileSortedRegions {bedfile}"
    ).split()

    plotfile = run_plotHeatmap(args)
    try:
        with open(bedfile) as fh:
            return fh.readline().rstrip("\n").split("\t")
    finally:
        cleanup(plotfile)
        os.remove(bedfile)


def test_plotHeatmap_silhouette_kmeans():
    assert _run_silhouette("--kmeans")[-1] == "silhouette"


def test_plotHeatmap_silhouette_hclust():
    assert _run_silhouette("--hclust")[-1] == "silhouette"


def test_plotHeatmap_colors():
    """--colors sets the profile line colors (recycled) and produces a plot."""
    args = (
        f"--matrixFile {TEST_DATA}/computeMatrix_result1.gz "
        "--colors red #00ff00"
    ).split()
    plotfile = run_plotHeatmap(args)
    try:
        assert os.path.getsize(plotfile) > 0
    finally:
        cleanup(plotfile)


def test_plotHeatmap_colors_invalid():
    """An invalid --colors value is rejected by argparse."""
    _fd, plotfile = tempfile.mkstemp(suffix=".png")
    os.close(_fd)
    args = (
        f"--matrixFile {TEST_DATA}/computeMatrix_result1.gz "
        f"--colors notacolor --outFileName {plotfile}"
    ).split()
    try:
        with pytest.raises(SystemExit):
            deeptools.plotHeatmap.main(args)
    finally:
        cleanup(plotfile)


def test_classic_heatmap_compacts_panels_and_leaves_room_for_scale_groups(tmp_path, monkeypatch):
    layouts = []

    def capture_layout(*args, **kwargs):
        figure = plt.gcf()
        canvas = FigureCanvasAgg(figure)
        canvas.draw()
        profiles = [ax for ax in figure.axes if ax.lines]
        gutters = [right.bbox.x0 - left.bbox.x1 for left, right in pairwise(profiles)]
        first_heatmap = next(ax for ax in figure.axes if ax.images)
        renderer = canvas.get_renderer()
        profile_gap = profiles[0].xaxis.get_tightbbox(renderer).y0 - first_heatmap.bbox.y1
        layouts.append((profiles, gutters, profile_gap, renderer, kwargs))

    monkeypatch.setattr(plt, "savefig", capture_layout)
    args = [
        "--matrixFile", f"{TEST_DATA}/computeMatrixOperations.mat.gz",
        "--outFileName", str(tmp_path / "heatmap.png"), "--whatToShow", "plot and heatmap",
        "--scaleGroups", "A", "A", "A", "A", "B", "B", "B", "B", "--labelRotation", "1",
    ]
    deeptools.plotHeatmap.main(args)
    deeptools.plotHeatmap.main([*args, "--classic-view"])
    modern, modern_gutters, modern_profile_gap, _, _ = layouts[0]
    classic, classic_gutters, classic_profile_gap, renderer, save_options = layouts[1]

    assert classic[0].lines[0].get_linewidth() == 1.5
    assert modern[0].lines[0].get_linewidth() == 0.8
    assert save_options["bbox_inches"] == "tight"
    assert 0 < classic_profile_gap < modern_profile_gap
    assert classic_gutters[0] < modern_gutters[0]
    assert classic_gutters[3] > max(classic_gutters[0], classic_gutters[4])
    assert [bool(axis.get_yticklabels()) for axis in classic] == [True, False, False, False] * 2
    assert classic[4].yaxis.get_tightbbox(renderer).x0 > classic[3].bbox.x1
    assert [axis.get_ylim() for axis in classic] == [axis.get_ylim() for axis in modern]


def test_truncate_label_appends_ellipsis_after_limit():
    assert truncate_label("abcdefghijklmnopqrst", 16) == "abcdefghijklmnop..."
    assert truncate_profile_label("abcdefghijklmnopqrst", 16) == "abcdefghijklmnop..."
    assert truncate_label("abcdefghijklmnop", 16) == "abcdefghijklmnop"
    assert truncate_label("short", 16) == "short"


def test_label_truncator_scales_roles_and_dimensions():
    class Matrix:
        group_boundaries = (0, 1, 3)
        sample_labels = ("sample one", "sample two")
        group_labels = ("group one", "group two")

        @staticmethod
        def get_num_samples():
            return 2

        @staticmethod
        def get_num_groups():
            return 2

    policy = LabelTruncator(Matrix(), "always", 4, 8, False)
    assert policy.column("abcdefghijklmnopqrst", "sample") == "abcdefghijklmnop..."
    assert policy.column("abcdefghijklmnopqrst", "region") == "abcdefghijklmnop..."
    # The two region rows receive 1/3 and 2/3 of the available height.
    assert policy.row("abcdefghijkl", "region", 0) == "abcdefghijk..."
    assert policy.row("abcdefghijkl", "region", 1) == "abcdefghijkl"


def test_label_truncator_auto_leaves_uncrowded_default_panel_alone():
    class Matrix:
        group_boundaries = (0, 1)
        sample_labels = ("sample",)
        group_labels = ("group",)

        @staticmethod
        def get_num_samples():
            return 1

        @staticmethod
        def get_num_groups():
            return 1

    policy = LabelTruncator(Matrix(), "auto", 4, 4, False)
    assert policy.column("a very long sample label", "sample") == "a very long sample label"


def test_smart_labels_extract_shared_file_structure():
    labels = [
        "RNA_NT_0H_RepT1.uniqMappers.minus.CPM.bw",
        "RNA_NT_0H_RepT3.uniqMappers.minus.CPM.bw",
        "RNA_NT_0H_RepT1.uniqMappers.plus.CPM.bw",
        "RNA_NT_0H_RepT3.uniqMappers.plus.CPM.bw",
        "RNA_DOX_48H_RepT1.uniqMappers.minus.CPM.bw",
        "RNA_DOX_48H_RepT3.uniqMappers.minus.CPM.bw",
        "RNA_DOX_48H_RepT1.uniqMappers.plus.CPM.bw",
        "RNA_DOX_48H_RepT3.uniqMappers.plus.CPM.bw",
    ]
    representative, unique = smart_labels(labels)
    assert representative == "RNA,uniqMappers,CPM.bw"
    assert unique == [
        "NT_0H_T1_minus",
        "NT_0H_T3_minus",
        "NT_0H_T1_plus",
        "NT_0H_T3_plus",
        "DOX_48H_T1_minus",
        "DOX_48H_T3_minus",
        "DOX_48H_T1_plus",
        "DOX_48H_T3_plus",
    ]


def test_smart_label_policy_attaches_representative_to_first_label():
    class Matrix:
        group_boundaries = (0, 1)
        sample_labels = (
            "RNA_NT_RepT1.uniqMappers.minus.CPM.bw",
            "RNA_DOX_RepT2.uniqMappers.plus.CPM.bw",
        )
        group_labels = ("genes",)

        @staticmethod
        def get_num_samples():
            return 2

        @staticmethod
        def get_num_groups():
            return 1

    policy = LabelTruncator(Matrix(), "smart", 4, 4, False)
    assert policy.column(Matrix.sample_labels[0], "sample", 0) == (
        "RNA,uniqMappers,CPM.bw\nNT_T1_minus"
    )
    assert policy.column(Matrix.sample_labels[1], "sample", 1) == "DOX_T2_plus"


def test_smart_region_legend_hides_shared_filename_scaffolding():
    matrix = heatmapper._matrix(
        [], np.zeros((2, 1)), [0, 1, 2], [0, 1],
        ["DEGs_PROseq_Down_padjOnlyAndLog2FC.txt.subsetGenes.bed",
         "DEGs_PROseq_Up_padjOnlyAndLog2FC.txt.subsetGenes.bed"],
        ["sample"],
    )
    policy = LabelTruncator(matrix, "smart", 4, 4, False)
    labels = [policy.profile_line(label, index, classic_view=True)
              for index, label in enumerate(matrix.group_labels)]
    assert labels == ["Down", "Up"]


@pytest.mark.parametrize(
    "values, labels, expected",
    [
        ([1, 2, 10], [0, 0, 1], [8 / 9, 7 / 8, 0]),
        ([10, 1, 2], [0, 1, 1], [0, 8 / 9, 7 / 8]),
    ],
)
def test_silhouette_two_row_cluster_and_singleton(values, labels, expected):
    values = np.asarray(values, dtype=float)
    distances = np.abs(values[:, None] - values)
    np.fill_diagonal(distances, np.nan)
    scores = [heatmapper.computeSilhouetteScore(distances, index, np.asarray(labels)) for index in range(3)]
    assert scores == pytest.approx(expected)


def test_hierarchical_clustering_preserves_missing_matrix_data():
    original = np.ma.masked_invalid([[1.0, np.nan], [2.0, 1.0], [10.0, 10.0]])
    matrix = heatmapper._matrix(list(range(3)), original, [0, 3], [0, 2], ["regions"], ["sample"])
    matrix.hmcluster(2, method="hierarchical")
    for index, region in enumerate(matrix.regions):
        np.testing.assert_array_equal(matrix.matrix[index].filled(np.nan), original[region].filled(np.nan))
