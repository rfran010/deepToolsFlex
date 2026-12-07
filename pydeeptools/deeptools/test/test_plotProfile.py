import os
from tempfile import NamedTemporaryFile

import matplotlib
import numpy as np
import pytest
from matplotlib.testing.compare import compare_images

import deeptools.plotProfile
from deeptools import heatmapper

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
        "--truncate-labels never"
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
        "--ggplot --truncate-labels never"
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
