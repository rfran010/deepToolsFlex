import argparse

import numpy as np
import pytest

from deeptools import range_scaling


class Matrix:
    def __init__(self, samples=4, groups=2):
        self.samples = samples
        self.groups = groups

    def get_num_samples(self):
        return self.samples

    def get_num_groups(self):
        return self.groups


PARAMETERS = {
    "sample_kinds": ["sense", "antisense", "sense", "antisense"],
    "sample_parent_indices": [0, 0, 1, 1],
}


def test_biological_groups_expand_and_strands_can_split():
    matrix = Matrix()
    assert range_scaling.panel_groups(
        matrix, PARAMETERS, False, ["A", "B"], "together", "none", "heat") == ["A", "A", "B", "B"]
    assert range_scaling.panel_groups(
        matrix, PARAMETERS, False, ["A", "B"], "separate", "none", "heat") == [
            ("A", "sense"), ("A", "antisense"), ("B", "sense"), ("B", "antisense")]

    legacy = {"sample_kinds": PARAMETERS["sample_kinds"]}
    assert range_scaling.panel_groups(
        matrix, legacy, False, ["A", "B"], "together", "none", "heat") == ["A", "A", "B", "B"]


def test_biological_sample_labels_expand_by_parent_and_kind():
    assert range_scaling.expand_sample_labels(
        PARAMETERS, ["RNA", "PRO"], 4) == [
            "RNA_sense", "RNA_antisense", "PRO_sense", "PRO_antisense"]
    explicit = ["one", "two", "three", "four"]
    assert range_scaling.expand_sample_labels(PARAMETERS, explicit, 4) == explicit
    assert range_scaling.expand_sample_labels(
        {"sample_parent_indices": [0], "sample_kinds": ["sense"]},
        ["RNA"], 1) == ["RNA_sense"]


def test_source_labels_and_scale_groups_expand_across_replicates_and_strands():
    parameters = {
        "sample_kinds": ["sense", "antisense", "sense", "antisense"],
        "sample_parent_indices": [0, 0, 1, 1],
        "sample_group_indices": [0, 0, 0, 0],
    }
    assert range_scaling.expand_sample_labels(parameters, ["RNA"], 4) == [
        "RNA_rep1_sense", "RNA_rep1_antisense",
        "RNA_rep2_sense", "RNA_rep2_antisense",
    ]
    assert range_scaling.panel_groups(
        Matrix(), parameters, False, ["RNA"], "together", "none", "heat") == [
            "RNA", "RNA", "RNA", "RNA"]


def test_sample_label_expansion_requires_matching_kind_metadata():
    with pytest.raises(range_scaling.RangeScalingError, match="sample_kinds metadata"):
        range_scaling.expand_sample_labels(
            {"sample_parent_indices": [0, 0]}, ["RNA"], 2)
    assert range_scaling.expand_sample_labels(
        {"sample_parent_indices": [0, 1]}, ["RNA", "PRO"], 2) == ["RNA", "PRO"]


def test_local_mode_overrides_named_groups_for_selected_component():
    matrix = Matrix()
    heat = range_scaling.panel_groups(
        matrix, PARAMETERS, False, ["A", "B"], "together", "heat", "heat")
    plot = range_scaling.panel_groups(
        matrix, PARAMETERS, False, ["A", "B"], "together", "heat", "plot")
    assert len(set(heat)) == 4
    assert plot == ["A", "A", "B", "B"]


def test_endpoint_precedence_and_anti_name():
    mins, maxs = range_scaling.endpoint_specs(
        PARAMETERS, 4, False, None, [9], [0], [10], [1], None, None, [0])
    assert mins == [1.0, 0.0, 1.0, 0.0]
    assert maxs == [9.0, 9.0, 9.0, 9.0]


def test_grouped_auto_ranges_ignore_nan_and_preserve_mixed_signs():
    values = [np.array([-5, -1, np.nan]), np.array([1, 5]), np.array([100, 200])]
    mins, maxs = range_scaling.resolve_ranges(
        values, ["A", "A", "B"], ["auto"] * 3, ["auto"] * 3, 0, 100)
    assert mins == [-5, -5, 100]
    assert maxs == [5, 5, 200]


def test_zero_endpoint_is_retained_and_invalid_range_errors():
    mins, maxs = range_scaling.resolve_ranges(
        [np.array([-2, 3])], ["A"], [0.0], ["auto"], 0, 100)
    assert mins == [0.0]
    assert maxs == [3.0]
    with pytest.raises(ValueError, match="greater than or equal"):
        range_scaling.resolve_ranges([np.array([1, 2])], ["A"], [2], [1])
    with pytest.raises(ValueError, match="greater than or equal"):
        range_scaling.resolve_ranges([np.array([1, 2])], ["A"], [0], [0])


@pytest.mark.parametrize(("signal", "low", "high", "expected"), [
    (0.25, 0.0, "auto", (0.0, 0.25)),
    (0.25, "auto", "auto", (0.0, 0.25)),
    (-0.25, "auto", 0.0, (-0.25, 0.0)),
    (0.0, 0.0, "auto", (0.0, 1e-12)),
    (0.0, "auto", "auto", (-1e-12, 1e-12)),
])
def test_collapsed_heatmap_percentiles_use_group_extrema(signal, low, high, expected):
    mins, maxs = range_scaling.resolve_ranges(
        [np.zeros(100), np.r_[np.zeros(100), signal]],
        ["disc", "disc"], [low, low], [high, high],
    )
    assert list(zip(mins, maxs)) == [expected, expected]

def test_strand_endpoints_rejected_for_shared_per_group_axis():
    with pytest.raises(ValueError, match="cannot be used with --perGroup"):
        range_scaling.endpoint_specs(
            PARAMETERS, 2, True, None, None, None, None, [0], None, None, None)


def test_per_group_ignores_separate_strand_scaling_with_warning():
    with pytest.warns(UserWarning, match="ignored with --perGroup"):
        assert range_scaling.effective_strand_mode(True, "separate") == "together"


def test_structural_metadata_is_not_recycled():
    with pytest.warns(RuntimeWarning, match="sample_kinds"):
        assert range_scaling.sample_kinds({"sample_kinds": ["sense"]}, 2) == [
            "unknown", "unknown"]

    matrix = Matrix()
    stale = {"sample_parent_indices": [0, 0]}
    with pytest.warns(RuntimeWarning, match="sample_parent_indices"):
        assert range_scaling.panel_groups(
            matrix, stale, False, ["A", "B", "C", "D"],
            "together", "none", "heat") == ["A", "B", "C", "D"]


def test_distinct_scale_detection_uses_values_not_panel_count():
    assert not range_scaling.has_distinct_scales([0, 0], [10, 10])
    assert range_scaling.has_distinct_scales([0, 1], [10, 10])
    assert range_scaling.has_distinct_scales([None, None], [None, None])


@pytest.mark.parametrize("value", ["nan", "inf", "-inf", np.nan, np.inf])
def test_nonfinite_endpoints_are_rejected(value):
    with pytest.raises(argparse.ArgumentTypeError, match="finite"):
        range_scaling.endpoint(value)


def test_automatic_groups_only_selects_groups_with_auto_bounds():
    assert range_scaling.automatic_groups(
        ["A", "B", "C"], [0, "auto", None], [10, 20, "auto"]) == {"B", "C"}


def test_axis_auto_ranges_add_headroom_without_moving_explicit_anchors():
    mins, maxs = range_scaling.resolve_axis_ranges(
        [(0, 10), (-10, 0)], ["sense", "anti"],
        [0, "auto"], ["auto", 0])
    assert mins == [0, -10.5]
    assert maxs == [10.5, 0]
    assert range_scaling.resolve_axis_ranges(
        [(None, None)], ["empty"], ["auto"], ["auto"]) == ([None], [None])
