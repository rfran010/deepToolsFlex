import numpy as np

from deeptools.signal_transform import transform_matrix, transform_samples


def test_none_preserves_signed_values():
    values = np.array([-2.0, 0.0, 4.0])
    np.testing.assert_array_equal(transform_samples([values])[0], values)


def test_log2_auto_pseudocount_uses_half_smallest_positive_magnitude():
    transformed = transform_samples(
        [np.array([-2.0, 4.0])], "log2", "auto"
    )[0]
    np.testing.assert_allclose(transformed, np.log2([3.0, 5.0]))


def test_global_zscore_uses_pooled_statistics():
    transformed = transform_samples(
        [np.array([1.0, 2.0]), np.array([3.0, 4.0])],
        "zscore", "auto", "global",
    )
    expected = (np.arange(1.0, 5.0) - 2.5) / np.std(np.arange(1.0, 5.0))
    np.testing.assert_allclose(np.concatenate(transformed), expected)


def test_local_minmax_uses_observed_minimum():
    transformed = transform_samples(
        [np.array([1.0, 3.0]), np.array([10.0, 20.0])],
        "minmax", scope="local",
    )
    np.testing.assert_allclose(transformed, [[0.0, 100.0], [0.0, 100.0]])


def test_matrix_anchors_zero_and_mirrors_sense_and_antisense():
    matrix = np.array([[0.0, 1.0, 0.0, -1.0], [2.0, 4.0, -2.0, -4.0]])
    transform_matrix(
        matrix, [0, 2, 4], ["sample_sense", "sample_antisense"],
        "zscore", "auto", "global",
    )
    np.testing.assert_allclose(matrix[:, :2], -matrix[:, 2:])
    np.testing.assert_allclose(matrix[0, [0, 2]], 0.0)
    assert np.nanmin(matrix[:, :2]) == 0
    assert np.nanmax(matrix[:, 2:]) == 0


def test_stranded_log_transform_is_zero_anchored_and_mirrored():
    samples = [np.array([0.0, 1.0, 3.0]), np.array([0.0, -1.0, -3.0])]
    sense, antisense = transform_samples(
        samples, "log2", 1.0, "global",
        labels=["sample_sense", "sample_antisense"],
        polarities=["sense", "antisense"],
    )
    np.testing.assert_allclose(sense, [0.0, 1.0, 2.0])
    np.testing.assert_allclose(antisense, -sense)


def test_stranded_log_transform_rejects_zero_pseudocount():
    with np.testing.assert_raises_regex(ValueError, "positive.*pseudocount"):
        transform_samples(
            [np.array([0.0, 1.0])], "log2", "none",
            labels=["sample_sense"], polarities=["sense"],
        )


def test_mixed_sign_warning(capsys):
    transform_samples([np.array([-1.0, 2.0])], "minmax", labels=["mixed"])
    assert "both positive and negative" in capsys.readouterr().err


def test_percent_transforms_use_distinct_denominators():
    samples = [np.array([97.0, 105.0, 112.0])]
    for method, expected in (
        ("minmax", [0.0, 53.33, 100.0]),
        ("min", [0.0, 8.25, 15.46]),
        ("max", [86.61, 93.75, 100.0]),
    ):
        np.testing.assert_allclose(transform_samples(samples, method), [expected], atol=0.005)


def test_min_with_zero_reference_is_missing_except_for_constant_zero(capsys):
    np.testing.assert_array_equal(transform_samples([np.array([0.0, 2.0])], "min"), [[np.nan, np.nan]])
    assert "transformed values are missing" in capsys.readouterr().err
    np.testing.assert_array_equal(transform_samples([np.array([0.0, 0.0])], "min"), [[0.0, 0.0]])
    assert "all zero and remain zero" in capsys.readouterr().err


def test_min_warns_once_for_a_pooled_scope(capsys):
    transform_samples([np.array([0.0]), np.array([2.0])], "min", scope="global")
    assert capsys.readouterr().err.count("observed a zero minimum for global scope") == 1


def test_scale_groups_pool_extrema_between_assigned_samples():
    samples = [np.array([2.0, 4.0]), np.array([6.0, 10.0]), np.array([9.0, 12.0])]
    transformed = transform_samples(samples, "minmax", scale_groups=["a", "a", "b"])
    np.testing.assert_array_equal(transformed, [[0.0, 25.0], [50.0, 100.0], [0.0, 100.0]])


def test_stranded_zscore_shifts_observed_minimum_and_can_be_disabled():
    samples = [np.array([4.0, 6.0]), np.array([-13.0, -15.0])]
    sense, anti = transform_samples(samples, "zscore", scope="local", polarities=["sense", "antisense"])
    np.testing.assert_array_equal(sense, [0.0, 2.0])
    np.testing.assert_array_equal(anti, [0.0, -2.0])
    raw = transform_samples(samples, "zscore", scope="local", polarities=["sense", "antisense"], no_negation=True)
    np.testing.assert_array_equal(raw, [[-1.0, 1.0], [-1.0, 1.0]])


def test_signed_transform_opt_out_warns_and_preserves_sign(capsys):
    samples = [np.array([-4.0, -2.0])]
    np.testing.assert_array_equal(transform_samples(samples, "min", absolutely_not=True), [[0.0, -50.0]])
    assert "negative values with --absolutely-not" in capsys.readouterr().err
