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


def test_local_minmax_uses_raw_zero_as_scale_origin():
    transformed = transform_samples(
        [np.array([1.0, 3.0]), np.array([10.0, 20.0])],
        "minmax", scope="local",
    )
    np.testing.assert_allclose(transformed, [[100.0 / 3.0, 100.0], [50.0, 100.0]])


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
