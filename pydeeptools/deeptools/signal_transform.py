"""Shared signal transformations for tracks and plot matrices."""

import argparse
import sys
from itertools import pairwise

import numpy as np

TRANSFORMS = ("none", "log2", "log10", "zscore", "minmax")
SCOPES = ("local", "global")


def pseudocount(value):
    """Parse a transform pseudocount while retaining symbolic modes."""
    if value in ("none", "auto"):
        return value
    try:
        parsed = float(value)
    except (TypeError, ValueError) as error:
        raise argparse.ArgumentTypeError(
            "transform pseudocount must be 'none', 'auto', or a non-negative number"
        ) from error
    if parsed < 0:
        raise argparse.ArgumentTypeError("transform pseudocount cannot be negative")
    return parsed


def add_arguments(parser):
    """Add the common transform CLI options to an argument parser."""
    group = parser.add_argument_group("Signal transformation options")
    group.add_argument(
        "--transform", choices=TRANSFORMS, default="none",
        help="Transform signal magnitudes before output or plotting. 'minmax' scales to 0-100.",
    )
    group.add_argument(
        "--transform-pseudocount", type=pseudocount, default="auto",
        help="Pseudocount for log transforms: none, auto (half the smallest positive value), or FLOAT.",
    )
    group.add_argument(
        "--transform-scope", choices=SCOPES, default="local",
        help="Calculate transform statistics independently per sample or from all samples together.",
    )
    return parser


def _warn_mixed_sign(values, label):
    finite = np.asarray(values)[np.isfinite(values)]
    if np.any(finite < 0) and np.any(finite > 0):
        sys.stderr.write(
            f"WARNING: Signal '{label}' contains both positive and negative values; "
            "transformations use their absolute magnitudes.\n"
        )


def _resolve_pseudocount(values, setting):
    if setting == "none":
        return 0.0
    if setting != "auto":
        return float(setting)
    positive = values[np.isfinite(values) & (values > 0)]
    return float(np.min(positive) / 2.0) if positive.size else 0.0


def _transform(values, method, pseudocount_setting, stats_values):
    result = np.abs(np.asarray(values, dtype=float))
    stats = np.abs(np.asarray(stats_values, dtype=float))
    finite_stats = stats[np.isfinite(stats)]
    if method in ("log2", "log10"):
        pc = _resolve_pseudocount(finite_stats, pseudocount_setting)
        result = result + pc
        with np.errstate(divide="ignore", invalid="ignore"):
            result = np.log2(result) if method == "log2" else np.log10(result)
        result[~np.isfinite(result)] = np.nan
    elif method == "zscore":
        mean = np.mean(finite_stats) if finite_stats.size else np.nan
        std = np.std(finite_stats) if finite_stats.size else np.nan
        result = np.zeros_like(result) if not np.isfinite(std) or std == 0 else (result - mean) / std
    elif method == "minmax":
        if finite_stats.size:
            lower, upper = 0.0, np.max(finite_stats)
            result = np.zeros_like(result) if upper == lower else 100.0 * (result - lower) / (upper - lower)
        else:
            result[:] = np.nan
    return result


def transform_samples(samples, method="none", pseudocount_setting="auto", scope="local",
                      labels=None, polarities=None):
    """Transform a sequence of sample arrays, preserving each array's shape."""
    arrays = [np.asarray(sample, dtype=float) for sample in samples]
    if method == "none":
        return [array.copy() for array in arrays]
    labels = labels or [f"sample {index + 1}" for index in range(len(arrays))]
    polarities = polarities or [None] * len(arrays)
    for array, label in zip(arrays, labels):
        _warn_mixed_sign(array, label)
    pooled = np.concatenate([array.ravel() for array in arrays]) if arrays else np.array([])
    output = []
    for array, polarity in zip(arrays, polarities):
        stats = pooled if scope == "global" else array
        transformed = _transform(array, method, pseudocount_setting, stats)
        if polarity in ("sense", "antisense"):
            zero = _transform(np.array([0.0]), method, pseudocount_setting, stats)[0]
            if not np.isfinite(zero):
                if np.any(np.abs(array[np.isfinite(array)]) > 0):
                    raise ValueError(
                        "Stranded log transformations require a positive "
                        "--transform-pseudocount (use 'auto' or FLOAT > 0)."
                    )
                transformed = np.zeros_like(transformed)
            else:
                # Anchor raw zero signal at transformed zero. This retains the
                # selected scale while making signal strength a distance from
                # the biological zero rather than from an observed extremum.
                transformed = np.maximum(transformed - zero, 0.0)
            if polarity == "antisense":
                transformed = -transformed
        output.append(transformed)
    return output


def transform_matrix(matrix, sample_boundaries, sample_labels, method, pseudocount_setting, scope,
                     sample_kinds=None):
    """Transform sample blocks in a computeMatrix matrix in place."""
    boundaries = list(pairwise(sample_boundaries))
    samples = [matrix[:, start:end] for start, end in boundaries]
    if sample_kinds and len(sample_kinds) == len(sample_labels):
        polarities = [kind if kind in ("sense", "antisense") else None for kind in sample_kinds]
    else:
        polarities = [
            "antisense" if label.endswith("_antisense") else "sense" if label.endswith("_sense") else None
            for label in sample_labels
        ]
    transformed = transform_samples(samples, method, pseudocount_setting, scope, sample_labels, polarities)
    for values, (start, end) in zip(transformed, boundaries):
        matrix[:, start:end] = values

