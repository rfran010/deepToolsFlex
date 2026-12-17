"""Shared signal transformations for tracks and plot matrices."""

import argparse
import sys
from collections import defaultdict
from itertools import pairwise

import numpy as np

TRANSFORMS = ("none", "log2", "log10", "zscore", "minmax", "min", "max")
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


def add_arguments(parser, *, plot=False, grouped=False, magnitude_options=True):
    """Add the common transform CLI options to an argument parser."""
    group = parser.add_argument_group("Signal transformation options")
    group.add_argument(
        "--transform", choices=TRANSFORMS, default="none",
        help="Transform absolute signal by default. 'minmax' maps the observed range to 0-100. "
             "'min' subtracts the observed minimum and divides by that minimum in percent. "
             "'max' divides by the observed maximum in percent.",
    )
    group.add_argument(
        "--transform-pseudocount", type=pseudocount, default="auto",
        help="Pseudocount for log transforms: none, auto (half the smallest positive value), or FLOAT.",
    )
    group.add_argument(
        "--transform-scope",
        choices=(*SCOPES, "scaleGroups", "auto") if plot or grouped else SCOPES,
        default="auto" if plot or grouped else "global",
        help=("Pool statistics globally by default. Auto uses explicit --scaleGroups when supplied. "
              "Set local for per-sample statistics or global to override grouping."
              if plot or grouped else "Pool transform statistics globally or calculate them locally."),
    )
    if magnitude_options:
        group.add_argument(
            "--absolutely-not", "--absolutelyNot", action="store_true",
            help="Transform signed input without taking absolute values. Warn if a track contains negatives.",
        )
    if plot:
        group.add_argument(
            "--no-negation", "--noNegation", action="store_true",
            help="Keep the ordinary transformed values for sense and antisense without shifting or negating.",
        )
    return parser


def resolve_scope(scope, groups):
    if scope == "auto":
        return "scaleGroups" if groups else "global"
    return scope


def warn_signed_signal(values, label, absolutely_not):
    finite = np.asarray(values)[np.isfinite(values)]
    if np.any(finite < 0):
        if np.any(finite > 0):
            sys.stderr.write(
                f"WARNING: Signal '{label}' contains both positive and negative values "
                "and may already be z-scored or log transformed.\n"
            )
        if absolutely_not:
            sys.stderr.write(
                f"WARNING: Signal '{label}' contains negative values with --absolutely-not.\n"
            )


def _resolve_pseudocount(values, setting):
    if setting == "none":
        return 0.0
    if setting != "auto":
        return float(setting)
    positive = values[np.isfinite(values) & (values > 0)]
    return float(np.min(positive) / 2.0) if positive.size else 0.0


def _transform(values, method, pseudocount_setting, stats_values, stats_weights=None):
    result = np.array(values, dtype=float, copy=True)
    stats = np.asarray(stats_values, dtype=float)
    valid = np.isfinite(stats)
    if stats_weights is not None:
        valid &= stats_weights > 0
        stats_weights = stats_weights[valid]
    finite_stats = stats[valid]
    if method in ("log2", "log10"):
        pc = _resolve_pseudocount(finite_stats, pseudocount_setting)
        result = result + pc
        with np.errstate(divide="ignore", invalid="ignore"):
            result = np.log2(result) if method == "log2" else np.log10(result)
        result[~np.isfinite(result)] = np.nan
    elif method == "zscore":
        mean = np.average(finite_stats, weights=stats_weights) if finite_stats.size else np.nan
        std = np.sqrt(np.average((finite_stats - mean) ** 2, weights=stats_weights)) if finite_stats.size else np.nan
        result = np.zeros_like(result) if not np.isfinite(std) or std == 0 else (result - mean) / std
    elif method in ("minmax", "min", "max"):
        if finite_stats.size:
            lower = 0.0 if method == "max" else np.min(finite_stats)
            upper = np.max(finite_stats)
            denominator = lower if method == "min" else upper - lower
            if denominator != 0:
                result = 100.0 * (result - lower) / denominator
            else:
                result.fill(np.nan if method == "min" and upper != 0 else 0.0)
        else:
            result[:] = np.nan
    result[~np.isfinite(values)] = np.nan
    return result


def transform_samples(samples, method="none", pseudocount_setting="auto", scope="auto",
                      labels=None, polarities=None, *, weights=None, absolutely_not=False,
                      no_negation=False, scale_groups=None):
    """Transform a sequence of sample arrays, preserving each array's shape."""
    arrays = [np.asarray(sample, dtype=float) for sample in samples]
    labels = labels or [f"sample {index + 1}" for index in range(len(arrays))]
    polarities = polarities or [None] * len(arrays)
    if method != "none" or absolutely_not:
        for array, label in zip(arrays, labels):
            warn_signed_signal(array, label, absolutely_not)
    if method == "none":
        return [array.copy() for array in arrays]
    if not absolutely_not:
        arrays = [np.abs(array) for array in arrays]

    scope = resolve_scope(scope, scale_groups)
    keys = ([0] * len(arrays) if scope == "global" else
            list(scale_groups) if scope == "scaleGroups" and scale_groups is not None
            else list(range(len(arrays))))
    weight_arrays = [np.asarray(weight, dtype=float) for weight in weights] if weights is not None else [None] * len(arrays)
    members = defaultdict(list)
    for index, key in enumerate(keys):
        members[key].append(index)
    stats = {
        key: (
            np.concatenate([arrays[i].ravel() for i in indices]),
            np.concatenate([weight_arrays[i].ravel() for i in indices]) if weights is not None else None,
        )
        for key, indices in members.items()
    }

    if method == "min":
        for key, (pooled, pooled_weights) in stats.items():
            eligible = np.isfinite(pooled)
            if pooled_weights is not None:
                eligible &= pooled_weights > 0
            finite = pooled[eligible]
            if finite.size and np.min(finite) == 0:
                scope_label = ("global scope" if scope == "global" else
                               f"scale group {key!r}" if scale_groups is not None else
                               f"sample {labels[members[key][0]]!r}")
                outcome = ("The data are all zero and remain zero." if np.max(finite) == 0 else
                           "Division by zero is undefined, so the transformed values are missing.")
                sys.stderr.write(f"WARNING: --transform min observed a zero minimum for {scope_label}. {outcome}\n")

    output = []
    for array, polarity, key in zip(arrays, polarities, keys):
        pooled, pooled_weights = stats[key]
        transformed = _transform(array, method, pseudocount_setting, pooled, pooled_weights)
        if not no_negation and polarity in ("sense", "antisense"):
            if method == "zscore":
                finite = transformed[np.isfinite(transformed)]
                if finite.size:
                    transformed -= np.min(finite)
            elif method in ("log2", "log10"):
                zero = _transform(np.array([0.0]), method, pseudocount_setting, pooled, pooled_weights)[0]
                if not np.isfinite(zero):
                    if np.any(array[np.isfinite(array)] > 0):
                        raise ValueError(
                            "Stranded log transformations require a positive "
                            "--transform-pseudocount (use 'auto' or FLOAT > 0)."
                        )
                    transformed = np.where(array == 0.0, 0.0, np.nan)
                else:
                    transformed = np.maximum(transformed - zero, 0.0)
            elif method == "max":
                transformed = np.maximum(transformed, 0.0)
            if polarity == "antisense":
                transformed = -transformed
        output.append(transformed)
    return output


def transform_matrix(matrix, sample_boundaries, sample_labels, method, pseudocount_setting, scope,
                     sample_kinds=None, *, absolutely_not=False, no_negation=False,
                     scale_groups=None, region_boundaries=None):
    """Transform sample blocks in a computeMatrix matrix in place."""
    if method == "none" and not absolutely_not:
        return
    columns = list(pairwise(sample_boundaries))
    rows = list(pairwise(region_boundaries)) if region_boundaries is not None else [(0, len(matrix))]
    if sample_kinds and len(sample_kinds) == len(sample_labels):
        polarities = [kind if kind in ("sense", "antisense") else None for kind in sample_kinds]
    else:
        polarities = [
            "antisense" if label.endswith("_antisense") else "sense" if label.endswith("_sense") else None
            for label in sample_labels
        ]
    blocks = [matrix[r0:r1, c0:c1] for r0, r1 in rows for c0, c1 in columns]
    if region_boundaries is not None:
        scale_groups = [key for key in scale_groups for _ in columns]
    transformed = transform_samples(
        blocks, method, pseudocount_setting, scope, list(sample_labels) * len(rows), polarities * len(rows),
        absolutely_not=absolutely_not, no_negation=no_negation, scale_groups=scale_groups,
    )
    for block, values in zip(blocks, transformed):
        block[:] = values
