"""Shared range resolution for plotHeatmap and plotProfile."""

import argparse
import warnings

import numpy as np


class RangeScalingError(ValueError):
    """A user-facing error in plot-range configuration or resolution."""


def _list(value):
    if value is None:
        return []
    return value if isinstance(value, list) else [value]


def endpoint(value):
    """Return a numeric endpoint, ``auto``, or None (unconstrained)."""
    if value is None:
        return None
    if isinstance(value, (int, float)):
        number = float(value)
        if not np.isfinite(number):
            raise argparse.ArgumentTypeError("range endpoints must be finite")
        return number
    text = str(value).strip().lower()
    if text in ("", "none"):
        return None
    if text == "auto":
        return "auto"
    try:
        number = float(text)
    except ValueError as exc:
        raise argparse.ArgumentTypeError(
            f"range endpoint '{value}' must be a number, auto, or none") from exc
    if not np.isfinite(number):
        raise argparse.ArgumentTypeError(f"range endpoint '{value}' must be finite")
    return number


def _expand(values, count, default=None):
    values = _list(values)
    if not values:
        return [default] * count
    return [values[i % len(values)] for i in range(count)]


def sample_kinds(parameters, count):
    raw = parameters.get("sample_kinds") or []
    kinds = [str(x).lower() for x in raw]
    if not kinds:
        return ["unstranded"] * count
    if len(kinds) != count:
        warnings.warn(
            "Ignoring sample_kinds metadata because its length does not match "
            "the matrix sample count.", RuntimeWarning, stacklevel=2)
        return ["unknown"] * count
    return kinds


def expand_sample_labels(parameters, labels, count):
    """Expand source or biological labels across replicate and strand children."""
    labels = list(labels or [])
    parents = list(parameters.get("sample_parent_indices") or [])
    if len(parents) != count:
        return labels
    unique_parents = list(dict.fromkeys(parents))
    kinds = [str(kind).lower() for kind in parameters.get("sample_kinds") or []]
    if len(labels) == count and len(kinds) != count:
        return labels
    if len(kinds) != count:
        raise RangeScalingError(
            "cannot expand biological sample labels because sample_kinds metadata "
            "does not match the displayed sample count")
    source_groups = list(parameters.get("sample_group_indices") or [])
    if len(source_groups) == count:
        unique_groups = list(dict.fromkeys(source_groups))
    else:
        source_groups = []
        unique_groups = []

    if source_groups and len(labels) == len(unique_groups):
        label_by_group = dict(zip(unique_groups, labels))
        parents_by_group = {
            group: list(dict.fromkeys(
                parent for parent, child_group in zip(parents, source_groups)
                if child_group == group))
            for group in unique_groups
        }
        label_by_parent = {}
        for group, group_parents in parents_by_group.items():
            for replicate_index, parent in enumerate(group_parents, 1):
                label = label_by_group[group]
                if len(group_parents) > 1:
                    label = f"{label}_rep{replicate_index}"
                label_by_parent[parent] = label
    elif len(labels) == len(unique_parents):
        label_by_parent = dict(zip(unique_parents, labels))
    else:
        return labels

    expanded = []
    for parent, kind in zip(parents, kinds):
        label = label_by_parent[parent]
        if kind in ("sense", "antisense"):
            if not label.lower().endswith(f"_{kind}"):
                label = f"{label}_{kind}"
        elif parents.count(parent) > 1:
            raise RangeScalingError(
                f"cannot expand label {label!r}: child sample kind {kind!r} is ambiguous")
        expanded.append(label)
    return expanded


def effective_strand_mode(per_group, strand_mode):
    """Apply the shared-axis rule for ``--perGroup`` panels."""
    if per_group and strand_mode == "separate":
        warnings.warn(
            "--scaleStrands separate is ignored with --perGroup because each "
            "region-group panel has one shared scale.", UserWarning, stacklevel=2)
        return "together"
    return strand_mode


def panel_groups(matrix, parameters, per_group, raw_groups, strand_mode,
                 local_mode, component):
    """Resolve user groups to one group key per displayed panel."""
    count = matrix.get_num_groups() if per_group else matrix.get_num_samples()
    return panel_group_keys(count, parameters, per_group, raw_groups, strand_mode, local_mode, component)


def panel_group_keys(count, parameters, per_group, raw_groups, strand_mode,
                     local_mode=None, component="transform"):
    groups = _list(raw_groups) or ["global"]
    lowered = [str(x).lower() for x in groups]
    if len(groups) == 1 and lowered[0] == "global":
        result = ["global"] * count
    elif len(groups) == 1 and lowered[0] == "local":
        result = [f"local:{i}" for i in range(count)]
    elif per_group:
        if len(groups) != count:
            raise RangeScalingError(f"--scaleGroups requires {count} region-group values with --perGroup")
        result = list(groups)
    else:
        parents = parameters.get("sample_parent_indices") or []
        if parents and len(parents) != count:
            warnings.warn(
                "Ignoring sample_parent_indices metadata because its length does "
                "not match the matrix sample count.", RuntimeWarning, stacklevel=2)
            parents = []
        unique_parents = list(dict.fromkeys(parents))
        source_groups = parameters.get("sample_group_indices") or []
        if source_groups and len(source_groups) != count:
            warnings.warn(
                "Ignoring sample_group_indices metadata because its length does "
                "not match the matrix sample count.", RuntimeWarning, stacklevel=2)
            source_groups = []
        unique_source_groups = list(dict.fromkeys(source_groups))
        if source_groups and len(groups) == len(unique_source_groups):
            group_by_source = dict(zip(unique_source_groups, groups))
            result = [group_by_source[group] for group in source_groups]
        elif parents and len(groups) == len(unique_parents):
            group_by_parent = dict(zip(unique_parents, groups))
            result = [group_by_parent[parent] for parent in parents]
        elif not parents:
            kinds = sample_kinds(parameters, count)
            sense_count = kinds.count("sense")
            anti_count = kinds.count("antisense")
            if sense_count == anti_count == len(groups) and sense_count and sense_count + anti_count == count:
                occurrences = {"sense": 0, "antisense": 0}
                result = []
                for kind in kinds:
                    result.append(groups[occurrences[kind]])
                    occurrences[kind] += 1
            elif len(groups) == count:
                result = list(groups)
            else:
                raise RangeScalingError(
                    f"--scaleGroups requires {count} displayed-sample values; regenerate "
                    "the matrix to use biological-sample expansion metadata")
        elif len(groups) == count:
            result = list(groups)
        else:
            raise RangeScalingError(
                f"--scaleGroups requires {count} displayed-sample values, or one value "
                "per biological sample for matrices containing parent metadata")

    if local_mode in (component, "all"):
        result = [f"local:{component}:{i}" for i in range(count)]
    if strand_mode == "separate" and not per_group:
        kinds = sample_kinds(parameters, count)
        result = [(group, kind) for group, kind in zip(result, kinds)]
    return result


def endpoint_specs(parameters, count, per_group, component_min, component_max,
                   scale_min, scale_max, sense_min, sense_max, anti_min, anti_max):
    """Resolve endpoint precedence without calculating automatic values."""
    strand_values = any(_list(x) for x in (sense_min, sense_max, anti_min, anti_max))
    if per_group and strand_values:
        raise RangeScalingError("sense/anti scale endpoints cannot be used with --perGroup")
    mins = _expand(scale_min, count, "auto")
    maxs = _expand(scale_max, count, "auto")
    kinds = ["region"] * count if per_group else sample_kinds(parameters, count)
    for target, values, output in (
            ("sense", sense_min, mins), ("sense", sense_max, maxs),
            ("antisense", anti_min, mins), ("antisense", anti_max, maxs)):
        values = _list(values)
        if not values:
            continue
        matched = 0
        for index, kind in enumerate(kinds):
            if kind == target:
                output[index] = values[matched % len(values)]
                matched += 1
    for supplied, output in ((component_min, mins), (component_max, maxs)):
        supplied_values = _list(supplied)
        if supplied_values and not all(x is None or str(x).strip() == '' for x in supplied_values):
            output[:] = _expand(supplied, count)
    return [endpoint(x) for x in mins], [endpoint(x) for x in maxs]


def finite_values(values):
    values = np.ma.asarray(values).compressed()
    return values[np.isfinite(values)]


def resolve_ranges(panel_values, groups, min_specs, max_specs,
                   lower_percentile=1.0, upper_percentile=98.0):
    """Resolve auto endpoints by pooling finite panel values by group."""
    pooled = {}
    automatic = automatic_groups(groups, min_specs, max_specs)
    for values, group in zip(panel_values, groups):
        if group not in automatic:
            continue
        clean = finite_values(values)
        if clean.size:
            pooled.setdefault(group, []).append(clean)
    autos = {}
    for group, chunks in pooled.items():
        values = np.concatenate(chunks)
        autos[group] = tuple(map(float, np.percentile(
            values, [lower_percentile, upper_percentile, 0, 100])))
    mins, maxs = [], []
    for index, group in enumerate(groups):
        auto_min, auto_max, data_min, data_max = autos.get(group, (None,) * 4)
        use_auto_min = min_specs[index] == "auto"
        use_auto_max = max_specs[index] == "auto"
        lo = auto_min if use_auto_min else min_specs[index]
        hi = auto_max if use_auto_max else max_specs[index]
        if lo is not None and hi is not None and lo == hi and (use_auto_min or use_auto_max):
            # Sparse signal can leave the percentile range with zero width.
            if use_auto_min:
                lo = data_min
            if use_auto_max:
                hi = data_max
            if lo == hi:
                padding = max(abs(lo) * 0.01, 1e-12)
                if use_auto_min:
                    lo -= padding
                if use_auto_max:
                    hi += padding
        if lo is not None and hi is not None and lo >= hi:
            raise RangeScalingError(
                f"plot {index + 1} has minimum {lo} greater than or equal to maximum {hi}")
        mins.append(lo)
        maxs.append(hi)
    return mins, maxs


def needs_automatic_values(min_specs, max_specs):
    return "auto" in min_specs or "auto" in max_specs


def automatic_groups(groups, min_specs, max_specs):
    """Return groups whose data are needed to resolve an automatic endpoint."""
    return {
        group for group, lo, hi in zip(groups, min_specs, max_specs)
        if lo == "auto" or hi == "auto"
    }


def has_distinct_scales(mins, maxs):
    """Return whether displayed panels use more than one effective scale."""
    pairs = list(zip(mins, maxs))
    if len(pairs) > 1 and any(lo is None or hi is None for lo, hi in pairs):
        return True
    return len(set(pairs)) > 1


def resolve_axis_ranges(panel_limits, groups, min_specs, max_specs,
                        padding_fraction=0.05):
    """Resolve auto endpoints with headroom beyond matplotlib's natural limits."""
    pooled = {}
    for limits, group in zip(panel_limits, groups):
        lo, hi = limits
        if lo is not None and hi is not None and np.isfinite(lo) and np.isfinite(hi):
            old = pooled.get(group, (lo, hi))
            pooled[group] = (min(old[0], lo), max(old[1], hi))
    mins, maxs = [], []
    for index, group in enumerate(groups):
        auto_min, auto_max = pooled.get(group, (None, None))
        padding = 0.0
        if auto_min is not None and auto_max is not None:
            padding = max((auto_max - auto_min) * padding_fraction, 1e-12)
        if min_specs[index] == "auto":
            lo = None if auto_min is None else auto_min - padding
        else:
            lo = min_specs[index]
        if max_specs[index] == "auto":
            hi = None if auto_max is None else auto_max + padding
        else:
            hi = max_specs[index]
        if lo is not None and hi is not None and lo >= hi:
            raise RangeScalingError(
                f"plot {index + 1} has minimum {lo} greater than or equal to maximum {hi}")
        mins.append(lo)
        maxs.append(hi)
    return mins, maxs


def natural_limits(values, margin=0.05):
    """Approximate Matplotlib's default linear-axis limits for raw values."""
    clean = finite_values(values)
    if not clean.size:
        return (None, None)
    lo, hi = float(np.min(clean)), float(np.max(clean))
    if lo == hi:
        padding = max(abs(lo) * margin, 0.05)
    else:
        padding = (hi - lo) * margin
    return lo - padding, hi + padding


def add_arguments(group):
    group.add_argument('--scaleGroups', '--scale-groups', nargs='+', default=None,
                       help='Automatic range groups: global (default), local, or one named group per sample/panel.')
    group.add_argument('--scaleStrands', '--scale-strands', choices=['together', 'separate'],
                       default='together', help='Pool sense and antisense automatic ranges together or separately; '
                       'separate is ignored with --perGroup.')
    group.add_argument('--scaleLocal', '--scale-local', choices=['none', 'heat', 'plot', 'all'],
                       default='none', help='Use panel-local automatic scaling for heatmaps, profiles, or both.')
    for camel, hyphen, help_text in (
        ('scaleMin', 'scale-min', 'Default minimum for both heatmap and profile ranges.'),
        ('scaleMax', 'scale-max', 'Default maximum for both heatmap and profile ranges.'),
        ('scaleMinSense', 'scale-min-sense', 'Minimum for sense samples.'),
        ('scaleMaxSense', 'scale-max-sense', 'Maximum for sense samples.'),
        ('scaleMinAnti', 'scale-min-anti', 'Minimum for antisense samples.'),
        ('scaleMaxAnti', 'scale-max-anti', 'Maximum for antisense samples.'),
    ):
        group.add_argument(f'--{camel}', f'--{hyphen}', nargs='+', default=None,
                           metavar='VALUE', help=help_text + ' Accepts a finite FLOAT, auto, or none; none leaves '
                           'that endpoint independently controlled by each panel.')
