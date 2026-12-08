import os
import re
import sys
from collections import Counter

import numpy as np

from deeptools.heatmapper_utilities import justify_text


def set_plot_region_labels(matrix, labels):
    """Apply plot labels, allowing a leading TSV header in shell-extracted lists."""
    expected = matrix.get_num_groups()
    if len(labels) == expected + 1 and labels[0] == "regionsLabel":
        print("WARNING: Skipping the leading regionsLabel table header. "
              "Pass the table via --fileParameters to load labels directly.",
              file=sys.stderr)
        labels = labels[1:]
    if len(labels) != expected:
        raise SystemExit(
            f"ERROR: --regionsLabel received {len(labels)} labels for {expected} "
            "region groups. Supply one label per group or use the matrix labels.")
    matrix.set_group_labels(labels)


def truncate_label(label, max_characters):
    """Retain up to ``max_characters`` and append an ellipsis if truncated."""
    label = str(label)
    max_characters = max(1, int(max_characters))
    if len(label) <= max_characters:
        return label
    return f"{label[:max_characters]}..."


def _label_tokens(label):
    tokens = [token for token in re.split(r'[._-]+', os.path.basename(str(label))) if token]
    file_extensions = {'bam', 'bed', 'bedgraph', 'bw', 'bigwig', 'cram', 'gz'}
    if len(tokens) > 1 and tokens[-1].lower() in file_extensions:
        tokens[-2] = f"{tokens[-2]}.{tokens[-1]}"
        tokens.pop()
    return tokens


def smart_labels(labels):
    labels = [str(label) for label in labels]
    if len(labels) < 2:
        return None, labels
    token_lists = [_label_tokens(label) for label in labels]
    common = Counter(token_lists[0])
    for tokens in token_lists[1:]:
        common &= Counter(tokens)
    if not common:
        return None, labels
    remaining_common = common.copy()
    representative = []
    for token in token_lists[0]:
        if remaining_common[token]:
            representative.append(token)
            remaining_common[token] -= 1
    unique_labels = []
    for tokens in token_lists:
        remaining = common.copy()
        unique = []
        for token in tokens:
            if remaining[token]:
                remaining[token] -= 1
                continue
            token = re.sub(r'(?i)^rep(?:licate)?(?=.)', '', token)
            if token:
                unique.append(token)
        unique_labels.append('_'.join(unique))
    if not representative or any(not label for label in unique_labels):
        return None, labels
    if len(set(unique_labels)) != len(unique_labels):
        return None, labels
    return ','.join(representative), unique_labels


class LabelTruncator:
    def __init__(self, matrix, mode, plot_width, plot_height, per_group, sample_labels=None):
        self.characters_per_4cm = {'sample': 16, 'region': 16}
        self.mode = mode
        self.plot_width = plot_width
        self.plot_height = plot_height
        self.per_group = per_group
        sample_labels = matrix.sample_labels if sample_labels is None else sample_labels
        self.sample_count = len(sample_labels)
        self.group_count = matrix.get_num_groups()
        self.smart_sets = {
            'sample': smart_labels(sample_labels),
            'region': smart_labels(matrix.group_labels),
        }
        group_sizes = np.diff(matrix.group_boundaries).astype(float)
        self.group_heights = plot_height * group_sizes / group_sizes.sum()

    def format(self, label, role, dimension_cm, crowded):
        if self.mode == 'never' or (self.mode == 'auto' and not crowded and dimension_cm >= 4):
            return str(label)
        return truncate_label(label, round(self.characters_per_4cm[role] * dimension_cm / 4.0))

    def smart_format(self, label, role, label_index, dimension_cm):
        representative, unique_labels = self.smart_sets[role]
        if representative is None or label_index is None or label_index >= len(unique_labels):
            return self.format(label, role, dimension_cm, True)
        unique = truncate_label(unique_labels[label_index], round(self.characters_per_4cm[role] * dimension_cm / 4.0))
        return f"{representative}\n{unique}" if role == 'sample' and label_index == 0 else unique

    def column(self, label, role, label_index=None):
        count = self.group_count if self.per_group else self.sample_count
        if self.mode == 'smart':
            return self.smart_format(label, role, label_index, self.plot_width)
        return self.format(label, role, self.plot_width, count > 1)

    def row(self, label, role, row_index):
        if self.per_group:
            dimension, count = self.plot_height / self.sample_count, self.sample_count
        else:
            dimension, count = self.group_heights[row_index], self.group_count
        if self.mode == 'smart':
            return self.smart_format(label, role, row_index, dimension)
        return self.format(label, role, dimension, count > 1)

    def profile_line(self, label, label_index, *, classic_view):
        """Format a summary curve's label in either plotting command."""
        role = 'sample' if self.per_group else 'region'
        count = self.sample_count if self.per_group else self.group_count
        if self.mode == 'smart':
            return self.smart_format(label, role, label_index, self.plot_width)
        if not classic_view:
            if role == 'sample':
                label = re.sub(r"\.filtered\..*", "", label)
            else:
                label = label.replace('.bed', '')
        label = self.format(label, role, self.plot_width, count > 1)
        if not classic_view and self.mode == 'never':
            return justify_text(label, 15)
        return label
