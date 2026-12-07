
import argparse
import copy
import os
import re
import sys
from collections import Counter

import matplotlib
import matplotlib.pyplot as plt
import numpy as np
from matplotlib import gridspec, ticker
from matplotlib.font_manager import FontProperties

# own modules
from deeptools import (
    heatmapper,
    matplotlib_defaults,  # noqa: F401
    parserCommon,
    range_scaling,
    signal_transform,
)
from deeptools.computeMatrixOperations import filterHeatmapValues
from deeptools.config import add_config_arguments, parse_tool_args
from deeptools.heatmapper_utilities import justify_text, plot_single
from deeptools.label_utils import set_plot_region_labels

debug = 0
plt.ioff()


def truncate_label(label, max_characters):
    """Retain up to ``max_characters`` and append an ellipsis if truncated."""
    label = str(label)
    max_characters = max(1, int(max_characters))
    if len(label) <= max_characters:
        return label
    return f"{label[:max_characters]}..."


def _label_tokens(label):
    """Split a file-like label into structural tokens."""
    tokens = [token for token in re.split(r'[._-]+', os.path.basename(str(label))) if token]
    file_extensions = {'bam', 'bed', 'bedgraph', 'bw', 'bigwig', 'cram', 'gz'}
    if len(tokens) > 1 and tokens[-1].lower() in file_extensions:
        tokens[-2] = f"{tokens[-2]}.{tokens[-1]}"
        tokens.pop()
    return tokens


def smart_labels(labels):
    """Return a shared structural header and the unique part of each label."""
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
    """Dimension-aware label truncation for sample and region roles."""

    def __init__(self, matrix, mode, heatmap_width, heatmap_height, per_group):
        self.characters_per_4cm = {'sample': 16, 'region': 16}
        self.mode = mode
        self.heatmap_width = heatmap_width
        self.heatmap_height = heatmap_height
        self.per_group = per_group
        self.sample_count = matrix.get_num_samples()
        self.group_count = matrix.get_num_groups()
        self.smart_sets = {
            'sample': smart_labels(matrix.sample_labels),
            'region': smart_labels(matrix.group_labels),
        }
        group_sizes = np.diff(matrix.group_boundaries).astype(float)
        self.group_heights = heatmap_height * group_sizes / group_sizes.sum()

    def format(self, label, role, dimension_cm, crowded):
        if self.mode == 'never' or (self.mode == 'auto' and not crowded and dimension_cm >= 4):
            return str(label)
        base = self.characters_per_4cm[role]
        return truncate_label(label, round(base * dimension_cm / 4.0))

    def smart_format(self, label, role, label_index, dimension_cm):
        representative, unique_labels = self.smart_sets[role]
        if representative is None or label_index is None or label_index >= len(unique_labels):
            return self.format(label, role, dimension_cm, True)
        base = self.characters_per_4cm[role]
        unique = truncate_label(unique_labels[label_index], round(base * dimension_cm / 4.0))
        if label_index == 0:
            return f"{representative}\n{unique}"
        return unique

    def column(self, label, role, label_index=None):
        column_count = self.group_count if self.per_group else self.sample_count
        if self.mode == 'smart':
            return self.smart_format(label, role, label_index, self.heatmap_width)
        return self.format(label, role, self.heatmap_width, column_count > 1)

    def row(self, label, role, row_index):
        if self.per_group:
            dimension = self.heatmap_height / self.sample_count
            row_count = self.sample_count
        else:
            dimension = self.group_heights[row_index]
            row_count = self.group_count
        if self.mode == 'smart':
            return self.smart_format(label, role, row_index, dimension)
        return self.format(label, role, dimension, row_count > 1)

    def profile_line(self, label, role, label_index=None):
        line_count = self.sample_count if self.per_group else self.group_count
        if self.mode == 'smart':
            return self.smart_format(label, role, label_index, self.heatmap_width)
        return self.format(label, role, self.heatmap_width, line_count > 1)

def parse_arguments(args=None):
    parser = argparse.ArgumentParser(
        parents=[parserCommon.heatmapperMatrixArgs(),
                 parserCommon.heatmapperOutputArgs(mode='heatmap'),
                 parserCommon.heatmapperOptionalArgs(mode='heatmap')],
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
        description='This tool creates a heatmap for '
        'scores associated with genomic regions. '
        'The program requires a matrix file '
        'generated by the tool ``computeMatrix``.',
        epilog='An example usage is: plotHeatmap -m matrix.gz',
        usage='plotHeatmap -m matrix.gz\n'
        'help: plotHeatmap -h / plotHeatmap --help',
        add_help=False)
    parser.add_argument(
        '--classic-view', '--classicView',
        action='store_true',
        help='Use the deepTools 3.5.6 plotHeatmap rendering style while retaining '
             'support for current computeMatrix files and options.')
    parser.add_argument(
        '--truncate-labels', '--truncateLabels',
        choices=['always', 'never', 'auto', 'smart'],
        default='always',
        help='Truncate sample and region labels using limits scaled to each panel. '
             'Sample and region labels retain 16 characters per 4 cm before the ellipsis. Auto truncates '
             'only crowded or undersized panels; smart extracts shared file structure.')

    add_config_arguments(parser)
    return parser


def process_args(args=None):
    parser = parse_arguments()
    args = parse_tool_args(parser, args, "plotHeatmap")

    args.heatmapHeight = args.heatmapHeight if args.heatmapHeight > 3 and args.heatmapHeight <= 100 else 10

    if not matplotlib.colors.is_color_like(args.missingDataColor):
        sys.exit(f"The value {args.missingDataColor}  for --missingDataColor is not valid")

    args.boxAroundHeatmaps = args.boxAroundHeatmaps == 'yes'

    return args


def prepare_layout(hm_matrix, heatmapsize, showSummaryPlot, showColorbar, perGroup, colorbar_position, fig,
                   classic_view=False):
    """
    prepare the plot layout
    as a grid having as many rows
    as samples (+1 for colobar)
    and as many rows as groups (or clusters) (+1 for profile plot)
    """
    heatmapwidth, heatmapheight = heatmapsize
    summary_spacer = heatmapwidth / 8

    numcols = hm_matrix.get_num_samples()
    numrows = hm_matrix.get_num_groups()
    if perGroup:
        numcols, numrows = numrows, numcols

    # the rows have different size depending
    # on the number of regions contained in the
    if perGroup:
        # heatmap
        height_ratio = np.array([np.amax(np.diff(hm_matrix.group_boundaries))] * numrows)
        # scale ratio to sum = heatmapheight
        height_ratio = heatmapheight * (height_ratio.astype(float) / height_ratio.sum())
    else:
        # heatmap
        height_ratio = np.diff(hm_matrix.group_boundaries)
        # scale ratio to sum = heatmapheight
        height_ratio = heatmapheight * (height_ratio.astype(float) / height_ratio.sum())

    # convert the height_ratio from numpy array back to list
    height_ratio = height_ratio.tolist()
    # the width ratio is equal for all heatmaps
    width_ratio = [heatmapwidth] * numcols

    if showColorbar:
        if colorbar_position == 'below':
            numrows += 2  # a spacer needs to be added to avoid overlaps
            # Match the metaplot's whitespace. Constrained layout also reserves
            # room for the heatmap's x-axis title and tick labels.
            colorbar_spacer = min(summary_spacer, 2 / 2.54) if classic_view else 4 / 2.54
            height_ratio += [colorbar_spacer]
            height_ratio += [1 / 2.54]
        else:
            numcols += 1
            width_ratio += [1 / 2.54]

    if showSummaryPlot:
        numrows += 2  # plus 2 because a spacer is added
        # make height of summary plot
        # proportional to the width of heatmap
        sumplot_height = heatmapwidth
        height_ratio = np.concatenate([[sumplot_height, summary_spacer], height_ratio])

    grids = gridspec.GridSpec(numrows, numcols, height_ratios=height_ratio, width_ratios=width_ratio, figure=fig)

    return grids

def addProfilePlot(hm, plt, fig, grids, iterNum, iterNum2, perGroup, averageType, plot_type, yAxisLabel, color_list, yMin, yMax, label_rotation=45.0, classic_view=False, label_truncator=None, scale_groups=None):
    """
    Add profile plots to the summary row.
    """
    if label_truncator is None:
        label_truncator = LabelTruncator(hm.matrix, 'never', 4, 4, perGroup)
    ax_list = []
    for sample_id in range(iterNum):
        if perGroup:
            title = hm.matrix.group_labels[sample_id]
            tickIdx = sample_id % hm.matrix.get_num_samples()
        else:
            title = hm.matrix.sample_labels[sample_id]
            tickIdx = sample_id
        if not classic_view and label_truncator.mode != 'smart':
            title = title.replace('.bw', '')
            if not perGroup:
                title = re.sub(r"\.filtered\..*", "", title)
        title_role = 'region' if perGroup else 'sample'
        title = label_truncator.column(title, title_role, sample_id)
        if not classic_view and label_truncator.mode == 'never':
            title = justify_text(title, 15)

        ax_profile = fig.add_subplot(grids[0, sample_id])

        if classic_view:
            ax_profile.set_title(title)
        else:
            ax_profile.set_title(title, loc="center", multialignment="left", fontsize=8.5)


        for group in range(iterNum2):
            if perGroup:
                sub_matrix = hm.matrix.get_matrix(sample_id, group)
                line_label = sub_matrix['sample']
                if not classic_view and label_truncator.mode != 'smart':
                    line_label = re.sub(r"\.filtered\..*", "", line_label)
            else:
                sub_matrix = hm.matrix.get_matrix(group, sample_id)
                line_label = sub_matrix['group']
                if not classic_view and label_truncator.mode != 'smart':
                    line_label = line_label.replace('.bed', '')
            line_role = 'sample' if perGroup else 'region'
            line_label = label_truncator.profile_line(line_label, line_role, group)
            if not classic_view and label_truncator.mode == 'never':
                line_label = justify_text(line_label, 15)

            plot_single(ax_profile, sub_matrix['matrix'],
                        averageType,
                        color_list[group],
                        line_label,
                        plot_type=plot_type)

        if sample_id == 0 and yAxisLabel != '':
            ax_profile.set_ylabel(yAxisLabel)
        xticks, xtickslabel = hm.getTicks(tickIdx)
        if np.ceil(max(xticks)) != float(sub_matrix['matrix'].shape[1] - 1):
            tickscale = float(sub_matrix['matrix'].shape[1] - 1) / max(xticks)
            xticks_use = [x * tickscale for x in xticks]
            ax_profile.axes.set_xticks(xticks_use)
        else:
            ax_profile.axes.set_xticks(xticks)
        ax_profile.axes.set_xticklabels(xtickslabel, rotation=label_rotation)
        ax_list.append(ax_profile)

        # align the first and last label
        # such that they don't fall off
        # the heatmap sides
        ticks = ax_profile.xaxis.get_major_ticks()
        ticks[0].label1.set_horizontalalignment('left' if classic_view else 'center')
        ticks[-1].label1.set_horizontalalignment('right' if classic_view else 'center')

    yMin, yMax = range_scaling.resolve_axis_ranges(
        [axis.get_ylim() for axis in ax_list], scale_groups, yMin, yMax)
    # It turns out that set_ylim only takes float64s
    for sample_id, subplot in enumerate(ax_list):
        localYMin = yMin[sample_id % len(yMin)]
        localYMax = yMax[sample_id % len(yMax)]
        lims = list(subplot.get_ylim())
        if localYMin is not None:
            if localYMax is not None:
                lims = (float(localYMin), float(localYMax))
            else:
                lims = (float(localYMin), lims[1])
        elif localYMax is not None:
            lims = (lims[0], float(localYMax))
        if lims[0] >= lims[1]:
            lims = (lims[0], lims[0] + 1)
        subplot.set_ylim(lims)

    for sample_id, subplot in enumerate(ax_list):
        visible = sample_id == 0 or not np.allclose(
            subplot.get_ylim(), ax_list[sample_id - 1].get_ylim())
        plt.setp(subplot.get_yticklabels(), visible=visible)

    return ax_list


def plotMatrix(hm, outFileName,
               colorMapDict=None,
               plotTitle='',
               xAxisLabel='', yAxisLabel='', regionsLabel='',
               zMin=None, zMax=None,
               yMin=None, yMax=None,
               averageType='median',
               reference_point_label=None,
               startLabel='TSS', endLabel="TES",
               heatmapHeight=25,
               heatmapWidth=7.5,
               perGroup=False, whatToShow='plot, heatmap and colorbar',
               plot_type='lines',
               linesAtTickMarks=False,
               image_format=None,
               legend_location='upper-right',
               box_around_heatmaps=True,
               label_rotation=45.0,
               dpi=200,
               interpolation_method='auto',
               classic_view=False,
               truncate_labels='always', scale_groups=None,
               scale_strands='together', scale_local='none',
               scale_min=None, scale_max=None, scale_min_sense=None,
               scale_max_sense=None, scale_min_anti=None, scale_max_anti=None):

    if colorMapDict is None:
        colorMapDict = {'colorMap': ['binary'], 'missingDataColor': 'black', 'alpha': 1.0}
    label_truncator = LabelTruncator(
        hm.matrix, truncate_labels, heatmapWidth, heatmapHeight, perGroup)
    hm.reference_point_label = hm.parameters['ref point']
    if reference_point_label is not None:
        hm.reference_point_label = [reference_point_label] * hm.matrix.get_num_samples()
    hm.startLabel = startLabel
    hm.endLabel = endLabel

    panel_count = hm.matrix.get_num_groups() if perGroup else hm.matrix.get_num_samples()
    scale_strands = range_scaling.effective_strand_mode(perGroup, scale_strands)
    heat_groups = range_scaling.panel_groups(
        hm.matrix, hm.parameters, perGroup, scale_groups, scale_strands, scale_local, 'heat')
    plot_groups = range_scaling.panel_groups(
        hm.matrix, hm.parameters, perGroup, scale_groups, scale_strands, scale_local, 'plot')
    z_specs = range_scaling.endpoint_specs(
        hm.parameters, panel_count, perGroup, zMin, zMax, scale_min, scale_max,
        scale_min_sense, scale_max_sense, scale_min_anti, scale_max_anti)
    yMin, yMax = range_scaling.endpoint_specs(
        hm.parameters, panel_count, perGroup, yMin, yMax, scale_min, scale_max,
        scale_min_sense, scale_max_sense, scale_min_anti, scale_max_anti)
    panel_values = [None] * panel_count
    automatic = range_scaling.automatic_groups(heat_groups, *z_specs)
    if automatic:
        for panel in range(panel_count):
            if heat_groups[panel] not in automatic:
                continue
            matrices = []
            other_count = hm.matrix.get_num_samples() if perGroup else hm.matrix.get_num_groups()
            for other in range(other_count):
                row, col = (panel, other) if perGroup else (other, panel)
                matrices.append(hm.matrix.get_matrix(row, col)['matrix'])
            panel_values[panel] = np.ma.concatenate(
                [np.ma.asarray(x).ravel() for x in matrices])
    zMin, zMax = range_scaling.resolve_ranges(panel_values, heat_groups, *z_specs)

    plt.rcParams['font.size'] = matplotlib.rcParams['font.size']

    showSummaryPlot = False
    showColorbar = False

    if whatToShow == 'plot and heatmap':
        showSummaryPlot = True
    elif whatToShow == 'heatmap and colorbar':
        showColorbar = True
    elif whatToShow == 'plot, heatmap and colorbar':
        showSummaryPlot = True
        showColorbar = True

    # colormap for the heatmap
    if colorMapDict['colorMap']:
        cmap = []
        for color_map in colorMapDict['colorMap']:
            copy_cmp = copy.copy(plt.get_cmap(color_map))
            cmap.append(copy_cmp)
            cmap[-1] = cmap[-1].with_extremes(bad=colorMapDict['missingDataColor'])

    if colorMapDict['colorList'] and len(colorMapDict['colorList']) > 0:
        # make a cmap for each color list given
        cmap = []
        for color_list in colorMapDict['colorList']:
            cmap.append(matplotlib.colors.LinearSegmentedColormap.from_list(
                'my_cmap', color_list.replace(' ', '').split(","), N=colorMapDict['colorNumber']))
            cmap[-1] = cmap[-1].with_extremes(bad=colorMapDict['missingDataColor'])

    if len(cmap) > 1 or range_scaling.has_distinct_scales(zMin, zMax):
        # position color bar below heatmap when more than one
        # heatmap color is given
        colorbar_position = 'below'
    else:
        colorbar_position = 'side'

    # figsize: w,h tuple in inches
    figwidth = heatmapWidth / 2.54
    figheight = heatmapHeight / 2.54
    if showSummaryPlot:
        # the summary plot ocupies a height
        # equal to the fig width
        figheight += figwidth

    numsamples = hm.matrix.get_num_samples()
    if perGroup:
        num_cols = hm.matrix.get_num_groups()
    else:
        num_cols = numsamples
    total_figwidth = figwidth * num_cols
    if showColorbar:
        if colorbar_position == 'below':
            figheight += 1 / 2.54
        else:
            total_figwidth += 1 / 2.54

    fig = plt.figure(figsize=(total_figwidth, figheight), constrained_layout=True)
    fig.suptitle(plotTitle, y=1 - (0.06 / figheight))

    grids = prepare_layout(
        hm.matrix,
        (heatmapWidth, heatmapHeight),
        showSummaryPlot,
        showColorbar,
        perGroup,
        colorbar_position,
        fig,
        classic_view=classic_view,
    )

    # colors for the profile lines in the summary plot above the heatmap
    numgroups = hm.matrix.get_num_groups()
    if colorMapDict.get('colors'):
        # user-supplied colors: one per group (or per sample when perGroup),
        # recycled with modulo if fewer colors are given than lines
        user_colors = colorMapDict['colors']
        if perGroup:
            n_lines = hm.matrix.get_num_samples()
        else:
            n_lines = numgroups
        color_list = [user_colors[i % len(user_colors)] for i in range(n_lines)]
    else:
        cmap_plot = plt.get_cmap('jet' if classic_view else 'gnuplot')
        if perGroup:
            color_list = cmap_plot(np.arange(hm.matrix.get_num_samples()) / hm.matrix.get_num_samples())
        else:
            color_list = cmap_plot(np.arange(numgroups) / numgroups)
    alpha = colorMapDict['alpha']

    # check if matrix is reference-point based using the upstream >0 value
    # and is sorted by region length. If this is
    # the case, prepare the data to plot a border at the regions end
    regions_length_in_bins = [None] * len(hm.parameters['upstream'])
    if hm.matrix.sort_using == 'region_length' and hm.matrix.sort_method != 'no':
        for idx in range(len(hm.parameters['upstream'])):
            if hm.parameters['ref point'][idx] is None:
                regions_length_in_bins[idx] = None
                continue

            _regions = hm.matrix.get_regions()
            foo = []
            for _group in _regions:
                _reg_len = []
                for ind_reg in _group:
                    if isinstance(ind_reg, dict):
                        _len = ind_reg['end'] - ind_reg['start']
                    else:
                        _len = sum([x[1] - x[0] for x in ind_reg[1]])
                    if hm.parameters['ref point'][idx] == 'TSS':
                        _reg_len.append((hm.parameters['upstream'][idx] + _len) / hm.parameters['bin size'][idx])
                    elif hm.parameters['ref point'][idx] == 'center':
                        _len *= 0.5
                        _reg_len.append((hm.parameters['upstream'][idx] + _len) / hm.parameters['bin size'][idx])
                    elif hm.parameters['ref point'][idx] == 'TES':
                        _reg_len.append((hm.parameters['upstream'][idx] - _len) / hm.parameters['bin size'][idx])
                foo.append(_reg_len)
            regions_length_in_bins[idx] = foo

    # plot the profiles on top of the heatmaps
    if showSummaryPlot:
        if perGroup:
            iterNum = numgroups
            iterNum2 = hm.matrix.get_num_samples()
        else:
            iterNum = hm.matrix.get_num_samples()
            iterNum2 = numgroups
        ax_list = addProfilePlot(
            hm, plt, fig, grids, iterNum, iterNum2, perGroup, averageType,
            plot_type, yAxisLabel, color_list, yMin, yMax,
            label_rotation, classic_view, label_truncator,
            plot_groups)

        if classic_view:
            if legend_location != 'none':
                ax_list[-1].legend(
                    loc=legend_location.replace('-', ' '), ncol=1,
                    prop=FontProperties(), frameon=False, markerscale=0.5)
        else:
            handles, labels = ax_list[0].get_legend_handles_labels()
            if legend_location in ['none', 'best']:
                legend_location = 'upper left'
            legend_location = legend_location.replace('-', ' ')
            ncol_value = int(numsamples / 2) if numsamples > 1 else numsamples
            fig.legend(
                handles, labels, loc=legend_location, bbox_to_anchor=(0.1, 0.9),
                ncol=ncol_value, frameon=False, markerscale=0.5)

    first_group = 0  # helper variable to place the title per sample/group
    for sample in range(hm.matrix.get_num_samples()):
        sample_idx = sample
        for group in range(numgroups):
            group_idx = group
            # add the respective profile to the
            # summary plot
            sub_matrix = hm.matrix.get_matrix(group, sample)
            if showSummaryPlot:
                if perGroup:
                    sample_idx = sample + 2  # plot + spacer
                else:
                    group += 2  # plot + spacer
                first_group = 1

            if perGroup:
                ax = fig.add_subplot(grids[sample_idx, group])
                # the remainder (%) is used to iterate
                # over the available color maps (cmap).
                # if the user only provided, lets say two
                # and there are 10 groups, colormaps they are reused every
                # two groups.
                cmap_idx = group_idx % len(cmap)
                zmin_idx = group_idx % len(zMin)
                zmax_idx = group_idx % len(zMax)
            else:
                ax = fig.add_subplot(grids[group, sample])
                # see above for the use of '%'
                cmap_idx = sample % len(cmap)
                zmin_idx = sample % len(zMin)
                zmax_idx = sample % len(zMax)

            if group == first_group and not showSummaryPlot and not perGroup:
                title = hm.matrix.sample_labels[sample]
                ax.set_title(label_truncator.column(title, 'sample', sample))

            if box_around_heatmaps is False:
                # Turn off the boxes around the individual heatmaps
                ax.spines['top'].set_visible(False)
                ax.spines['right'].set_visible(False)
                ax.spines['bottom'].set_visible(False)
                ax.spines['left'].set_visible(False)
            rows, cols = sub_matrix['matrix'].shape
            # if the number of rows is too large, then the 'nearest' method simply
            # drops rows. A better solution is to relate the threshold to the DPI of the image
            if interpolation_method == 'auto':
                if rows >= 1000:
                    interpolation_method = 'bilinear'
                else:
                    interpolation_method = 'nearest'

            # if np.clip is not used, then values of the matrix that exceed the zmax limit are
            # highlighted. Usually, a significant amount of pixels are equal or above the zmax and
            # the default behaviour produces images full of large highlighted dots.
            # If interpolation='nearest' is used, this has no effect
            display_matrix = np.clip(sub_matrix['matrix'], zMin[zmin_idx], zMax[zmax_idx])
            img = ax.imshow(display_matrix,
                            aspect='auto',
                            interpolation=interpolation_method,
                            origin='upper',
                            vmin=zMin[zmin_idx],
                            vmax=zMax[zmax_idx],
                            cmap=cmap[cmap_idx],
                            alpha=alpha,
                            extent=[0, cols, rows, 0])
            img.set_rasterized(True)
            # plot border at the end of the regions
            # if ordered by length
            if regions_length_in_bins[sample] is not None:
                x_lim = ax.get_xlim()
                y_lim = ax.get_ylim()

                ax.plot(regions_length_in_bins[sample][group_idx],
                        np.arange(len(regions_length_in_bins[sample][group_idx])),
                        '--', color='black', linewidth=0.5, dashes=(3, 2))
                ax.set_xlim(x_lim)
                ax.set_ylim(y_lim)

            if perGroup:
                group_label = sub_matrix['group']
                if not classic_view and label_truncator.mode != 'smart':
                    group_label = group_label.replace('.bed', '')
                group_label = label_truncator.column(group_label, 'region', group_idx)
                if not classic_view and label_truncator.mode == 'never':
                    group_label = justify_text(group_label, 15)
                ax.axes.set_xlabel(group_label)
                if sample < hm.matrix.get_num_samples() - 1:
                    ax.axes.get_xaxis().set_visible(False)
            else:
                ax.axes.get_xaxis().set_visible(False)
                ax.axes.set_xlabel(xAxisLabel)

            ax.axes.set_yticks([])
            if perGroup and group == 0:
                sample_label = sub_matrix['sample']
                sample_label = label_truncator.row(sample_label, 'sample', sample)
                if not classic_view and label_truncator.mode == 'never':
                    sample_label = justify_text(sample_label, 15)
                if classic_view:
                    ax.axes.set_ylabel(sample_label)
                else:
                    font_size = 6 if numsamples >= 6 else 8
                    ax.axes.set_ylabel(sample_label, fontsize=font_size)
            elif not perGroup and sample == 0:
                group_label = sub_matrix['group']
                if not classic_view and label_truncator.mode != 'smart':
                    group_label = group_label.replace('.bed', '')
                group_label = label_truncator.row(group_label, 'region', group_idx)
                if not classic_view and label_truncator.mode == 'never':
                    group_label = justify_text(group_label, 15)
                if classic_view:
                    ax.axes.set_ylabel(group_label)
                else:
                    font_size = 6 if group >= 6 else 8
                    ax.axes.set_ylabel(group_label, fontsize=font_size)

            # Plot vertical lines at tick marks if desired
            if linesAtTickMarks:
                xticks_heat, xtickslabel_heat = hm.getTicks(sample)
                xticks_heat = [x + 0.5 for x in xticks_heat]  # There's an offset of 0.5 compared to the profile plot
                if np.ceil(max(xticks_heat)) != float(sub_matrix['matrix'].shape[1]):
                    tickscale = float(sub_matrix['matrix'].shape[1]) / max(xticks_heat)
                    xticks_heat_use = [x * tickscale for x in xticks_heat]
                else:
                    xticks_heat_use = xticks_heat
                for x in xticks_heat_use:
                    ax.axvline(x=x, color='black', linewidth=0.5, dashes=(3, 2))

            # add labels to last block in a column
            if (perGroup and sample == numsamples - 1) or \
               (not perGroup and group_idx == numgroups - 1):

                # add xticks to the bottom heatmap (last group)
                ax.axes.get_xaxis().set_visible(True)
                xticks_heat, xtickslabel_heat = hm.getTicks(sample)
                xticks_heat = [x + 0.5 for x in xticks_heat]  # There's an offset of 0.5 compared to the profile plot
                if np.ceil(max(xticks_heat)) != float(sub_matrix['matrix'].shape[1]):
                    tickscale = float(sub_matrix['matrix'].shape[1]) / max(xticks_heat)
                    xticks_heat_use = [x * tickscale for x in xticks_heat]
                    ax.axes.set_xticks(xticks_heat_use)
                else:
                    ax.axes.set_xticks(xticks_heat)
                ax.axes.set_xticklabels(xtickslabel_heat,  rotation = label_rotation)

                # align the first and last label
                # such that they don't fall off
                # the heatmap sides
                ticks = ax.xaxis.get_major_ticks()
                ticks[0].label1.set_horizontalalignment('left' if classic_view else 'center')
                ticks[-1].label1.set_horizontalalignment('right' if classic_view else 'center')

                ax.get_xaxis().set_tick_params(
                    which='both',
                    top=False,
                    direction='out')

                if showColorbar and colorbar_position == 'below':
                    # draw a colormap per each heatmap below the last block
                    if perGroup:
                        col = group_idx
                    else:
                        col = sample
                    ax = fig.add_subplot(grids[-1, col])
                    tick_locator = ticker.MaxNLocator(nbins=3)
                    cbar = fig.colorbar(img, cax=ax, orientation='horizontal', ticks=tick_locator)
                    labels = cbar.ax.get_xticklabels()
                    ticks = cbar.ax.get_xticks()
                    if ticks[0] == 0:
                        # if the label is at the start of the colobar
                        # move it a bit inside to avoid overlapping
                        # with other labels
                        labels[0].set_horizontalalignment('left')
                    if ticks[-1] == 1:
                        # if the label is at the end of the colobar
                        # move it a bit inside to avoid overlapping
                        # with other labels
                        labels[-1].set_horizontalalignment('right')
                    # cbar.ax.set_xticklabels(labels, rotation=90)

    if showColorbar and colorbar_position != 'below':
        if showSummaryPlot:
            # we don't want to colorbar to extend
            # over the profiles and spacer top rows
            grid_start = 2
        else:
            grid_start = 0

        ax = fig.add_subplot(grids[grid_start:, -1])
        fig.colorbar(img, cax=ax)

    if box_around_heatmaps:
        fig.get_layout_engine().set(wspace=0.10, hspace=0.025, rect=(0.04, 0, 0.96, 0.85))
    else:
        #  When no box is plotted the space between heatmaps is reduced
        fig.get_layout_engine().set(wspace=0.05, hspace=0.01, rect=(0.04, 0, 0.96, 0.85))

    save_options = {'dpi': dpi, 'format': image_format}
    if classic_view:
        save_options.update(bbox_inches='tight', pad_inches=0.1)
    plt.savefig(outFileName, **save_options)
    plt.close()


def main(args=None):
    # Resample heatmap images when their display size differs from the matrix
    # resolution. Set this here rather than in matplotlib_defaults so the
    # rendering change remains scoped to plotHeatmap.
    matplotlib.rcParams["image.resample"] = True

    args = process_args(args)
    hm = heatmapper.heatmapper()
    hm.read_matrix_file(args.matrixFile, numberOfProcessors=args.numberOfProcessors)

    if args.transform != 'none' and hm.parameters.get('transform', 'none') != 'none':
        sys.stderr.write(
            "WARNING: Applying a plot transformation to a matrix already transformed by "
            "computeMatrix. This is a second transformation.\n")
    signal_transform.transform_matrix(
        hm.matrix.matrix, hm.matrix.sample_boundaries, hm.matrix.sample_labels,
        args.transform, args.transform_pseudocount, args.transform_scope,
        hm.parameters.get('sample_kinds'))

    if hm.parameters['min threshold'] is not None or hm.parameters['max threshold'] is not None:
        filterHeatmapValues(hm, hm.parameters['min threshold'], hm.parameters['max threshold'])

    if args.sortRegions == 'keep':
        args.sortRegions = 'no'  # These are the same thing
    if args.kmeans is not None:
        hm.matrix.hmcluster(args.kmeans, method='kmeans', clustering_samples=args.clusterUsingSamples)
    elif args.hclust is not None:
        print("Performing hierarchical clustering."
              "Please note that it might be very slow for large datasets.\n")
        hm.matrix.hmcluster(args.hclust, method='hierarchical', clustering_samples=args.clusterUsingSamples)

    group_len_ratio = np.diff(hm.matrix.group_boundaries) / len(hm.matrix.regions)
    if np.any(group_len_ratio < 5.0 / 1000):
        problem = np.flatnonzero(group_len_ratio < 5.0 / 1000)
        sys.stderr.write(f"WARNING: Group '{hm.matrix.group_labels[problem[0]]}' is too small for plotting, you might want to remove it. "
                         "There will likely be an error message from matplotlib regarding this "
                         "below.\n")

    if args.regionsLabel:
        set_plot_region_labels(hm.matrix, args.regionsLabel)

    if args.samplesLabel and len(args.samplesLabel):
        try:
            labels = range_scaling.expand_sample_labels(
                hm.parameters, args.samplesLabel, hm.matrix.get_num_samples())
            hm.matrix.set_sample_labels(labels)
        except range_scaling.RangeScalingError as error:
            raise SystemExit(f"ERROR: {error}") from error

    if args.ggplot:
        plt.style.use('ggplot')

    if args.sortRegions != 'no':
        sortUsingSamples = []
        if args.sortUsingSamples is not None:
            for i in args.sortUsingSamples:
                if (i > 0 and i <= hm.matrix.get_num_samples()):
                    sortUsingSamples.append(i - 1)
                else:
                    sys.exit(f"The value {args.sortUsingSamples} for --sortSamples is not valid. Only values from 1 to {hm.matrix.get_num_samples()} are allowed.")
            print('Samples used for ordering within each group: ', sortUsingSamples)

        hm.matrix.sort_groups(sort_using=args.sortUsing,
                              sort_method=args.sortRegions,
                              sample_list=sortUsingSamples)

    if args.silhouette:
        if args.kmeans is not None:
            hm.matrix.computeSilhouette(args.kmeans)
        elif args.hclust is not None:
            hm.matrix.computeSilhouette(args.hclust)

    if args.outFileNameMatrix:
        hm.save_matrix(args.outFileNameMatrix)

    if args.outFileSortedRegions:
        with open(args.outFileSortedRegions, "w") as fh:
            hm.save_BED(fh)

    if args.classic_view:
        label_rotation = args.label_rotation
    elif not args.label_rotation:
        label_rotation = 45.0
    else:
        label_rotation = args.label_rotation

    colormap_dict = {'colorMap': args.colorMap,
                     'colorList': args.colorList,
                     'colorNumber': args.colorNumber,
                     'missingDataColor': args.missingDataColor,
                     'alpha': args.alpha,
                     'colors': args.colors}

    try:
        plotMatrix(hm,
                   args.outFileName,
                   colormap_dict, args.plotTitle,
                   args.xAxisLabel, args.yAxisLabel, args.regionsLabel,
                   args.zMin, args.zMax,
                   args.yMin, args.yMax,
                   args.averageTypeSummaryPlot,
                   args.refPointLabel,
                   args.startLabel,
                   args.endLabel,
                   args.heatmapHeight,
                   args.heatmapWidth,
                   args.perGroup,
                   args.whatToShow,
                   linesAtTickMarks=args.linesAtTickMarks,
                   plot_type=args.plotType,
                   image_format=args.plotFileFormat,
                   legend_location=args.legendLocation,
                   box_around_heatmaps=args.boxAroundHeatmaps,
                   label_rotation=label_rotation,
                   dpi=args.dpi,
                   interpolation_method=args.interpolationMethod,
                   classic_view=args.classic_view,
                   truncate_labels=args.truncate_labels,
                   scale_groups=args.scaleGroups,
                   scale_strands=args.scaleStrands,
                   scale_local=args.scaleLocal,
                   scale_min=args.scaleMin,
                   scale_max=args.scaleMax,
                   scale_min_sense=args.scaleMinSense,
                   scale_max_sense=args.scaleMaxSense,
                   scale_min_anti=args.scaleMinAnti,
                   scale_max_anti=args.scaleMaxAnti)
    except (range_scaling.RangeScalingError, argparse.ArgumentTypeError) as error:
        raise SystemExit(f"ERROR: {error}") from error
