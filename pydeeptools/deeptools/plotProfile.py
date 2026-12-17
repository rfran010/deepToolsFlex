import argparse
import sys
import warnings
from math import ceil

import matplotlib.pyplot as plt
import numpy as np
from matplotlib import colors as pltcolors
from matplotlib import gridspec
from matplotlib.font_manager import FontProperties
from matplotlib.lines import Line2D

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
from deeptools.heatmapper_utilities import getProfileTicks, justify_text, plot_single
from deeptools.label_utils import LabelTruncator, set_plot_region_labels

debug = 0
plt.ioff()

STRAND_STYLES = {'sense': '-', 'antisense': '--'}


def strand_overlay_samples(matrix, parameters):
    """Return display groups, parent labels and kinds in matrix column order."""
    parents = parameters.get('sample_parent_indices') or []
    kinds = parameters.get('sample_kinds') or []
    if len(parents) != matrix.get_num_samples() or len(kinds) != len(parents):
        raise range_scaling.RangeScalingError(
            '--overlayStrands requires sample_parent_indices and sample_kinds for every matrix sample.')
    groups = {}
    for index, (parent, kind) in enumerate(zip(parents, kinds)):
        if kind in STRAND_STYLES:
            if not isinstance(parent, int) or isinstance(parent, bool) or parent < 0:
                raise range_scaling.RangeScalingError(
                    f'--overlayStrands found an invalid parent index for sample {index + 1}.')
            members = groups.setdefault(('parent', parent), {})
            if kind in members:
                raise range_scaling.RangeScalingError(
                    f'--overlayStrands found multiple {kind} columns for parent {parent}.')
            members[kind] = index
        elif kind in ('unstranded', 'combined'):
            groups[('sample', index)] = {kind: index}
        else:
            raise range_scaling.RangeScalingError(
                f'--overlayStrands found an unknown sample kind at sample {index + 1}: {kind!r}.')
    if not any(len(members) == 2 for members in groups.values()):
        raise range_scaling.RangeScalingError('--overlayStrands found no complete sense/antisense pairs.')

    columns, labels = [], []
    for members in groups.values():
        indices = sorted(members.values())
        columns.append(indices)
        stems = [matrix.sample_labels[i].removesuffix(f'_{kinds[i]}')
                 if kinds[i] in STRAND_STYLES else matrix.sample_labels[i] for i in indices]
        labels.append(' / '.join(dict.fromkeys(stems)))
    return columns, labels, kinds


def parse_arguments(args=None):
    parser = argparse.ArgumentParser(
        parents=[parserCommon.heatmapperMatrixArgs(),
                 parserCommon.heatmapperOutputArgs(mode='profile'),
                 parserCommon.heatmapperOptionalArgs(mode='profile')],
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
        description='This tool creates a profile plot for '
        'scores over sets of genomic regions. '
        'Typically, these regions are genes, but '
        'any other regions defined in BED '
        ' will work. A matrix generated '
        'by computeMatrix is required.',
        epilog='An example usage is: plotProfile -m matrix.gz',
        add_help=False,
        usage='plotProfile -m matrix.gz\n'
        'help: plotProfile -h / plotProfile --help')

    parser.add_argument('--classic-view', '--classicView', action='store_true',
                        help='Use the deepTools 3.5.6 plotProfile rendering style while retaining current matrix compatibility.')
    parser.add_argument('--truncate-labels', '--truncateLabels', choices=['always', 'never', 'auto', 'smart'], default='always',
                        help='Truncate sample and region labels after retaining 16 characters per 4 cm; smart extracts shared file structure.')
    parser.add_argument('--overlayStrands', '--overlay-strands', action='store_true',
                        help='Draw sense and antisense curves together for each biological sample (lines, se, or std).')
    add_config_arguments(parser)
    return parser


def process_args(args=None):
    parser = parse_arguments()
    args = parse_tool_args(parser, args, "plotProfile")

    # Ensure that yMin/yMax are there and a list
    try:
        assert args.yMin is not None
    except Exception:
        args.yMin = [None]
    try:
        assert args.yMax is not None
    except Exception:
        args.yMax = [None]

    # Sometimes Galaxy sends --yMax '' and --yMin ''
    if args.yMin == ['']:
        args.yMin = [None]
    if args.yMax == ['']:
        args.yMax = [None]

    if args.plotHeight < 0.5:
        args.plotHeight = 0.5
    elif args.plotHeight > 100:
        args.plotHeight = 100

    if not args.label_rotation and not args.classic_view:
        args.label_rotation=45.0
    else:
        args.label_rotation= args.label_rotation

    if args.ggplot:
        plt.style.use('ggplot')

    return args

class Profile:

    def __init__(self, hm, out_file_name,
                 plot_title='', y_axis_label='',
                 y_min=None, y_max=None,
                 averagetype='median',
                 reference_point_label=None,
                 start_label='TSS', end_label='TES',
                 plot_height=7,
                 plot_width=7,
                 per_group=False,
                 plot_type='lines',
                 image_format=None,
                 color_list=None,
                 legend_location='upper-right',
                 plots_per_row=8,
                 label_rotation=45,
                 dpi=200, classic_view=False, truncate_labels='always',
                 scale_groups=None, scale_strands='together', scale_local='none',
                 scale_min=None, scale_max=None, scale_min_sense=None,
                 scale_max_sense=None, scale_min_anti=None, scale_max_anti=None,
                 overlay_strands=False):
        """
        Using the hm matrix, makes a line plot
        either per group or per sample
        using the specified parameters.

        Args:
            hm: heatmapper object
            out_file_name: string
            plot_title: string
            y_axis_label: list
            y_min: list
            y_max: list
            averagetype: mean, sum, median
            reference_point_label: string
            start_label: string
            end_label: string
            plot_height: in cm
            plot_width: in cm
            per_group: bool
            plot_type: string
            image_format: string
            color_list: list
            legend_location:
            plots_per_row: int
            label_rotation: float

        Returns:

        """
        self.hm = hm
        self.out_file_name = out_file_name
        self.plot_title = plot_title
        self.y_axis_label = y_axis_label
        self.y_min = y_min
        self.y_max = y_max
        self.averagetype = averagetype
        self.reference_point_label = reference_point_label
        self.start_label = start_label
        self.end_label = end_label
        self.plot_height = plot_height
        self.plot_width = plot_width
        self.per_group = per_group
        self.plot_type = plot_type
        self.image_format = image_format
        self.color_list = color_list
        self.legend_location = legend_location
        self.plots_per_row = plots_per_row
        self.label_rotation = label_rotation
        self.dpi = dpi
        self.classic_view = classic_view
        self.truncate_labels = truncate_labels
        self.scale_groups = scale_groups
        if overlay_strands and scale_strands == 'separate':
            warnings.warn('--scaleStrands separate is ignored with --overlayStrands because curves share a y-axis.',
                          UserWarning, stacklevel=2)
            scale_strands = 'together'
        self.scale_strands = range_scaling.effective_strand_mode(per_group, scale_strands)
        self.scale_local = scale_local
        self.scale_min = scale_min
        self.scale_max = scale_max
        self.scale_min_sense = scale_min_sense
        self.scale_max_sense = scale_max_sense
        self.scale_min_anti = scale_min_anti
        self.scale_max_anti = scale_max_anti
        self.overlay_strands = overlay_strands
        self.sample_columns = [[i] for i in range(hm.matrix.get_num_samples())]
        self.display_sample_labels = hm.matrix.sample_labels
        if overlay_strands:
            if plot_type not in ('lines', 'se', 'std'):
                raise range_scaling.RangeScalingError('--overlayStrands supports --plotType lines, se, and std.')
            if any(value is not None for value in (
                    scale_min_sense, scale_max_sense, scale_min_anti, scale_max_anti)):
                raise range_scaling.RangeScalingError(
                    '--overlayStrands uses a shared y-axis. Use shared bounds instead of sense/anti endpoints.')
            self.sample_columns, self.display_sample_labels, self.sample_kinds = strand_overlay_samples(
                hm.matrix, hm.parameters)
            self.validate_overlay_coordinates()
        self.label_truncator = LabelTruncator(
            hm.matrix, truncate_labels, plot_width, plot_height, per_group, self.display_sample_labels)

        # Honor reference point labels from computeMatrix
        if reference_point_label is None:
            self.reference_point_label = hm.parameters['ref point']

        # decide how many plots are needed
        if self.per_group:
            self.numplots = self.hm.matrix.get_num_groups()
            self.numlines = len(self.sample_columns)
        else:
            self.numplots = len(self.sample_columns)
            self.numlines = self.hm.matrix.get_num_groups()

        if self.numplots > self.plots_per_row:
            rows = np.ceil(self.numplots / float(self.plots_per_row)).astype(int)
            cols = self.plots_per_row
        else:
            rows = 1
            cols = self.numplots
        self.grids = gridspec.GridSpec(rows, cols)

        self.font_p = FontProperties()
        self.font_p.set_size('small')

        # convert cm values to inches
        plot_height_inches = rows * self.cm2inch(self.plot_height)[0]
        self.fig = plt.figure(figsize=self.cm2inch(cols * self.plot_width, rows * self.plot_height))
        self.fig.suptitle(self.plot_title, y=(1 - (0.06 / plot_height_inches)))

        # Ensure that the labels are vectors
        nSamples = len(self.hm.matrix.sample_labels)
        if not isinstance(self.reference_point_label, list):
            self.reference_point_label = [self.reference_point_label] * nSamples
        if not isinstance(self.start_label, list):
            self.start_label = [self.start_label] * nSamples
        if not isinstance(self.end_label, list):
            self.end_label = [self.end_label] * nSamples

    def scale_group_keys(self, component):
        if self.overlay_strands and not self.per_group:
            groups = self.scale_groups or ['global']
            if isinstance(groups, str):
                groups = [groups]
            if self.scale_local in (component, 'all') or [g.lower() for g in groups] == ['local']:
                return list(range(self.numplots))
            if [g.lower() for g in groups] == ['global']:
                return ['global'] * self.numplots
            if len(groups) == self.numplots:
                return groups
            if len(groups) == self.hm.matrix.get_num_samples():
                collapsed = [{groups[i] for i in columns} for columns in self.sample_columns]
                if all(len(group) == 1 for group in collapsed):
                    return [group.pop() for group in collapsed]
            raise range_scaling.RangeScalingError(
                f'--overlayStrands requires {self.numplots} --scaleGroups values, '
                'or matching group names for both children of each parent.')
        return range_scaling.panel_groups(
            self.hm.matrix, self.hm.parameters, self.per_group,
            self.scale_groups, self.scale_strands, self.scale_local, component)

    def ranges(self, component, values=None, axis_limits=None, percentiles=(1.0, 98.0),
               groups=None, specs=None):
        groups = groups or self.scale_group_keys(component)
        specs = specs or range_scaling.endpoint_specs(
            {} if self.overlay_strands else self.hm.parameters, self.numplots, self.per_group,
            self.y_min, self.y_max, self.scale_min, self.scale_max,
            self.scale_min_sense, self.scale_max_sense,
            self.scale_min_anti, self.scale_max_anti)
        if axis_limits is not None:
            return range_scaling.resolve_axis_ranges(axis_limits, groups, *specs)
        return range_scaling.resolve_ranges(values, groups, *specs, *percentiles)

    def validate_overlay_coordinates(self):
        matrix = self.hm.matrix
        n_samples = matrix.get_num_samples()
        grids = [(width,) for width in np.diff(matrix.sample_boundaries)]
        for field in ('upstream', 'downstream', 'bin size', 'body', 'ref point', 'unscaled 5 prime', 'unscaled 3 prime'):
            values = self.hm.parameters.get(field)
            if isinstance(values, (list, tuple, np.ndarray)):
                if len(values) != n_samples:
                    raise range_scaling.RangeScalingError(
                        f'--overlayStrands requires {field!r} metadata for every matrix sample.')
                grids = [(*grid, value) for grid, value in zip(grids, values)]
        panels = [range(n_samples)] if self.per_group else self.sample_columns
        for columns in panels:
            if any(grids[index] != grids[columns[0]] for index in columns):
                raise range_scaling.RangeScalingError(
                    '--overlayStrands cannot share an x-axis for samples with different coordinates: '
                    + ', '.join(matrix.sample_labels[index] for index in columns))

    def matrix_panel_values(self, groups, specs):
        """Collect values only for panels needed by automatic ranges."""
        needed = range_scaling.automatic_groups(groups, *specs)
        panel_values = [None] * self.numplots
        for plot in range(self.numplots):
            if groups[plot] not in needed:
                continue
            chunks = []
            for data_idx in range(self.numlines):
                row, col = ((plot, data_idx) if self.per_group else (data_idx, plot))
                chunks.append(self.hm.matrix.get_matrix(row, col)['matrix'])
            panel_values[plot] = np.ma.concatenate(
                [np.ma.asarray(x).ravel() for x in chunks])
        return panel_values

    def format_title(self, label, index):
        role = 'region' if self.per_group else 'sample'
        if not self.classic_view and self.truncate_labels != 'smart':
            label = str(label).replace('.bed', '').replace('.bw', '')
        label = self.label_truncator.column(label, role, index)
        if not self.classic_view and self.truncate_labels == 'never' and role == 'sample':
            label = justify_text(label, 20)
        return label

    def format_line_label(self, label, index):
        return self.label_truncator.profile_line(label, index, classic_view=self.classic_view)

    def getTicks(self, idx):
        """
        This is essentially a wrapper around getProfileTicks to accomdate the fact that each column has its own ticks.
        """
        xticks, xtickslabel = getProfileTicks(self.hm, self.reference_point_label[idx], self.start_label[idx], self.end_label[idx], idx)
        return xticks, xtickslabel

    @staticmethod
    def cm2inch(*tupl):
        inch = 2.54
        if isinstance(tupl[0], tuple):
            return tuple(i / inch for i in tupl[0])
        else:
            return tuple(i / inch for i in tupl)

    def plot_hexbin(self):
        from matplotlib import cm
        cmap = cm.coolwarm
        cmap.set_bad('black')

        specs = range_scaling.endpoint_specs(
            self.hm.parameters, self.numplots, self.per_group,
            self.y_min, self.y_max, self.scale_min, self.scale_max,
            self.scale_min_sense, self.scale_max_sense,
            self.scale_min_anti, self.scale_max_anti)
        groups = self.scale_group_keys('plot')
        panel_values = self.matrix_panel_values(groups, specs)
        self.y_min, self.y_max = self.ranges(
            'plot', axis_limits=[
                range_scaling.natural_limits(x) if x is not None else (None, None)
                for x in panel_values], groups=groups, specs=specs)

        for plot in range(self.numplots):
            col = plot % self.plots_per_row
            row = int(plot / float(self.plots_per_row))
            localYMin = self.y_min[plot]
            localYMax = self.y_max[plot]

            # split the ax to make room for the colorbar and for each of the
            # groups
            sub_grid = gridspec.GridSpecFromSubplotSpec(self.numlines, 2, subplot_spec=self.grids[row, col],
                                                        width_ratios=[0.92, 0.08], wspace=0.05, hspace=0.1)

            ax = self.fig.add_subplot(sub_grid[0, 0])

            ax.tick_params(
                axis='y',
                which='both',
                left=False,
                right=False,
                labelleft=True)

            if self.per_group:
                title = self.format_title(self.hm.matrix.group_labels[plot], plot)
            else:
                title = self.format_title(self.hm.matrix.sample_labels[plot], plot)

            vmin = np.inf
            vmax = -np.inf
            for data_idx in range(self.numlines):
                # get the max and min
                if self.per_group:
                    _row, _col = plot, data_idx
                else:
                    _row, _col = data_idx, plot

                sub_matrix = self.hm.matrix.get_matrix(_row, _col)
                ma = sub_matrix['matrix']
                x_values = np.tile(np.arange(ma.shape[1]), (ma.shape[0], 1))
                img = ax.hexbin(x_values.flatten(), ma.flatten(), cmap=cmap, mincnt=1)
                _vmin, _vmax = img.get_clim()
                vmin = min(vmin, _vmin)
                vmax = max(vmax, _vmax)

            self.fig.delaxes(ax)

            # iterate again after having computed the vmin and vmax
            ax_list = []
            for data_idx in range(self.numlines)[::-1]:
                ax = self.fig.add_subplot(sub_grid[data_idx, 0])
                if data_idx == 0:
                    ax.set_title(title)
                if data_idx != self.numlines - 1:
                    plt.setp(ax.get_xticklabels(), visible=False)

                if self.per_group:
                    _row, _col = plot, data_idx
                else:
                    _row, _col = data_idx, plot

                sub_matrix = self.hm.matrix.get_matrix(_row, _col)

                if self.per_group:
                    label = sub_matrix['sample']
                else:
                    label = sub_matrix['group']
                label = self.format_line_label(label, data_idx)

                ma = sub_matrix['matrix']
                try:
                    # matplotlib 2.0
                    ax.set_facecolor('black')
                except Exception:
                    # matplotlib <2.0
                    ax.set_axis_bgcolor('black')
                x_values = np.tile(np.arange(ma.shape[1]), (ma.shape[0], 1))
                img = ax.hexbin(x_values.flatten(), ma.flatten(), cmap=cmap, mincnt=1, vmin=vmin, vmax=vmax)

                if plot == 0:
                    ax.axes.set_ylabel(label)

                ax_list.append(ax)

                lims = ax.get_ylim()
                if localYMin is not None:
                    lims = (localYMin, lims[1])
                if localYMax is not None:
                    lims = (lims[0], localYMax)
                if lims[0] >= lims[1]:
                    lims = (lims[0], lims[0] + 1)
                ax.set_ylim(lims)

            xticks, xtickslabel = self.getTicks(plot)
            if np.ceil(max(xticks)) != float(ma.shape[1] - 1):
                tickscale = float(sub_matrix['matrix'].shape[1]) / max(xticks)
                xticks_use = [x * tickscale for x in xticks]
                ax_list[0].axes.set_xticks(xticks_use)
            else:
                ax_list[0].axes.set_xticks(xticks)
            ax_list[0].axes.set_xticklabels(xtickslabel, rotation=self.label_rotation)
            # align the first and last label
            # such that they don't fall off
            # the heatmap sides
            ticks = ax_list[-1].xaxis.get_major_ticks()
            ticks[0].label1.set_horizontalalignment('left')
            ticks[-1].label1.set_horizontalalignment('right')

            cax = self.fig.add_subplot(sub_grid[:, 1])
            self.fig.colorbar(img, cax=cax)

        plt.subplots_adjust(wspace=0.05, hspace=0.3)
        plt.tight_layout()
        plt.savefig(self.out_file_name, dpi=self.dpi, format=self.image_format)
        plt.close()


    def plot_heatmap(self):
        cmap = ['RdYlBu_r']
        if self.color_list is not None:  # check the length to be equal to the numebr of plots otherwise multiply it!
            cmap = self.color_list
        if len(cmap) < self.numplots:
            cmap = (cmap * ceil(self.numplots / len(cmap)))[:self.numplots]
        specs = range_scaling.endpoint_specs(
            self.hm.parameters, self.numplots, self.per_group,
            self.y_min, self.y_max, self.scale_min, self.scale_max,
            self.scale_min_sense, self.scale_max_sense,
            self.scale_min_anti, self.scale_max_anti)
        groups = self.scale_group_keys('heat')
        panel_values = self.matrix_panel_values(groups, specs)
        self.y_min, self.y_max = self.ranges(
            'heat', values=panel_values, groups=groups, specs=specs)

        ax_list = []
        # turn off y ticks
        for plot in range(self.numplots):
            labels = []
            col = plot % self.plots_per_row
            row = int(plot / float(self.plots_per_row))
            localYMin = self.y_min[plot]
            localYMax = self.y_max[plot]

            # split the ax to make room for the colorbar
            sub_grid = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=self.grids[row, col],
                                                        width_ratios=[0.92, 0.08], wspace=0.05)

            ax = self.fig.add_subplot(sub_grid[0])
            cax = self.fig.add_subplot(sub_grid[1])

            ax.tick_params(
                axis='y',
                which='both',
                left=False,
                right=False,
                labelleft=True)

            if self.per_group:
                title = self.format_title(self.hm.matrix.group_labels[plot], plot)
                tickIdx = plot % self.hm.matrix.get_num_samples()
            else:
                title = self.format_title(self.hm.matrix.sample_labels[plot], plot)
                tickIdx = plot
            ax.set_title(title)
            mat = []  # when drawing a heatmap (in contrast to drawing lines)
            for data_idx in range(self.numlines):
                if self.per_group:
                    row, col = plot, data_idx
                else:
                    row, col = data_idx, plot
                sub_matrix = self.hm.matrix.get_matrix(row, col)

                if self.per_group:
                    label = sub_matrix['sample']
                else:
                    label = sub_matrix['group']
                label = self.format_line_label(label, data_idx)
                labels.append(label)
                mat.append(np.ma.__getattribute__(self.averagetype)(sub_matrix['matrix'], axis=0))
            img = ax.imshow(np.vstack(mat), interpolation='nearest',
                            cmap=cmap[plot], aspect='auto', vmin=localYMin, vmax=localYMax)
            self.fig.colorbar(img, cax=cax)

            totalWidth = np.vstack(mat).shape[1]
            xticks, xtickslabel = self.getTicks(tickIdx)
            if np.ceil(max(xticks)) != float(totalWidth - 1):
                tickscale = float(totalWidth) / max(xticks)
                xticks_use = [x * tickscale for x in xticks]
                ax.axes.set_xticks(xticks_use)
            else:
                ax.axes.set_xticks(xticks)
            ax.axes.set_xticklabels(xtickslabel, rotation=self.label_rotation)
            # align the first and last label
            # such that they don't fall off
            # the heatmap sides
            ticks = ax.xaxis.get_major_ticks()
            ticks[0].label1.set_horizontalalignment('left')
            ticks[-1].label1.set_horizontalalignment('right')

            # add labels as y ticks labels
            ymin, ymax = ax.axes.get_ylim()
            pos, distance = np.linspace(ymin, ymax, len(labels), retstep=True, endpoint=False)
            d_half = float(distance) / 2
            yticks = [x + d_half for x in pos]

            # TODO: make rotation a parameter
            # ax.axes.set_yticklabels(labels[::-1], rotation='vertical')
            if plot == 0:
                ax.axes.set_yticks(yticks)
                ax.axes.set_yticklabels(labels[::-1])
            else:
                ax.axes.set_yticklabels([])
            # matplotlib 3.1.1 (and likely some earlier versions) will change the ylim if you change the tick locations!
            ax.axes.set_ylim([ymin, ymax])

            ax_list.append(ax)

        plt.subplots_adjust(wspace=0.05, hspace=0.3)
        plt.tight_layout()
        plt.savefig(self.out_file_name, dpi=self.dpi, format=self.image_format)
        plt.close()

    def plot_profile(self):
        scale_groups = self.scale_group_keys('plot') if self.overlay_strands else None
        if self.y_min is None:
            self.y_min = [None]
        if self.y_max is None:
            self.y_max = [None]

        color_by_series = self.overlay_strands or self.numlines > 1
        color_count = self.numlines if color_by_series else self.numplots
        if not self.color_list:
            cmap_plot = plt.get_cmap('jet' if self.classic_view else 'gnuplot')
            if color_by_series:
                # kmeans, so we need to color by cluster
                self.color_list = cmap_plot(np.arange(self.numlines, dtype=float) / float(self.numlines))
            else:
                plot_colors = cmap_plot(np.arange(self.numplots, dtype=float) / float(self.numplots))
                if self.classic_view:
                    self.color_list = plot_colors
                else:
                    self.color_list = np.tile(plot_colors[0], self.numplots).reshape(self.numplots, 4)
        if len(self.color_list) < color_count:
            sys.exit("\nThe given list of colors is too small, "
                     f"at least {color_count} colors are needed\n")
        for color in self.color_list:
            if not pltcolors.is_color_like(color):
                sys.exit(f"\nThe color name {color} is not valid. Check "
                         "the name or try with a html hex string "
                         "for example #eeff22")
        first = True
        ax_list = []
        for plot in range(self.numplots):
            col = plot % self.plots_per_row
            row = int(plot / float(self.plots_per_row))
            ax = self.fig.add_subplot(self.grids[row, col])

            if self.per_group:
                title = self.format_title(self.hm.matrix.group_labels[plot], plot)
                tickIdx = plot % self.hm.matrix.get_num_samples()
            else:
                title = self.format_title(self.display_sample_labels[plot], plot)
                tickIdx = self.sample_columns[plot][0]

            ax.set_title(title)
            overlay_handles = []
            for data_idx in range(self.numlines):
                row_index = plot if self.per_group else data_idx
                columns = self.sample_columns[data_idx if self.per_group else plot]
                name = self.display_sample_labels[data_idx] if self.per_group else self.hm.matrix.group_labels[data_idx]
                label = self.format_line_label(name, data_idx)
                coloridx = data_idx if color_by_series else plot
                color = self.color_list[coloridx]
                for column in columns:
                    sub_matrix = self.hm.matrix.get_matrix(row_index, column)
                    style = {}
                    if self.overlay_strands:
                        style = {'linestyle': STRAND_STYLES.get(self.sample_kinds[column], '-'),
                                 'band_alpha': 0.12}
                    plot_single(ax, sub_matrix['matrix'], self.averagetype, color,
                                label, plot_type=self.plot_type,
                                classic_view=self.classic_view, **style)
                if self.overlay_strands:
                    overlay_handles.append(Line2D([], [], color=pltcolors.to_rgba(color), label=label))
            totalWidth = sub_matrix['matrix'].shape[1]
            xticks, xtickslabel = self.getTicks(tickIdx)
            if np.ceil(max(xticks)) != float(totalWidth - 1):
                tickscale = float(totalWidth) / max(xticks)
                xticks_use = [x * tickscale for x in xticks]
                ax.axes.set_xticks(xticks_use)
            else:
                ax.axes.set_xticks(xticks)
            ax.axes.set_xticklabels(xtickslabel, rotation=self.label_rotation)
            # align the first and last label
            # such that they don't fall off
            # the heatmap sides
            ticks = ax.xaxis.get_major_ticks()
            ticks[0].label1.set_horizontalalignment('left')
            ticks[-1].label1.set_horizontalalignment('right')

            handles, labels = ax.get_legend_handles_labels()

            if first and self.y_axis_label != '':
                ax.set_ylabel(self.y_axis_label)
            if first and (self.plot_type not in ['heatmap', 'overlapped_lines']) and (len(self.y_min) == 1) and (len(self.y_max) == 1):
                if self.classic_view and not self.overlay_strands:
                    ax.legend(loc=self.legend_location.replace('-', ' '), ncol=1,
                              frameon=False, prop=self.font_p, markerscale=.5)
                first = False
            ax_list.append(ax)

        if self.overlay_strands and self.legend_location != 'none':
            strand_handles = [Line2D([], [], color='black', linestyle=style, label=kind.capitalize())
                              for kind, style in STRAND_STYLES.items()]
            ax_list[-1].legend(handles=overlay_handles + strand_handles,
                               loc=self.legend_location.replace('-', ' '), frameon=False,
                               prop=self.font_p)
        elif not self.classic_view and not self.overlay_strands:
            ax_list[-1].legend(handles, labels, loc=self.legend_location.replace('-', ' '),
                               bbox_to_anchor=(0.5, -0.18), ncol=1, frameon=False, prop={'size': 7})


        self.y_min, self.y_max = self.ranges(
            'plot', axis_limits=[axis.get_ylim() for axis in ax_list], groups=scale_groups)
        # It turns out that set_ylim only takes float64s
        for sample_id, subplot in enumerate(ax_list):
            localYMin = self.y_min[sample_id % len(self.y_min)]
            localYMax = self.y_max[sample_id % len(self.y_max)]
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
            if self.overlay_strands and lims[0] < 0 < lims[1]:
                subplot.axhline(0, color='0.6', linewidth=0.6, zorder=0)

        for sample_id, subplot in enumerate(ax_list):
            first_column = sample_id % self.plots_per_row == 0
            same_as_previous = sample_id > 0 and np.allclose(
                subplot.get_ylim(), ax_list[sample_id - 1].get_ylim())
            plt.setp(subplot.get_yticklabels(),
                     visible=first_column or not same_as_previous)

        if self.classic_view:
            plt.subplots_adjust(wspace=0.05, hspace=0.3)
        else:
            plt.subplots_adjust(wspace=0.2, hspace=0.6)
        plt.tight_layout()
        save_options = {} if self.classic_view else {'bbox_inches': 'tight', 'pad_inches': 0.1}
        plt.savefig(self.out_file_name, dpi=self.dpi, format=self.image_format, **save_options)
        plt.close()

def main(args=None):
    args = process_args(args)
    hm = heatmapper.heatmapper()
    hm.read_matrix_file(args.matrixFile, numberOfProcessors=args.numberOfProcessors)

    if args.transform != 'none' and hm.parameters.get('transform', 'none') != 'none':
        sys.stderr.write(
            "WARNING: Applying a plot transformation to a matrix already transformed by "
            "computeMatrix. This is a second transformation.\n")
    transform_scope = signal_transform.resolve_scope(args.transform_scope, args.scaleGroups)
    transform_groups = None
    if args.transform != 'none' and transform_scope == 'scaleGroups':
        transform_groups = range_scaling.panel_groups(
            hm.matrix, hm.parameters, args.perGroup, args.scaleGroups,
            args.scaleStrands, None, 'transform')
    signal_transform.transform_matrix(
        hm.matrix.matrix, hm.matrix.sample_boundaries, hm.matrix.sample_labels,
        args.transform, args.transform_pseudocount, transform_scope,
        hm.parameters.get('sample_kinds'), absolutely_not=args.absolutely_not,
        no_negation=args.no_negation, scale_groups=transform_groups,
        region_boundaries=hm.matrix.group_boundaries if transform_groups is not None and args.perGroup else None)

    if not hm.parameters.get('thresholds applied') and (
            hm.parameters['min threshold'] is not None or hm.parameters['max threshold'] is not None):
        filterHeatmapValues(hm, hm.parameters['min threshold'], hm.parameters['max threshold'])

    if args.kmeans is not None:
        hm.matrix.hmcluster(args.kmeans, method='kmeans', clustering_samples=args.clusterUsingSamples)
    else:
        if args.hclust is not None:
            print("Performing hierarchical clustering."
                  "Please note that it might be very slow for large datasets.\n")
            hm.matrix.hmcluster(args.hclust, method='hierarchical', clustering_samples=args.clusterUsingSamples)

    group_len_ratio = np.diff(hm.matrix.group_boundaries) / float(len(hm.matrix.regions))
    if np.any(group_len_ratio < 5.0 / 1000):
        problem = np.flatnonzero(group_len_ratio < 5.0 / 1000)
        sys.stderr.write(f"WARNING: Group '{hm.matrix.group_labels[problem[0]]}' is too small for plotting, you might want to remove it. \n")

    if args.regionsLabel:
        set_plot_region_labels(hm.matrix, args.regionsLabel)

    if args.samplesLabel and len(args.samplesLabel):
        try:
            labels = range_scaling.expand_sample_labels(
                hm.parameters, args.samplesLabel, hm.matrix.get_num_samples())
            hm.matrix.set_sample_labels(labels)
        except range_scaling.RangeScalingError as error:
            raise SystemExit(f"ERROR: {error}") from error

    try:
        prof = Profile(
                   hm, args.outFileName,
                   plot_title=args.plotTitle,
                   y_axis_label=args.yAxisLabel,
                   y_min=args.yMin, y_max=args.yMax,
                   averagetype=args.averageType,
                   reference_point_label=args.refPointLabel,
                   start_label=args.startLabel,
                   end_label=args.endLabel,
                   plot_height=args.plotHeight,
                   plot_width=args.plotWidth,
                   per_group=args.perGroup,
                   plot_type=args.plotType,
                   image_format=args.plotFileFormat,
                   color_list=args.colors,
                   legend_location=args.legendLocation,
                   plots_per_row=args.numPlotsPerRow,
                   label_rotation=args.label_rotation,
                   dpi=args.dpi,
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
                   scale_max_anti=args.scaleMaxAnti,
                   overlay_strands=args.overlayStrands)

        if args.outFileNameData:
            hm.save_tabulated_values(args.outFileNameData, reference_point_label=args.refPointLabel,
                                     start_label=args.startLabel,
                                     end_label=args.endLabel,
                                     averagetype=args.averageType)

        if args.outFileSortedRegions:
            with open(args.outFileSortedRegions, "w") as fh:
                hm.save_BED(fh)

        if args.plotType == 'heatmap':
            prof.plot_heatmap()
        elif args.plotType == 'overlapped_lines':
            prof.plot_hexbin()
        else:
            prof.plot_profile()
    except (range_scaling.RangeScalingError, argparse.ArgumentTypeError) as error:
        raise SystemExit(f"ERROR: {error}") from error
