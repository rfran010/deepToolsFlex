import argparse
import glob
import os
import re
import signal
import sys
from importlib.metadata import version
from itertools import zip_longest

from deeptools import parserCommon, range_scaling, signal_transform
from deeptools.config import add_config_arguments, parse_tool_args
from deeptools.hp import r_computematrix
from deeptools.parserCommon import existingFile, numberOfProcessors, writableFile


def parse_arguments(args=None):
    parser = argparse.ArgumentParser(
        formatter_class=argparse.RawDescriptionHelpFormatter,
        description="""

This tool calculates scores per genome regions and prepares an intermediate file that can be used with ``plotHeatmap`` and ``plotProfiles``.
Typically, the genome regions are genes, but any other regions defined in a BED file can be used.
computeMatrix accepts multiple score files (bigWig format) and multiple regions files (BED format).
This tool can also be used to filter and sort regions according
to their score.

To learn more about the specific parameters, type:

$ computeMatrix reference-point --help or

$ computeMatrix scale-regions --help

""",
        epilog="An example usage is:\n  computeMatrix reference-point -S "
        "<bigwig file(s)> -R <bed file(s)> -b 1000\n \n",
    )

    parser.add_argument(
        "--version",
        action="version",
        version="%(prog)s {}".format(version("deepToolsFlex")),
    )

    subparsers = parser.add_subparsers(title="Commands", dest="command", metavar="")

    # scale-regions mode options
    subparsers.add_parser(
        "scale-regions",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
        parents=[
            computeMatrixRequiredArgs(),
            computeMatrixOutputArgs(),
            computeMatrixOptArgs(case="scale-regions"),
            parserCommon.gtf_options(),
        ],
        help="In the scale-regions mode, all regions in the BED file are "
        "stretched or shrunken to the length (in bases) indicated by the user.",
        usage="An example usage is:\n  computeMatrix scale-regions -S "
        "<biwig file(s)> -R <bed file> -b 1000\n\n",
    )

    # reference point arguments
    subparsers.add_parser(
        "reference-point",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
        parents=[
            computeMatrixRequiredArgs(),
            computeMatrixOutputArgs(),
            computeMatrixOptArgs(case="reference-point"),
            parserCommon.gtf_options(),
        ],
        help="Reference-point refers to a position within a BED region "
        "(e.g., the starting point). In this mode, only those genomic"
        "positions before (upstream) and/or after (downstream) of the "
        "reference point will be plotted.",
        usage="An example usage is:\n  computeMatrix reference-point -S "
        "<biwig file(s)> -R <bed file> -a 3000 -b 3000\n\n",
    )

    add_config_arguments(parser)
    return parser


def computeMatrixRequiredArgs(args=None):
    parser = argparse.ArgumentParser(add_help=False)
    required = parser.add_argument_group("Required arguments")
    add_config_arguments(parser)
    required.add_argument(
        "--regionsFileName",
        "--regions",
        "-R",
        metavar="File",
        help="File name or names, in BED or GTF format, containing "
        "the regions to plot. If multiple bed files are given, each one is considered a "
        "group that can be plotted separately.",
        nargs="+",
        type=existingFile,
        required=True,
    )
    required.add_argument(
        "--scoreFileName",
        "-S",
        help="BigWig files containing the scores to plot. Separate files with spaces; "
        "each file is one sample. This is the legacy unstranded interface and cannot "
        "be combined with --signal, --signalPlus, or --signalMinus. BigWig files can "
        "be obtained by using the bamCoverage "
        "or bamCompare tools. More information about "
        "the bigWig file format can be found at "
        "http://genome.ucsc.edu/goldenPath/help/bigWig.html ",
        metavar="File",
        nargs="+",
        type=existingFile,
    )
    required.add_argument(
        "--signal",
        nargs="+",
        metavar="SAMPLE",
        help="Unstranded signal samples. Each space-separated value is one sample; "
        "comma-separated paths within a sample are replicates. Paths, ~, environment "
        "variables, and glob patterns are expanded by computeMatrix. Cannot be combined "
        "with --scoreFileName or stranded signal options.",
    )
    required.add_argument(
        "--signal-plus", "--signalPlus",
        nargs="+",
        metavar="SAMPLE",
        help="Plus-strand signal samples, with comma-separated replicates.",
    )
    required.add_argument(
        "--signal-minus", "--signalMinus",
        nargs="+",
        metavar="SAMPLE",
        help="Minus-strand signal samples, with comma-separated replicates. Values are "
        "converted to their absolute value before merging or strand mapping.",
    )
    return parser


def computeMatrixOutputArgs(args=None):
    parser = argparse.ArgumentParser(add_help=False)
    output = parser.add_argument_group("Output options")
    output.add_argument(
        "--outFileNameVariation",
        help="Companion gzipped matrix containing per-bin replicate variation. If "
        "--replicateVariation is enabled and this is omitted, '<outFileName>.variation.gz' "
        "is used.",
        metavar="FILE",
        type=writableFile,
    )
    output.add_argument(
        "--outFileName",
        "-out",
        "-o",
        help="File name to save the gzipped matrix file "
        'needed by the "plotHeatmap" and "plotProfile" tools.',
        type=writableFile,
        required=True,
    )

    output.add_argument(
        "--outFileNameMatrix",
        help="If this option is given, then the matrix "
        "of values underlying the heatmap will be saved "
        "using the indicated name, e.g. IndividualValues.tab."
        "This matrix can easily be loaded into R or "
        "other programs.",
        metavar="FILE",
        type=writableFile,
    )
    output.add_argument(
        "--outFileSortedRegions",
        help="File name in which the regions are saved "
        "after skiping zeros or min/max threshold values. The "
        "order of the regions in the file follows the sorting "
        "order selected. This is useful, for example, to "
        "generate other heatmaps keeping the sorting of the "
        "first heatmap. Example: Heatmap1sortedRegions.bed",
        metavar="BED file",
        type=writableFile,
    )
    return parser


def computeMatrixOptArgs(case=["scale-regions", "reference-point"][0]):

    parser = argparse.ArgumentParser(add_help=False)
    optional = parser.add_argument_group("Optional arguments")
    optional.add_argument(
        "--version",
        action="version",
        version="%(prog)s {}".format(version("deepToolsFlex")),
    )

    if case == "scale-regions":
        optional.add_argument(
            "--regionBodyLength",
            "-m",
            default=1000,
            type=int,
            help="Distance in bases to which all regions will "
            "be fit. (Default: %(default)s)",
        )
        optional.add_argument(
            "--startLabel",
            default="TSS",
            help="Label shown in the plot for the start of "
            "the region. Default is TSS (transcription "
            "start site), but could be changed to anything, "
            'e.g. "peak start". Note that this is only '
            "useful if you plan to plot the results yourself "
            "and not, for example, with plotHeatmap, which "
            "will override this. (Default: %(default)s)",
        )
        optional.add_argument(
            "--endLabel",
            default="TES",
            help="Label shown in the plot for the region "
            "end. Default is TES (transcription end site). "
            "See the --startLabel option for more "
            "information. (Default: %(default)s) ",
        )
        optional.add_argument(
            "--beforeRegionStartLength",
            "-b",
            "--upstream",
            default=0,
            type=int,
            help="Distance upstream of the start site of "
            "the regions defined in the region file. If the "
            "regions are genes, this would be the distance "
            "upstream of the transcription start site. (Default: %(default)s)",
        )
        optional.add_argument(
            "--afterRegionStartLength",
            "-a",
            "--downstream",
            default=0,
            type=int,
            help="Distance downstream of the end site "
            "of the given regions. If the "
            "regions are genes, this would be the distance "
            "downstream of the transcription end site. (Default: %(default)s)",
        )
        optional.add_argument(
            "--unscaled5prime",
            default=0,
            type=int,
            help="Number of bases at the 5-prime end of the "
            "region to exclude from scaling. By default, "
            "each region is scaled to a given length (see the --regionBodyLength option). In some cases it is useful to look at unscaled signals around region boundaries, so this setting specifies the number of unscaled bases on the 5-prime end of each boundary. (Default: %(default)s)",
        )
        optional.add_argument(
            "--unscaled3prime",
            default=0,
            type=int,
            help="Like --unscaled5prime, but for the 3-prime "
            "end. (Default: %(default)s)",
        )

    elif case == "reference-point":
        optional.add_argument(
            "--referencePoint",
            default="TSS",
            choices=["TSS", "TES", "center"],
            help="The reference point for the plotting "
            "could be either the region start (TSS), the "
            "region end (TES) or the center of the region. "
            "Note that regardless of what you specify, "
            'plotHeatmap/plotProfile will default to using "TSS" as the '
            "label. (Default: %(default)s)",
        )

        # set region body length to zero for reference point mode
        optional.add_argument(
            "--regionBodyLength", help=argparse.SUPPRESS, default=0, type=int
        )
        optional.add_argument(
            "--unscaled5prime", default=0, type=int, help=argparse.SUPPRESS
        )
        optional.add_argument(
            "--unscaled3prime", default=0, type=int, help=argparse.SUPPRESS
        )
        optional.add_argument(
            "--beforeRegionStartLength",
            "-b",
            "--upstream",
            default=500,
            type=int,
            metavar="INT bp",
            help="Distance upstream of the reference-point "
            "selected. (Default: %(default)s)",
        )
        optional.add_argument(
            "--afterRegionStartLength",
            "-a",
            "--downstream",
            default=1500,
            metavar="INT bp",
            type=int,
            help="Distance downstream of the "
            "reference-point selected. (Default: %(default)s)",
        )
        optional.add_argument(
            "--nanAfterEnd",
            action="store_true",
            default=False,
            help="Mask signal beyond the TES when anchored at the TSS, beyond the TSS "
            "when anchored at the TES, or outside both region boundaries when anchored at the center.",
        )

    optional.add_argument(
        "--replicate-summary", "--replicateSummary",
        choices=["none", "mean", "sum"],
        default="mean",
        help="How comma-separated replicates are handled. None emits each replicate as "
        "an independent sample; mean and sum combine them. The default is mean.",
    )
    optional.add_argument(
        "--strand-summary", "--strandSummary",
        choices=["mean", "sum"],
        default="sum",
        help="How summarized plus and minus signals are combined without sense/antisense. "
        "The default sums the two strand summaries after binning and before the transform.",
    )
    optional.add_argument(
        "--absolute-values", "--absoluteValues",
        choices=["auto", "always", "never"],
        default="auto",
        help="Interpret signal values as automatically detected magnitudes, force absolute "
        "magnitudes, or preserve signed values.",
    )
    optional.add_argument(
        "--absolutely-not", "--absolutelyNot",
        action="store_true",
        help="Alias for --absoluteValues never.",
    )
    optional.add_argument(
        "--no-negation", "--noNegation",
        action="store_true",
        help="Keep ordinary transformed sense and antisense values without shifting or negating.",
    )
    optional.add_argument(
        "--replicate-variation", "--replicateVariation",
        choices=["none", "sd", "sem"],
        default="none",
        help="Optionally write a companion per-bin sample standard deviation (sd) or "
        "standard error of the mean (sem) matrix across binned replicates before transformation.",
    )
    optional.add_argument(
        "--sense",
        action="store_true",
        help="Map plus signal to plus-strand regions and minus signal to minus-strand regions.",
    )
    optional.add_argument(
        "--antisense",
        action="store_true",
        help="Map plus signal to minus-strand regions and minus signal to plus-strand "
        "regions. Values are emitted as negative signal.",
    )

    signal_transform.add_arguments(parser, grouped=True, magnitude_options=False)
    parser.add_argument(
        "--scaleGroups", "--scale-groups", nargs="+",
        help="Pool transform statistics by sample group. Use global, local, or one group name per sample.",
    )

    optional.add_argument(
        "--binSize",
        "-bs",
        help="Length, in bases, of the non-overlapping "
        "bins for averaging the score over the "
        "regions length. (Default: %(default)s)",
        type=int,
        default=10,
    )

    optional.add_argument(
        "--sortRegions",
        help="Whether the output file should present the "
        "regions sorted. The default (keep) retains order as in -R."
        "Note that this is only useful if you plan to plot "
        "the results yourself and not, for example, with "
        "plotHeatmap, which will override this. (Default: %(default)s)",
        choices=["descend", "ascend", "keep", "no"],
        default="keep",
    )

    optional.add_argument(
        "--sortUsing",
        help="Indicate which method should be used for "
        "sorting. The value is computed for each row."
        "Note that the region_length option will lead "
        "to a dotted line within the heatmap that indicates "
        "the end of the regions. (Default: %(default)s)",
        choices=["mean", "median", "max", "min", "sum", "region_length"],
        default="mean",
    )

    optional.add_argument(
        "--sortUsingSamples",
        help="List of sample numbers (order as in matrix), "
        "that are used for sorting by --sortUsing, "
        "no value uses all samples, "
        "example: --sortUsingSamples 1 3",
        type=int,
        nargs="+",
    )

    optional.add_argument(
        "--averageTypeBins",
        default="mean",
        choices=["mean", "median", "min", "max", "std", "sum"],
        help="Define the type of statistic that should be "
        "used over the bin size range. The "
        'options are: "mean", "median", "min", "max", "sum" '
        'and "std". The default is "mean". (Default: %(default)s)',
    )

    optional.add_argument(
        "--missingDataAsZero",
        help="If set, gaps within an existing signal chromosome are treated as zeros. "
        "A region can be kept if its chromosome occurs in any track. Tracks missing "
        "that chromosome emit a warning and contribute NaN. "
        "Heatmaps show missing cells using --missingDataColor.",
        action="store_true",
    )

    optional.add_argument(
        "--skipZeros",
        help="Exclude regions whose scaled raw signal has no nonzero values. "
        "Missing cells are ignored, and signed values that cancel remain signal.",
        action="store_true",
    )

    optional.add_argument(
        "--minThreshold",
        default=None,
        type=float,
        help="Numeric value. In a row without missing bins, any "
        "value at or below this threshold causes the region to be skipped. This is useful to skip, "
        "for example, genes where the read count is zero "
        "for any of the bins. This could be the result of "
        "unmappable areas and can bias the overall results. "
        "Thresholds use signal before scaling, transformations and antisense negation. (Default: %(default)s)",
    )

    optional.add_argument(
        "--maxThreshold",
        default=None,
        type=float,
        help="Numeric value. In a row without missing bins, any value at or above this threshold "
        "causes the region to be skipped. The maxThreshold is useful to "
        "skip those few regions with very high read counts "
        "(e.g. micro satellites) that may bias the average "
        "values. Thresholds use signal before scaling, transformations and antisense negation. "
        "(Default: %(default)s)",
    )

    optional.add_argument(
        "--blackListFileName",
        "-bl",
        help="A BED file (optionally gzip-compressed) containing regions that should be excluded from all analyses. Filtering is performed at base-pair resolution, so only the portion of a region that overlaps a blacklisted region is excluded.",
        metavar="BED file",
        default='None',
        type=existingFile,
        required=False,
    )

    optional.add_argument(
        "--regionsLabel",
        nargs="+",
        help="Save a label for each input region file in the output matrix.",
    )
    optional.add_argument(
        "--samplesLabel",
        help="Labels for the samples. This will then be passed to plotHeatmap and plotProfile. The "
        "default is to use the file name of the "
        "sample. The sample labels should be separated "
        "by spaces and quoted if a label itself"
        'contains a space E.g. --samplesLabel label-1 "label 2"  ',
        nargs="+",
    )
    optional.add_argument(
        "--replicate-labels", "--replicateLabels",
        choices=["first", "last", "seq", "cat", "merge", "smart", "common", "auto"],
        default="auto",
        help="How labels are generated from replicate file names when --samplesLabel is "
        "not supplied. Auto uses smart labels; explicit sample labels are always preserved.",
    )

    optional.add_argument(
        "--verbose",
        help="Being VERY verbose in the status messages.",
        action="store_true",
    )

    optional.add_argument(
        "--scale",
        help="Multiply the output signal by this number. Scaling also affects signal-based sorting "
        "and --skipZeros. Thresholds use unscaled signal. (Default: %(default)s)",
        type=float,
        default=1,
    )
    optional.add_argument(
        "--numberOfProcessors",
        "-p",
        help='Number of processors to use. Type "max/2" to '
        'use half the maximum number of processors or "max" '
        "to use all available processors. (Default: %(default)s)",
        metavar="INT",
        type=numberOfProcessors,
        default=1,
        required=False,
    )
    return parser


def _expand_signal_groups(values, option_name):
    """Expand comma-separated replicate paths without relying on the shell."""
    groups = []
    for sample in values or []:
        if sample.strip().lower() == "none":
            groups.append([])
            continue
        paths = []
        for raw_path in sample.split(","):
            raw_path = raw_path.strip()
            if raw_path.lower() == "none":
                raise argparse.ArgumentTypeError(
                    f"{option_name} only permits 'none' as a whole-sample placeholder"
                )
            if not raw_path:
                raise argparse.ArgumentTypeError(
                    f"{option_name} contains an empty replicate path in {sample!r}"
                )
            expanded = os.path.expandvars(os.path.expanduser(raw_path))
            matches = sorted(glob.glob(expanded))
            if not matches:
                matches = [expanded]
            for path in matches:
                if not os.path.isfile(path):
                    raise argparse.ArgumentTypeError(
                        f"{option_name} replicate file does not exist: {path}"
                    )
                paths.append(os.path.abspath(path))
        groups.append(paths)
    return groups


_SMART_LABEL_NOISE = {
    "bam", "bdg", "bed", "bedgraph", "bedgrapg", "bg", "bigwig", "bw", "cpm", "cram",
    "fc", "fpkm", "gz", "lfc", "log2fc", "log2foldchange", "normalized",
    "rpkm", "rpm", "tpm", "uniqmapper", "uniqmappers", "uniquemapper",
    "uniquemappers",
}


def _replicate_label_tokens(path):
    """Return normalized structural tokens from a replicate path."""
    return [
        token for token in re.split(r"[._-]+", os.path.basename(path)) if token
    ]


def _replicate_stem(path):
    return os.path.splitext(os.path.basename(path))[0]


def _merge_replicate_tokens(paths):
    token_lists = [_replicate_label_tokens(path) for path in paths]
    merged = []
    for position in zip_longest(*token_lists):
        distinct = []
        for token in position:
            if token is not None and token not in distinct:
                distinct.append(token)
        if distinct:
            merged.append("+".join(distinct))
    return merged


def _common_replicate_tokens(paths):
    token_lists = [_replicate_label_tokens(path) for path in paths]
    return [
        position[0]
        for position in zip_longest(*token_lists)
        if position[0] is not None and all(token == position[0] for token in position)
    ]


def _normalize_smart_token(token):
    alternatives = []
    for alternative in token.split("+"):
        if alternative.lower() in _SMART_LABEL_NOISE:
            continue
        alternative = re.sub(r"(?i)^rep(?:licate)?(?=.)", "", alternative)
        if alternative and alternative not in alternatives:
            alternatives.append(alternative)
    return "+".join(alternatives)


def _smart_replicate_labels(groups):
    token_groups = [
        [normalized for token in _merge_replicate_tokens(group)
         if (normalized := _normalize_smart_token(token))]
        for group in groups
    ]
    if len(token_groups) > 1 and any(len(group) > 1 for group in groups):
        while all(tokens and tokens[0].lower() == token_groups[0][0].lower()
                  for tokens in token_groups):
            for tokens in token_groups:
                tokens.pop(0)
        while all(tokens and tokens[-1].lower() == token_groups[0][-1].lower()
                  for tokens in token_groups):
            for tokens in token_groups:
                tokens.pop()
    return ["_".join(tokens) or f"Sample{index}" for index, tokens in enumerate(token_groups, 1)]


def _replicate_sample_groups(signal, signal_plus, signal_minus):
    if signal:
        return signal
    sample_count = max(len(signal_plus), len(signal_minus))
    return [
        (signal_plus[index] if signal_plus else [])
        + (signal_minus[index] if signal_minus else [])
        for index in range(sample_count)
    ]


def _expand_replicates_as_samples(signal, signal_plus, signal_minus):
    """Expand replicate groups into singleton samples and retain source-group indices."""
    group_indices = []
    if signal:
        expanded = []
        for group_index, group in enumerate(signal):
            for path in group:
                expanded.append([path])
                group_indices.append(group_index)
        return expanded, [], [], group_indices

    expanded_plus = []
    expanded_minus = []
    sample_count = max(len(signal_plus), len(signal_minus))
    for group_index in range(sample_count):
        plus = signal_plus[group_index] if signal_plus else []
        minus = signal_minus[group_index] if signal_minus else []
        for replicate_index in range(max(len(plus), len(minus))):
            expanded_plus.append(
                [plus[replicate_index]] if replicate_index < len(plus) else [])
            expanded_minus.append(
                [minus[replicate_index]] if replicate_index < len(minus) else [])
            group_indices.append(group_index)
    return [], expanded_plus, expanded_minus, group_indices


def _expand_explicit_replicate_labels(labels, group_indices):
    """Expand one explicit biological label per source group into replicate labels."""
    group_counts = {
        group_index: group_indices.count(group_index)
        for group_index in dict.fromkeys(group_indices)
    }
    occurrences = {group_index: 0 for group_index in group_counts}
    expanded = []
    for group_index in group_indices:
        occurrences[group_index] += 1
        label = labels[group_index]
        if group_counts[group_index] > 1:
            label = f"{label}_rep{occurrences[group_index]}"
        expanded.append(label)
    return expanded


def build_replicate_labels(groups, mode):
    """Build one biological sample label from each group of replicate paths."""
    if mode == "auto":
        mode = "smart"
    if mode == "seq":
        return [f"Sample{index}" for index in range(1, len(groups) + 1)]
    if mode == "smart":
        return _smart_replicate_labels(groups)

    labels = []
    for index, group in enumerate(groups, 1):
        if not group:
            labels.append(f"Sample{index}")
        elif mode == "first":
            labels.append(_replicate_stem(group[0]))
        elif mode == "last":
            labels.append(_replicate_stem(group[-1]))
        elif mode == "cat":
            labels.append("+".join(_replicate_stem(path) for path in group))
        elif mode == "merge":
            labels.append("_".join(_merge_replicate_tokens(group)))
        elif mode == "common":
            common = "_".join(_common_replicate_tokens(group))
            labels.append(common or f"Sample{index}")
        else:
            raise ValueError(f"Unknown replicate label mode: {mode}")
    return labels


def process_args(args=None):
    parser = parse_arguments()
    if args is None and len(sys.argv) == 1:
        parser.print_help()
        sys.exit(0)
    args = parse_tool_args(parser, args, "computeMatrix")

    if args.regionsLabel and len(args.regionsLabel) != len(args.regionsFileName):
        parser.error("--regionsLabel requires one label per input region file")

    signal_sources = sum(bool(value) for value in (args.scoreFileName, args.signal))
    stranded = bool(args.signal_plus or args.signal_minus)
    if signal_sources + stranded == 0:
        parser.error("one of --scoreFileName, --signal, --signalPlus, or --signalMinus is required")
    if signal_sources > 1 or (signal_sources and stranded):
        parser.error("--scoreFileName/--signal cannot be combined with stranded signal options")
    if args.scoreFileName:
        args.signal = [[os.path.abspath(path)] for path in args.scoreFileName]
    else:
        try:
            args.signal = _expand_signal_groups(args.signal, "--signal")
            args.signal_plus = _expand_signal_groups(args.signal_plus, "--signalPlus")
            args.signal_minus = _expand_signal_groups(args.signal_minus, "--signalMinus")
        except argparse.ArgumentTypeError as error:
            parser.error(str(error))
    args.signal_plus = args.signal_plus or []
    args.signal_minus = args.signal_minus or []
    original_sample_count = (
        len(args.signal) if args.signal
        else max(len(args.signal_plus), len(args.signal_minus)))
    if args.absolutely_not:
        if args.absolute_values != "auto":
            parser.error("--absolutelyNot cannot be combined with --absoluteValues")
        args.absolute_values = "never"
    if args.signal_plus and args.signal_minus and len(args.signal_plus) != len(args.signal_minus):
        parser.error("--signalPlus and --signalMinus must contain the same number of samples")
    if args.signal_plus and args.signal_minus:
        for index, (plus, minus) in enumerate(zip(args.signal_plus, args.signal_minus), start=1):
            if len(plus) != len(minus):
                method_note = (
                    " This can weight replicate sums toward the side with more replicates."
                    if args.replicate_summary == "sum" else ""
                )
                sys.stderr.write(
                    f"WARNING: sample {index} has {len(plus)} plus replicates and "
                    f"{len(minus)} minus replicates.{method_note}\n"
                )
    if (args.sense or args.antisense) and not stranded:
        parser.error("--sense/--antisense requires --signalPlus and/or --signalMinus")
    if args.replicate_summary == "none" and args.replicate_variation != "none":
        parser.error(
            "--replicateVariation cannot be calculated when --replicateSummary is none; "
            "each replicate is an independent sample")
    if args.replicate_variation != "none":
        if args.signal and any(len(group) < 2 for group in args.signal):
            parser.error("--replicateVariation requires at least two replicates per sample")
        if args.sense or args.antisense:
            if args.signal_plus and any(group and len(group) < 2 for group in args.signal_plus):
                parser.error("--replicateVariation requires at least two plus replicates per sample")
            if args.signal_minus and any(group and len(group) < 2 for group in args.signal_minus):
                parser.error("--replicateVariation requires at least two minus replicates per sample")
        elif stranded:
            sample_count = max(len(args.signal_plus), len(args.signal_minus))
            for index in range(sample_count):
                plus = args.signal_plus[index] if args.signal_plus else []
                minus = args.signal_minus[index] if args.signal_minus else []
                if len(plus) + len(minus) < 2:
                    parser.error(
                        "--replicateVariation requires at least two total plus/minus "
                        f"observations for sample {index + 1}"
                    )
        if not args.outFileNameVariation:
            args.outFileNameVariation = f"{args.outFileName}.variation.gz"
    elif args.outFileNameVariation:
        parser.error("--outFileNameVariation requires --replicateVariation sd or sem")

    # Ensure before and after region length is positive
    if args.beforeRegionStartLength < 0:
        print(
            f"beforeRegionStartLength changed from {args.beforeRegionStartLength} into {abs(args.beforeRegionStartLength)}"
        )
        args.beforeRegionStartLength = abs(args.beforeRegionStartLength)
    if args.afterRegionStartLength < 0:
        print(
            f"afterRegionStartLength changed from {args.afterRegionStartLength} into {abs(args.afterRegionStartLength)}"
        )
        args.afterRegionStartLength = abs(args.afterRegionStartLength)

    if args.command == "scale-regions":
        args.nanAfterEnd = False
        args.referencePoint = ""
    elif args.command == "reference-point":
        if args.beforeRegionStartLength == 0 and args.afterRegionStartLength == 0:
            sys.exit(
                "\nUpstream and downstream regions are both "
                "set to 0. Nothing to output. Maybe you want to "
                "use the scale-regions mode?\n"
            )
    if args.beforeRegionStartLength % args.binSize != 0:
        sys.exit(
            "\nThe --beforeRegionStartLength value must be a multiple of the --binSize value."
        )
    if args.afterRegionStartLength % args.binSize != 0:
        sys.exit(
            "\nThe --afterRegionStartLength value must be a multiple of the --binSize value."
        )
    explicit_labels = None
    if args.samplesLabel:
        explicit_labels = [i.strip('"').strip("'") for i in args.samplesLabel]

    if args.replicate_summary == "none":
        (args.signal, args.signal_plus, args.signal_minus,
         args.sample_group_indices) = _expand_replicates_as_samples(
            args.signal, args.signal_plus, args.signal_minus)
        if not args.sample_group_indices:
            parser.error("--replicateSummary none requires at least one replicate file")
    else:
        args.sample_group_indices = list(range(original_sample_count))

    if not explicit_labels:
        replicate_groups = _replicate_sample_groups(
            args.signal, args.signal_plus, args.signal_minus)
        args.samplesLabel = build_replicate_labels(
            replicate_groups, args.replicate_labels)
    else:
        expanded_sample_count = len(args.sample_group_indices)
        if len(explicit_labels) == expanded_sample_count:
            args.samplesLabel = explicit_labels
        elif (args.replicate_summary == "none"
              and len(explicit_labels) == original_sample_count):
            args.samplesLabel = _expand_explicit_replicate_labels(
                explicit_labels, args.sample_group_indices)
        else:
            parser.error(
                f"--samplesLabel requires {expanded_sample_count} labels"
                + (f" or {original_sample_count} source-sample labels"
                   if args.replicate_summary == "none" else ""))
    args.transform_scope = signal_transform.resolve_scope(args.transform_scope, args.scaleGroups)
    args.transform_groups = None
    if args.transform_scope == "scaleGroups":
        copies = 2 if args.sense and args.antisense else 1
        parents = [index for index in range(len(args.sample_group_indices)) for _ in range(copies)]
        metadata = {
            "sample_parent_indices": parents,
            "sample_group_indices": [args.sample_group_indices[index] for index in parents],
        }
        try:
            args.transform_groups = range_scaling.panel_group_keys(
                len(parents), metadata, False, args.scaleGroups, "together")
        except range_scaling.RangeScalingError as error:
            parser.error(str(error))
    if not args.sortUsingSamples:
        args.sortUsingSamples = []

    return args


def main(args=None):

    args = process_args(args)
    signal.signal(signal.SIGINT, signal.SIG_DFL)
    sorted_regions_file = args.outFileSortedRegions

    r_computematrix(
        args.command,
        args.regionsFileName,
        args.signal,
        args.signal_plus,
        args.signal_minus,
        args.replicate_summary,
        args.strand_summary,
        args.replicate_variation,
        args.sense,
        args.antisense,
        args.absolute_values,
        args.no_negation,
        args.transform,
        str(args.transform_pseudocount),
        args.transform_scope,
        args.samplesLabel,
        args.sample_group_indices,
        args.beforeRegionStartLength,
        args.afterRegionStartLength,
        args.unscaled5prime,
        args.unscaled3prime,
        args.regionBodyLength,
        args.binSize,
        args.missingDataAsZero,
        args.keepExons,
        args.transcriptID,
        args.exonID,
        args.transcript_id_designator,
        args.scale,
        args.nanAfterEnd,
        args.skipZeros,
        args.minThreshold,
        args.maxThreshold,
        args.blackListFileName,
        args.averageTypeBins,
        args.sortRegions,
        args.sortUsing,
        args.sortUsingSamples,
        args.referencePoint,
        args.numberOfProcessors,
        args.verbose,
        args.outFileName,
        args.outFileNameMatrix if args.outFileNameMatrix else None,
        args.outFileNameVariation if args.outFileNameVariation else None,
        sorted_regions_file,
        getattr(args, 'startLabel', 'TSS'),
        getattr(args, 'endLabel', 'TES'),
        args.regionsLabel,
        args.transform_groups,
    )
