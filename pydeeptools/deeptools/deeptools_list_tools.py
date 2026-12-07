import argparse
import sys
from importlib.metadata import version


def parse_arguments(args=None):
    parser = argparse.ArgumentParser(
        formatter_class=argparse.RawDescriptionHelpFormatter,
        usage=argparse.SUPPRESS,
        description="""
------------------------------------------------------------------------

deepToolsFlex is a customized deepTools suite for efficient and flexible analysis of
high-throughput sequencing data, such as ChIP-seq, RNA-seq, or MNase-seq.

***Development-Fork Disclaimer***
deepToolsFlex is independently derived from v4.1.0 of the original
deepTools project (https://github.com/deeptools/deeptools).
The original deepTools authors and maintainers are not affiliated with,
responsible for, or endorsing this development version.
------------------------------------------------------------------------
When relevant, cite the upstream work of this development version:

    Deboutte W et al. deepTools4: Faster, Scalable, and Modernized Genomic Data Analysis.
    bioRxiv (2026). doi:10.64898/2026.11.11.765524

    Ramírez F et al. deepTools2: a next generation web server for deep-sequencing data
    analysis. Nucleic Acids Research (2016). PMID:27079975. doi:10.1093/nar/gkw257
------------------------------------------------------------------------

Each tool should be called by its own name as in the following example:

 $ bamCoverage -b reads.bam -o coverage.bw

[ Tools for BAM and bigWig file processing ]
    multiBamSummary         compute read coverages over bam files. Output used for plotCorrelation or plotPCA
    multiBigwigSummary      extract scores from bigwig files. Output used for plotCorrelation or plotPCA
    bamCoverage             computes read coverage per bins or regions
    bamCompare              computes log2 ratio and other operations of read coverage of two samples per bins or regions
    bigwigCompare           computes log2 ratio and other operations from bigwig scores of two samples per bins or regions
    bigwigAverage           computes average from bigwig scores of multiple samples per bins or regions
    computeMatrix           prepares the data from bigwig scores for plotting with plotHeatmap or plotProfile
    alignmentSieve          filters BAM alignments according to specified parameters, optionally producing a BEDPE file


[ Tools for QC ]
    plotCorrelation         plots heatmaps or scatterplots of data correlation
    plotPCA                 plots PCA
    plotFingerprint         plots the distribution of enriched regions
    bamPEFragmentSize       returns the read length and paired-end distance from a bam file
    plotCoverage            plots a histogram of read coverage
    estimateReadFiltering   estimates the number of reads that will be filtered from a BAM file or files given certain criteria


[Heatmaps and summary plots]
    plotHeatmap             plots one or multiple heatmaps of user selected regions over different genomic scores
    plotProfile             plots the average profile of user selected regions over different genomic scores
    plotEnrichment          plots the read/fragment coverage of one or more sets of regions

[Miscellaneous]
    computeMatrixOperations Modifies the output of computeMatrix in a variety of ways.
    deepToolsFlex update    Updates the configured editable checkout and rebuilds when needed.


For more information see the documentation included with the deepToolsFlex repository.
""")

    parser.add_argument('--version', action='version',
                        version='%(prog)s {}'.format(version('deepToolsFlex')))

    return parser


def process_args(args=None):
    args = parse_arguments().parse_args(args)

    return args


def main(args=None):
    if args is None:
        args = sys.argv[1:]
    if args and args[0] == 'update':
        from deeptools.update import main as update_main
        return update_main(args[1:])
    if not args:
        args = ["--help"]
    process_args(args)
