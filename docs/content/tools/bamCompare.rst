:orphan:

bamCompare
===========

``bamCompare`` can be used to generate a :ref:`bigWig` or :ref:`bedGraph` file based on **two BAM** files that are compared to each other while being simultaneously normalized for sequencing depth.

``--transform`` applies ``log2``, ``log10``, ``zscore``, ``minmax``,
``min``, or ``max`` to the final output signal. Transformation starts with
absolute magnitudes by default. Mixed signs trigger a warning since these
can indicate prior transformation. ``--absolutely-not`` preserves signed
input values and warns if they include negatives. The default transform,
``none``, leaves the signal unchanged.

``minmax`` maps the observed minimum and maximum to 0 and 100.
``min`` expresses the distance from the observed minimum as a percentage
of that minimum. ``max`` expresses the value as a percentage of the
observed maximum. Log transforms accept ``--transform-pseudocount none``, ``auto``
(half the smallest positive finite value), or a non-negative number.

.. image:: ../../images/norm_IGVsnapshot_indFiles.png

If you are not familiar with BAM, bedGraph and bigWig formats, you can read up on that in our :doc:`../help_glossary`

The basic algorithm works proceeds in two steps:

1. Per-sample scaling / depth Normalization:

   - If scaling is used (via the read counts method), appropriate scaling
     factors are determined to account for sequencing depth differences.
   - Optionally scaling can be turned off and individual samples normalized using the
     RPKM, BPM or CPM methods (or no normalization at all)

2. A per-bin calculation is performed after accounting for scaling:

   - The genome is transversed and the log2 ratio/ratio/difference/etc. for each bin of fixed width is computed.


``--normalizeUsing`` normalizes each BAM independently and disables
read-count matching. Use ``--scaleFactors 0:0`` to set both multipliers to
zero. Smoothing is applied to each BAM before comparison. Skipped bins remain
gaps even when adjacent reported values are equal. With zero pseudocounts,
undefined ratios such as 0/0 are omitted. Signed infinities can still be
written when no output transform is selected. SES scaling is unavailable.

.. argparse::
   :ref: deeptools.bamCompare2.parseArguments
   :prog: bamCompare
   :nodefault:

One optionally gzip-compressed BED blacklist is supported. BAM reads whose
reference spans overlap a blacklist interval are excluded. A bin overlapping
the half-open blacklist is represented as NaN in bedGraph and as a gap in
bigWig. The bin keeps its original coordinates. Smoothing excludes masked
bins. Use ``--samFlagExclude 1024`` with a BAM whose duplicates are marked.

``--region`` clips the output to the requested coordinates. Coverage uses
genome-aligned bins and includes reads and smoothing windows that cross the
region edge. Read-count normalization and automatic fragment-length estimation
use the full input. Smoothing averages complete bins and is a no-op when
the window contains fewer than two bins. Output values are stored without rounding to two decimal places. Track z-score statistics weight each interval by its base count.

BPM divides each bin count by the sum of eligible raw bin counts across
the full input in millions. A read overlapping two bins contributes to
both. Blacklisted bins and chromosomes excluded with
``--ignoreForNormalization`` do not contribute, and smoothing is applied
after the denominator is determined. ``--region`` only limits the output.

.. note:: ``--normalizeUsing RPGC`` is **not supported** by ``bamCompare`` and will exit with an error. Use ``--normalizeUsing RPKM``, ``CPM`` or ``BPM``, or leave ``--scaleFactorsMethod`` at its default (``readCount``) to equalize sequencing depth between the two samples instead.
