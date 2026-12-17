:orphan:

bigwigCompare
=============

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

With ``--skipZeroOverZero``, bins where both inputs are zero are omitted.
Adjacent reported intervals are retained and are never merged across the
gap. Output z-score statistics weight each interval by its base count.

Blacklist-overlapping bins retain their coordinates. They are written as
NaN in bedGraph and as missing intervals in bigWig.

.. argparse::
   :ref: deeptools.bigwigCompare.parse_arguments
   :prog: bigwigCompare
   :nodefault:
