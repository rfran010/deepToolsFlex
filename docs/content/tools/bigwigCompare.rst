:orphan:

bigwigCompare
=============

Use ``--transform`` to apply ``log2``, ``log10``, ``zscore``, or 0--100 ``minmax`` scaling to the final comparison signal before it is written. These transformations operate on absolute magnitudes, warn for mixed-sign input, and support ``--transform-pseudocount none``, ``auto``, or a non-negative number.

.. argparse::
   :ref: deeptools.bigwigCompare.parse_arguments
   :prog: bigwigCompare
   :nodefault:
