:orphan:

bigwigAverage
=============

Use ``--transform`` to apply ``log2``, ``log10``, ``zscore``, or 0--100 ``minmax`` scaling to the final averaged signal before it is written. ``--transform-pseudocount auto`` uses half the smallest positive finite magnitude; ``none`` and non-negative numeric values are also accepted.

.. argparse::
   :ref: deeptools.bigwigAverage.parse_arguments
   :prog: bigwigAverage
   :nodefault:
