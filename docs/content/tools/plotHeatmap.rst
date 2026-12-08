:orphan:

plotHeatmap
===========

.. contents:: 
    :local:

.. argparse::
   :ref: deeptools.plotHeatmap.parse_arguments
   :prog: plotHeatmap
   :nodefault:


Details
^^^^^^^

Defaults may be set under a ``plotHeatmap:`` key in a YAML/JSON ``--config`` file; explicit
CLI values win. See :doc:`../deeptoolsflex_features` for the shared configuration format.

.. note:: With the release of deepTools 2.3 is is now possible to set the color and scale of each heatmap
    individually. Also, we added the option to remove the boxes around the heatmaps.


By default, ``plotHeatmap`` does not change the values that ``computeMatrix`` calculated; it simply translates them into heatmaps and summary plots. The optional ``--transform`` setting can instead apply a magnitude-based ``log2``, ``log10``, ``zscore``, or 0--100 ``minmax`` transformation immediately after the matrix is loaded. Use ``--transform-scope local`` for independent per-sample statistics or ``global`` for statistics pooled across all samples. Log transforms accept ``--transform-pseudocount none``, ``auto`` (half the smallest positive finite value), or a non-negative number.

When ``--samplesLabel`` supplies one label per biological parent in a stranded matrix,
``plotHeatmap`` expands the labels using ``sample_parent_indices`` and ``sample_kinds``
metadata, appending ``_sense`` or ``_antisense`` to each displayed child. A complete list
with one label per displayed sample is used unchanged.

For stranded matrices, raw zero signal is anchored at transformed zero. Samples ending in ``_sense`` increase positively from zero, while samples ending in ``_antisense`` use the same transformed magnitude inverted below zero, so stronger antisense signal is more negative. A warning is emitted when a sample contains both positive and negative raw values, since non-default transformations operate on absolute magnitudes. Stranded log transforms require a positive pseudocount so that zero has a finite transformed origin.
It offers a large variety of parameters to explore various visualizations and customize the resulting image (see the commands above).

Classic deepTools 3 view
++++++++++++++++++++++++

Use ``--classicView`` to reproduce the static rendering behavior of the
latest deepTools 3 release (3.5.6) while continuing to read matrices produced
by this version of ``computeMatrix``. The compatibility view restores the v3
defaults that materially affect the figure: zero-degree
x-axis labels, outward-aligned edge ticks, the ``jet`` profile palette, a
single-column legend attached to the final profile axis, and tight-bounding-box
image export. Explicit plotting inputs such as color maps, dimensions,
clustering, transformations, interpolation, and sense/antisense matrix values
remain supported. Label truncation is intentionally shared by both the current
and classic views.

The option changes presentation only. Matrix loading, filtering, sorting,
clustering, transformations, and optional matrix/region outputs still use the
current implementation::

    plotHeatmap -m matrix.gz -out heatmap.png --classicView

Long labels
+++++++++++

``--truncateLabels always`` is the default for both rendering styles. Limits
scale with the space available to each panel: sample and region labels retain 16
characters per 4 cm. When a label exceeds that allowance, ``...`` is appended
without replacing any of the retained characters. Region-row limits use each group's
proportional share of ``--heatmapHeight``; with ``--perGroup``, the sample and
region roles are swapped so row and column labels continue to use the correct
limits. The same policy is applied to profile titles and profile legend labels.

Use ``--truncateLabels never`` to retain complete labels. ``auto`` retains
complete labels for a single label in a panel of at least 4 cm, but truncates
when multiple labels share the relevant layout direction or a panel is smaller
than 4 cm::

    plotHeatmap -m matrix.gz -out heatmap.png --truncateLabels auto

``--truncateLabels smart`` recognizes consistent file-like structures split
by underscores, periods, or hyphens. Sample labels show shared components
once as a representative header on the first label. Region labels display
only their distinguishing components. Common replicate prefixes are compacted
(``RepT1`` becomes ``T1``), and unique portions still respect the
dimension-scaled 16-character retained-text limit. For example::

    RNA_NT_0H_RepT1.uniqMappers.minus.CPM.bw
    RNA_NT_0H_RepT3.uniqMappers.plus.CPM.bw
    RNA_DOX_48H_RepT1.uniqMappers.minus.CPM.bw

becomes::

    RNA,uniqMappers,CPM.bw
    NT_0H_T1_minus
    NT_0H_T3_plus
    DOX_48H_T1_minus

In addition, you can retrieve all the data tables underlying the various plots including the regions that were used to generate the final plot. 
The following tables summarizes the kinds of optional outputs that are available with the three tools.


+-----------------------------------+--------------------------------+-------------------+-----------------+-----------------+
|  **optional output type**         | **command**                    | **computeMatrix** | **plotHeatmap** | **plotProfile** |
+-----------------------------------+--------------------------------+-------------------+-----------------+-----------------+
| values underlying the heatmap     | ``--outFileNameMatrix``        | yes               | yes             | no              |
+-----------------------------------+--------------------------------+-------------------+-----------------+-----------------+
| values underlying the profile     | ``--outFileNameData``          | no                | yes             | yes             |
+-----------------------------------+--------------------------------+-------------------+-----------------+-----------------+
| sorted and/or filtered regions    | ``--outFileSortedRegions``     | yes               | yes             | yes             |
+-----------------------------------+--------------------------------+-------------------+-----------------+-----------------+

.. tip:: For more details on the optional output, see the examples for :doc:`computeMatrix`.


Usage examples
^^^^^^^^^^^^^^

The following example creates a heatmap over hg19 transcripts for our test ENCODE datasets. Note that the matrix contains multiple groups of regions (in this case, one for each chromosome used).

.. code:: bash

   # run compute matrix to collect the data needed for plotting
   $ computeMatrix scale-regions -S H3K27Me3-input.bigWig \
                                    H3K4Me1-Input.bigWig  \
                                    H3K4Me3-Input.bigWig \
                                 -R genes19.bed genesX.bed \
                                 --beforeRegionStartLength 3000 \
                                 --regionBodyLength 5000 \
                                 --afterRegionStartLength 3000
                                 --skipZeros -o matrix.mat.gz

   $ plotHeatmap -m matrix.mat.gz \
         -out ExampleHeatmap1.png \

.. image:: ../../images/test_plots/ExampleHeatmap1.png

As mentioned above, ``plotHeatmap`` has many options, including the ability to do k-means clustering and change the color map.

.. code:: bash

   $ plotHeatmap -m matrix_two_groups.gz \
        -out ExampleHeatmap2.png \
        --colorMap RdBu \
        --whatToShow 'heatmap and colorbar' \
        --zMin -3 --zMax 3 \
        --kmeans 4

.. image:: ../../images/test_plots/ExampleHeatmap2.png

.. tip:: **More examples** can be found in our `Gallery <https://deeptools.readthedocs.io/en/latest/content/example_gallery.html#normalized-chip-seq-signals-and-peak-regions>`_.

Grouped and strand-aware ranges
+++++++++++++++++++++++++++++++

Automatic heatmap and summary-profile ranges are global by default. ``--scaleGroups local``
makes every displayed panel independent; named values such as ``A A B B`` pool panels within
each named set. ``--scaleLocal heat``, ``plot``, or ``all`` can selectively override named
groups. With stranded matrices, ``--scaleStrands separate`` divides automatic pooling by
sense/antisense kind. Under ``--perGroup`` the region panel has one shared scale, so strand
separation is ignored with a warning and strand-specific bounds are unavailable.

``--scaleMin`` and ``--scaleMax`` set defaults for both heatmap and summary ranges.
``--scaleMinSense``, ``--scaleMaxSense``, ``--scaleMinAnti``, and ``--scaleMaxAnti`` override
those defaults by kind. Explicit ``--zMin/--zMax`` and ``--yMin/--yMax`` remain the most
specific settings. Bounds accept finite signed numbers, ``auto``, or ``none``. ``none`` leaves
that endpoint independently controlled by each panel rather than pooling it by scale group.
If the heatmap limits coincide and at least one is automatic, automatic bounds fall back
to the scale group's data extrema. A flat range receives a small amount of padding on
its automatic sides. Explicit bounds stay exact.
Automatic summary-profile endpoints include 5% headroom beyond their natural limits;
explicit endpoints remain exact.


Multiple colors for heatmaps
++++++++++++++++++++++++++++

Since deepTools version 2.3 it is now possible to adjust the color and scale of each heatmap. There are two ways
to adjust the colors, one by specifying each of the colormaps (e.g. `--colorMap RdBlGr winter terrain`) and the
other is by giving each of the colors in the heatmap (e.g. `--colorList 'red,blue' 'white,green', 'white, blue, red'`).
For the second example, the number of transitions between the colors is given by the `--colorNumber` which by default
is 256.

The following is an example using the `--colorList` method is used. Also the scale of each heatmap is modified
using `--zMin` and `--zMax`.

.. code:: bash

   $ plotHeatmap -m matrix_two_groups.gz \
        -out ExampleHeatmap3.png \
        --colorList 'black, yellow' 'white,blue' '#ffffff,orange,#000000'
        --whatToShow 'heatmap and colorbar' \
        --zMin -2 -2 0 --zMax 2 2 3
        --kmeans 4
        --dpi 100

.. image:: ../../images/test_plots/ExampleHeatmap3.png


No box around heatmaps
++++++++++++++++++++++

In version 2.3 we also added the option to remove the box around heatmaps. In the following example
we combine different colormap colors, different scales and the new  `--boxAroundHeatmaps` option.

.. code:: bash

   $ plotHeatmap -m matrix_two_groups.gz \
        -out ExampleHeatmap4.png \
        --colorMap Oranges_r Blues_r Greens
        --whatToShow 'heatmap and colorbar' \
        --zMin -4 -4 0 --zMax 0 0 5
        --kmeans 4
        --dpi 100
        --boxAroundHeatmaps no

.. image:: ../../images/test_plots/ExampleHeatmap4.png

.. tip:: **More examples** can be found in our `Gallery <https://deeptools.readthedocs.io/en/latest/content/example_gallery.html#normalized-chip-seq-signals-and-peak-regions>`_.
