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

Clustering uses zeros internally for missing measurements and preserves
missing cells in the displayed matrix. Silhouette scoring assigns zero
to singleton clusters and uses the other row's distance for a two-row
cluster. Thresholds already applied by ``computeMatrix`` are not applied
again. Plotting still honors thresholds stored in older matrices.

Defaults may be set under a ``plotHeatmap:`` key in a YAML/JSON ``--config`` file; explicit
CLI values win. See :doc:`../deeptoolsflex_features` for the shared configuration format.

.. note:: With the release of deepTools 2.3 is is now possible to set the color and scale of each heatmap
    individually. Also, we added the option to remove the boxes around the heatmaps.


By default, ``plotHeatmap`` displays the values stored by ``computeMatrix``.
An explicit plot transform takes absolute values before computing statistics
unless ``--absolutely-not`` is supplied. Mixed signs warn because the input
may already be transformed. Preserving signed input also warns on any
negative value. ``minmax`` maps the selected data minimum and maximum to 0
and 100. ``min`` expresses distance from the observed minimum as a
percentage of that minimum. ``max`` expresses each value as a percentage
of the observed maximum. Transform statistics pool globally by default.
Explicit ``--scaleGroups`` settings also group transform statistics unless
``--transform-scope local`` or ``global`` is selected. Local scope uses
one pool per sample. With ``--perGroup``, scale groups refer to region panels.
``--scaleLocal`` and explicit axis limits control display ranges. Log
transforms use ``--transform-pseudocount``. The automatic pseudocount,
z-score mean and variance, and percent transform extrema all use the
selected pool. An explicit log pseudocount is shared across pools.

When ``--samplesLabel`` supplies one label per biological parent in a stranded matrix,
``plotHeatmap`` expands the labels using ``sample_parent_indices`` and ``sample_kinds``
metadata, appending ``_sense`` or ``_antisense`` to each displayed child. A complete list
with one label per displayed sample is used unchanged.

With a plot transform, stranded z-scores are shifted by each displayed
sample's minimum and antisense is mirrored below zero. Min–max only needs
the final antisense negation. Log transforms use raw zero as the anchor and
require a positive pseudocount. ``--no-negation`` bypasses these
presentation steps for the plot transform. Change the original matrix in
``computeMatrix`` if it already contains translated or mirrored values.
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
