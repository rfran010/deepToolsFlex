:orphan:

plotProfile
===========

.. argparse::
   :ref: deeptools.plotProfile.parse_arguments
   :prog: plotProfile
   :nodefault:

Details
^^^^^^^^

Thresholds already applied by ``computeMatrix`` are not applied again.
Plotting still honors thresholds stored in older matrices.

Like :doc:`plotHeatmap`, ``plotProfile`` simply takes the compressed matrix produced by ``computeMatrix`` and turns it into summary plots.

Defaults may be set under a ``plotProfile:`` key in a YAML/JSON ``--config`` file; explicit
CLI values win. See :doc:`../deeptoolsflex_features` for the shared configuration format.

The ``--transform``, ``--transform-pseudocount``, and ``--transform-scope`` options apply the same pre-plot magnitude transformations documented for :doc:`plotHeatmap`, including global statistics by default, automatic grouping when ``--scaleGroups`` is supplied, and stranded sense/antisense polarity. Use ``--no-negation`` to display the ordinary transformed values or ``--absolutely-not`` to preserve input signs before transforming.

In addition to a large range of parameters for optimizing the visualization, you can also export the values underlying the profiles as tables.

For stranded matrices, ``--samplesLabel`` may contain either one label per displayed sample
or one label per unique biological parent. Biological labels are expanded from matrix
metadata and receive ``_sense`` or ``_antisense`` suffixes for their displayed children.

Classic rendering and labels
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

``--classicView`` restores the deepTools 3.5.6 presentation for profile line colors,
legend placement, tick-label rotation, subplot spacing, and image bounds. It applies to
line/fill/error-band profiles as well as the ``heatmap`` and ``overlapped_lines`` plot
types. Current ``computeMatrix`` files and current plotting options remain supported.

Label handling remains independent of the rendering style. ``--truncateLabels always``
is the default, including with ``--classicView``. Use ``never`` for complete labels,
``auto`` to truncate only crowded or small panels, or ``smart`` to retain the
distinguishing parts of each label. Smart sample labels show shared filename structure
once. Smart region labels omit shared filename fragments from the display.

Both plotters use names saved by ``computeMatrix --regionsLabel``. Pass
``--regionsLabel`` or ``--fileParameters`` at plot time to override the stored
names or label an existing matrix. Profiles default to 7 cm wide by 7 cm high per panel.
Use ``--plotWidth`` and ``--plotHeight`` to customize the dimensions.

Overlay sense and antisense profiles
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Use ``--overlayStrands`` (alias ``--overlay-strands``) with a matrix produced by
``computeMatrix --sense --antisense``::

    plotProfile -m matrix.gz -out profiles.pdf --overlayStrands --plotType se

Each biological sample gets one panel. Color identifies the region set, and solid and
dashed lines identify sense and antisense, respectively. With ``--perGroup``, each
panel represents a region set and each color identifies a biological sample. The
display preserves the stored sign, including matrices created with ``--noNegation``.
The ``se`` and ``std`` bands describe variation across regions for each curve.

Pairing uses the matrix's parent and strand metadata. Incomplete pairs display their
remaining curves, provided the matrix contains at least one complete pair. Unstranded
and combined samples stay individual. Curves sharing an axis must have compatible bin
sizes and coordinates. Overlay mode supports ``lines``, ``se``, and ``std``.

Each panel uses shared y bounds across its curves. ``--scaleGroups`` applies to the
displayed panels, and ``--scaleLocal plot`` gives each panel independent automatic
limits. ``--scaleStrands separate`` is ignored with a warning. Use shared ``--yMin``
and ``--yMax`` for manual limits. Tabular exports retain the individual matrix samples.

Grouped and strand-aware ranges
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Automatic profile ranges are global by default. Use ``--scaleGroups local`` for independent
panels or named values such as ``A A B B`` to pool selected panels. ``--scaleLocal`` selects
whether local scaling applies to heatmap renderings, profile renderings, or both. For stranded
matrices, ``--scaleStrands separate`` separates automatic sense and antisense pooling. With
``--perGroup`` every region panel has one shared axis, so strand separation is ignored with a
warning and strand-specific bounds cannot be used.

``--scaleMin`` and ``--scaleMax`` provide common defaults. Sense/anti overrides use
``--scaleMinSense``, ``--scaleMaxSense``, ``--scaleMinAnti``, and ``--scaleMaxAnti``;
``--yMin`` and ``--yMax`` take final precedence. Each bound accepts a signed number,
``auto``, or ``none``. ``none`` leaves that endpoint independently controlled by each panel
rather than pooling it by scale group.
Automatic profile endpoints include 5% headroom beyond their natural limits; explicit
endpoints remain exact.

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

Usage example
^^^^^^^^^^^^^^

The following example plots the signal profile over hg19 transcripts for our test ENCODE datasets. Note that
the matrix contains multiple groups of regions (in this case, one for each present chromosome).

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

   $ plotProfile -m matrix.mat.gz \
                 -out ExampleProfile1.png \
                 --numPlotsPerRow 2 \
                 --plotTitle "Test data profile"

.. image:: ../../images/test_plots/ExampleProfile1.png

``plotProfile`` has many options, including the ability to change the type of lines plotted and to plot by group rather than sample.

Here's the same data set, but plotted with a different set of parameters.

.. code:: bash

   $ plotProfile -m matrix.mat.gz \
        -out ExampleProfile2.png \
        --plotType=fill \ # add color between the x axis and the lines
        --perGroup \ # make one image per BED file instead of per bigWig file
        --colors red yellow blue \
        --plotTitle "Test data profile"

.. image:: ../../images/test_plots/ExampleProfile2.png


In this other example the data is clustered using k-means into two groups.

.. code:: bash

   $ plotProfile -m matrix.mat.gz \
         --perGroup \
         --kmeans 2 \
         -out ExampleProfile3.png

.. image:: ../../images/test_plots/ExampleProfile3.png

This is the same data but visualized using `--plotType heatmap`

.. code:: bash

   $ plotProfile -m matrix.mat.gz \
         --perGroup \
         --kmeans 2 \
         -plotType heatmap \
         -out ExampleProfile3.png

.. image:: ../../images/test_plots/ExampleProfile4.png
