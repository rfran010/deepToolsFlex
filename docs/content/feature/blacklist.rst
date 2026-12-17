:orphan:

Blacklist Regions
=================

There are many sources of bias in ChIPseq experiments. Among the most prevalent of these is signal arising from "blacklist" regions (see `Carroll et al. <http://www.ncbi.nlm.nih.gov/pmc/articles/PMC3989762/>`__ and the references therein for historical context). Blacklisted regions show notably enriched signal across many ChIP experiment types (e.g., regardless of what is being IPed or the experimental conditions). Including these regions can lead not only to false-positive peaks, but can also throw off between-sample normalization. An example of this is found below:

.. image:: ../../images/feature-blacklist0.png

The region on chromosome 9 starting around position 3 million marks the start of an annotated satellite repeat. As this region contains vastly more reads than expected, slight differences in enrichment here between samples can cause errors in between-sample scaling, thereby masking signal in non-repetitive regions. This can be seen in the IGV screenshot below, where the blacklisted region is just off the side of the screen.

.. image:: ../../images/feature-blacklist1.png

The ``--blackListFileName`` option excludes signal from affected regions.
The Rust-backed tools take one BED file and merge overlapping intervals.
BED endpoints are half-open, so an interval ending at coordinate 100
excludes bases up to 99.

Coverage and bigWig comparison tracks mask any bin that overlaps the
blacklist. A masked bin keeps its span, appearing as NaN in bedGraph or
as an uncovered span in bigWig. BAM filtering also excludes alignments
whose reference spans overlap the blacklist. BAM normalization counts
eligible reads, and BPM uses the sum of eligible bin counts across the
full input.

``computeMatrix`` and ``multiBigwigSummary BED-file`` use the unmasked
portion of each feature and keep its row. A bin or region wholly covered
by the blacklist is missing. ``multiBamSummary BED-file`` keeps rows for
blacklisted regions and reports missing counts when their selected bases
are fully masked. Separate filters such as ``computeMatrix --skipZeros``
can still remove rows.
