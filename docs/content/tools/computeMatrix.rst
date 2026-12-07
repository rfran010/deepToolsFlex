:orphan:

computeMatrix
=============

.. contents:: 
    :local:

.. argparse::
   :ref: deeptools.computeMatrix2.parse_arguments
   :prog: computeMatrix
   :nodefault:

.. note:: As of deepTools 4.0.0, ``computeMatrix`` uses a new Rust-backed core. Region files (BED/GTF) and ``--blackListFileName`` may be gzip-compressed, and blacklist filtering is done at base-pair resolution rather than by rejecting whole genomic chunks.

The first input bigWig defines the chromosome names and lengths used for region selection.
If a retained region's chromosome is absent from a later bigWig, ``computeMatrix`` warns
once per affected file and chromosome and treats the signal from that file as missing.
With ``--missingDataAsZero``, the missing bins from that track contribute zeros.

BED input may contain any number of tab-separated columns as long as chromosome, start, and end are present. Column 4 is used as the region name when it is not a strand marker; otherwise a ``RegN`` placeholder is generated. Strand markers (``+`` or ``-``) are recognized in columns 4, 5, or 6 and records are normalized internally to BED6, with ``.`` placeholders for missing names or scores. When ``--metagene`` requests exon/block behavior, BED input must instead be a valid, exactly 12-column BED12 record; its numeric, strand, RGB, block-count, block-size, and block-start fields are validated.

Details
^^^^^^^

``computeMatrix`` has two main modes of use:

* for computing the signal distribution **relative to a point** (``reference-point``), e.g., the beginning or end of each genomic region
* for computing the signal **over a set of regions** (``scale-regions``) where all regions are scaled to the same size

Region inputs accept ``--regions`` as an alias for ``--regionsFileName`` (and ``-R``).
The ``regions`` header is likewise accepted in a parameter table.
Use ``--regionsLabel`` or a ``regionsLabel`` manifest column to store one label
per input region file in the matrix. The plotters inherit these labels. Labels
may repeat; region groups and their boundaries remain independent.

.. image:: ../../images/computeMatrix_modes.png

``computeMatrix`` is tightly connected to ``plotHeatmap`` and ``plotProfile``: it takes the values of all the signal files and all genomic regions that you would like to plot and computes the corresponding data matrix.

Tool defaults can be loaded with ``--config`` and sample/region arguments can be supplied
from YAML, JSON, or a header-based table with ``--fileParameters``. See
:doc:`../deeptoolsflex_features` for precedence, header normalization, blank-cell handling,
relative paths, and complete templates.

Replicates and stranded signal
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The signal interfaces are alternatives and cannot be combined in one command:

* ``-S/--scoreFileName`` is the legacy unstranded interface. Every path is one
  displayed sample; it does not group comma-separated replicates.
* ``--signal`` is the replicate-aware unstranded interface. Every space-separated
  argument is one biological sample, and comma-separated paths within it are
  replicates.
* ``--signalPlus`` and ``--signalMinus`` form the replicate-aware stranded
  interface. Corresponding positions describe the plus and minus tracks for one
  biological sample and enable sense/antisense mapping.

Thus ``--signal`` replaces ``--scoreFileName`` when replicate grouping or internal
path expansion is desired; it is not an additional signal source. Separate biological
samples with spaces and replicates within a sample with commas. Path expansion is performed by
``computeMatrix`` itself, so quoted glob patterns, ``~``, and environment
variables do not depend on shell expansion::

    computeMatrix reference-point \
        -R genes.bed \
        --signal 'sample1_rep*.bw' sample2_rep1.bw,sample2_rep2.bw \
        --replicateSummary mean \
        -o matrix.gz

When ``--samplesLabel`` is omitted, ``--replicateLabels auto`` (the default)
derives one label from all replicate paths in each biological sample. Auto uses
``smart`` mode: technical tokens and file extensions such as CPM, RPM, RPKM,
FPKM, TPM, FC, LFC, log2FC, bigWig, BAM, BED, bedGraph, and related variants
are removed case-insensitively; replicate prefixes are compacted; and prefixes
or suffixes common across all biological samples are removed while preserving
condition-specific text. Explicit ``--samplesLabel`` values are used unchanged
unless ``--replicateSummary none`` expands one source sample into multiple
replicate samples; in that case one source label is expanded as ``_rep1``,
``_rep2``, and so on. An already-expanded label list is preserved unchanged.

Other ``--replicateLabels`` modes are available:

* ``first`` or ``last`` uses the corresponding replicate filename.
* ``seq`` generates ``Sample1``, ``Sample2``, and so on.
* ``cat`` concatenates every replicate filename.
* ``merge`` merges filenames positionally and joins distinct components with
  ``+`` while retaining shared structure.
* ``common`` retains only components common to every replicate in a sample.
* ``smart`` performs the compact technical-token and cross-sample reduction
  used by ``auto``.

For stranded input, plus and minus files at the same sample position contribute
to the same biological label before optional ``_sense`` and ``_antisense``
suffixes are added.

Use ``--signalPlus`` and ``--signalMinus`` for strand-specific bigWigs. In
the absence of ``--sense`` or ``--antisense``, replicates are first combined
with ``--replicateSummary`` (mean by default), then the summarized plus and
minus tracks are combined with ``--strandSummary`` (sum by default). Thus the
default represents the total signal across both strands without weighting a
strand by its replicate count. Unequal plus/minus replicate counts are allowed
but produce a warning, with an additional warning about weighting when
replicates are summed.

Set ``--replicateSummary none`` to emit every comma-separated replicate as an
independent matrix sample, equivalent to supplying those files as separate
space-separated samples. For stranded inputs, plus and minus replicates are
paired by their comma-separated position; an unmatched replicate receives a
missing opposite strand. Sense/antisense expansion is then applied to every
replicate pair. Replicate-label modes operate on the expanded singleton
samples, while source-level explicit labels gain ``_repN`` suffixes. Replicate
variation cannot be calculated in this mode because no replicates remain
within an output sample.

With ``--sense``, plus signal is assigned to plus-strand regions and minus
signal to minus-strand regions. ``--antisense`` performs the opposite mapping
and writes its signal as negative values. If both flags are present, each
biological sample produces separate ``<label>_sense`` and
``<label>_antisense`` matrix samples. A missing plus or minus input is allowed;
use the whole-sample placeholder ``none`` to preserve positional pairing, and
regions requiring the absent strand receive missing values. Unstranded ``.``
regions are skipped with a warning when either directional mode is used.

.. note::
   With ``--metagene``, exon/block splicing is applied only within the
   annotated region of interest. Upstream and downstream flanking sequence is
   kept in genomic coordinates and is not spliced at boundaries outside that
   region. Consequently, sense/antisense profiles can retain boundary-related
   structure in the flanks; for example, antisense signal from a divergent
   promoter can still show exon-boundary features.

``--absoluteValues auto`` (the default) converts an all-negative input track
to magnitudes, preserves an all-positive track, and preserves a mixed-sign
track with a warning. ``always`` forces magnitudes and ``never`` preserves
input signs; ``--absolutelyNot`` is a shorthand for ``never``. Plus tracks
containing negative values and mixed-sign minus tracks also produce diagnostic
warnings. Antisense output is negated by default; ``--noNegation`` disables
that final step.

``--transform`` can apply ``log2``, ``log10``, ``zscore``, or 0--100
``minmax`` scaling before replicate and strand aggregation. Use
``--transform-pseudocount`` for logarithmic transforms and
``--transform-scope local|global`` to choose per-sample or pooled statistics.
Sense output is zero-anchored and non-negative; antisense output is
zero-anchored and non-positive unless ``--noNegation`` is used. The transform
settings and sample kinds are stored in the matrix header so plotting tools can
avoid ambiguous suffix-based interpretation and warn before a second transform.

``--replicateVariation sd`` or ``--replicateVariation sem`` writes a matching
matrix containing the per-bin sample standard deviation or standard error.
Every directional output track group must contain at least two replicates. For
combined plus/minus samples, strand replicates are treated as independent
observations for variation, and at least two total observations are required.
Use
``--outFileNameVariation`` to choose its path; otherwise the companion path is
``<outFileName>.variation.gz``.

See :doc:`plotHeatmap` and :doc:`plotProfile` for example plots.

.. image:: ../../images/computeMatrix_overview.png

In addition to generating the intermediate, gzipped file for ``plotHeatmap`` and ``plotProfile``, ``computeMatrix`` can also be used to simply output the values underlying the heatmap or to **filter and sort BED files** using, for example, the ``--skipZeros`` and the ``--sortUsing`` parameters.

The following tables summarizes the kinds of optional outputs that are available with the three tools.

+-----------------------------------+--------------------------------+-------------------+-----------------+-----------------+
|  **optional output type**         | **command**                    | **computeMatrix** | **plotHeatmap** | **plotProfile** |
+-----------------------------------+--------------------------------+-------------------+-----------------+-----------------+
| values underlying the heatmap     | ``--outFileNameMatrix``        | yes               | yes             | no              |
+-----------------------------------+--------------------------------+-------------------+-----------------+-----------------+
| replicate variation matrix        | ``--outFileNameVariation``     | yes               | no              | no              |
+-----------------------------------+--------------------------------+-------------------+-----------------+-----------------+
| values underlying the profile     | ``--outFileNameData``          | no                | yes             | yes             |
+-----------------------------------+--------------------------------+-------------------+-----------------+-----------------+
| sorted and/or filtered regions    | ``--outFileSortedRegions``     | yes               | yes             | yes             |
+-----------------------------------+--------------------------------+-------------------+-----------------+-----------------+

.. tip:: ``computeMatrix`` can use multiple threads (``-p`` option), which significantly decreases the time for calculating the values.

.. attention::
   As of version 3.0, computeMatrix produces output with labels present for each sample. Matrices produced with that or later versions can not be used with older versions of ``plotHeatmap`` or any other deepTools program.

.. note::
   ``computeMatrix`` will properly handle strand information if your BED file includes that column (GTF files always include strand). For the ``--metagene`` option to work, you will need either a BED12 (including columns 11 and 12) or a GTF file as input. GFF is NOT the same as GTF format!

Examples
^^^^^^^^

The following examples should give you an idea of some of the most often used settings for ``computeMatrix``. As you can see, ``computeMatrix`` offers myriad tweaks and may turn out to be more useful to you than "just" to calculate heatmap matrices.

Example 1: single input files (reference-point mode)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Here, we start with a single :ref:`bigWig` and a single :ref:`BED` file, i.e., ``computeMatrix`` will:

1. take the beginning of the regions specified in the BED file
2. add the values indicated with ``--beforeRegionStartLength`` (``-b``) and ``--afterRegionStartLength`` (``-a``)
3. split the resulting region up into 50 bp bins (can be changed via (``--binSize``)
4. calculate the mean score based on the scores given in the bigWig file (the kind of score can be changed via ``--averageTypeBins``)
5. write out the values where each row corresponds to one region in the BED file (note that you can, for example, skip regions with zero coverage; sorting is also possible)

.. code:: bash

    $ computeMatrix reference-point \ # choose the mode
           --referencePoint TSS \ # alternatives: TES, center
           -b 3000 -a 10000 \ # define the region you are interested in
           -R testFiles/genes.bed \
           -S testFiles/log2ratio_H3K4Me3_chr19.bw  \
           --skipZeros \
           -o matrix1_H3K4me3_l2r_TSS.gz \ # to be used with plotHeatmap and plotProfile
           --outFileSortedRegions regions1_H3K4me3_l2r_genes.bed
           
Let's have a closer look at the regions' output:

.. code:: bash

    $ wc -l testFiles/genes.bed # original file
       18257 testFiles/genes.bed
    $ wc -l regions1_H3K4me3_l2r_genes.bed # file generated by computeMatrix
       12423 regions1_H3K4me3_l2r_genes.bed

As you can see, the number of regions is drastically reduced. The remaining genes happen to be the ones on chromosome 19 for which there was at least one overlapping read. This makes sense since the bigWig file used above only contained reads for chromosome 19.

.. code:: bash

    # the original file contained genes for chr.19 and chr.X
    $ cut -f 1 testFiles/genes.bed | sort | uniq -c 
        12439 19
        5818 X

    # the regions used for the computation of the matrix for the heatmap are all located on chr.19 due to the --skipZeros setting (see above)
    $ cut -f 1 regions1_H3K4me3_l2r_genes.bed | sort | uniq -c
        1 #genes
        12422 19


Example 2: multiple input files (scale-regions mode)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. code:: bash

    $ deepTools2.0/bin/computeMatrix scale-regions \
      -R genes_chr19_firstHalf.bed genes_chr19_secondHalf.bed \ # separate multiple files with spaces
      -S testFiles/log2ratio_*.bw  \ or use the wild card approach
      -b 3000 -a 3000 \
      --regionBodyLength 5000 \
      --skipZeros -o matrix2_multipleBW_l2r_twoGroups_scaled.gz \
      --outFileNameMatrix matrix2_multipleBW_l2r_twoGroups_scaled.tab \
      --outFileSortedRegions regions2_multipleBW_l2r_twoGroups_genes.bed


Note that the reported regions will have the same coordinates as the ones in the originally supplied file, not the region that was used for the heatmap matrix.

The groups of regions supplied by two individual files will be merged into one:

.. code:: bash

    $ head -n 2 regions2_multipleBW_l2r_twoGroups_genes.bed 
    19	60104	70951	ENST00000592209	0.0	-	genes_chr19_firstHalf
    19	60950	70966	ENST00000606728	0.0	-	genes_chr19_firstHalf
    
    $ tail -n 3 regions2_multipleBW_l2r_twoGroups_genes.bed 
    19	59108549	59110722	ENST00000596427	0.0	-	genes_chr19_secondHalf
    19	59110333	59110802	ENST00000464061	0.0	+	genes_chr19_secondHalf
    #genes_chr19_secondHalf
    
    
.. tip:: **More examples** can be found in our `Gallery <https://deeptools.readthedocs.io/en/latest/content/example_gallery.html#normalized-chip-seq-signals-and-peak-regions>`_.
