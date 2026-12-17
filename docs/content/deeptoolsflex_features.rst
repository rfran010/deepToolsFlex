deepToolsFlex features and configuration
========================================

deepToolsFlex extends deepTools 4.1.0 while preserving command names, the ``deeptools``
Python namespace, matrix format, and ordinary unstranded workflows.

Configuration defaults
----------------------

``computeMatrix``, ``plotHeatmap``, and ``plotProfile`` accept ``--config FILE``. YAML or
JSON top-level keys identify tools, and child keys identify long options. Leading ``--`` is
optional; hyphens, underscores, and argparse destination spelling are normalized.

.. code:: yaml

   plotHeatmap:
     truncateLabels: never
     dpi: 200
   plotProfile:
     truncateLabels: smart
   computeMatrix:
     numberOfProcessors: 4
     replicateSummary: mean

Explicit command-line values take precedence. Relative paths resolve from the config file's
directory. See ``examples/config/deeptoolsflex.yaml``.

Bulk file parameters
--------------------

``--fileParameters FILE`` supplies region, signal, label, or
other arguments from YAML, JSON, or a tab-delimited table.

Multiple files can follow one ``--fileParameters`` option, and the option can also be
repeated. Distinct option columns are combined, while repeated multi-value options are
concatenated in file order. Repeated scalar settings use the value from the last file. This
allows signal and region manifests to be maintained separately and mixed as needed.

Table headers are option names: ``signalPlus``, ``--signalPlus``, and ``signal_plus`` are
equivalent. Each non-empty cell is one argument for its column. Comma-separated files in a
cell remain one replicate group. Empty rows and entirely empty columns are ignored. An empty active
signal cell becomes ``none`` to preserve pairing; a blank sample label becomes ``SampleN``.
Relative paths resolve from the manifest directory.
Path expansion is based on each command option's declared file type (plus the signal
options), not on words in the header. Scalar settings such as ``sortRegions`` therefore
remain literal values even though their names contain ``regions``.

.. code:: text

   signalPlus<TAB>signalMinus<TAB>samplesLabel<TAB>regionsFileName
   s1_r1.plus.bw,s1_r2.plus.bw<TAB>s1_r1.minus.bw,s1_r2.minus.bw<TAB>sample1<TAB>genes.bed

Templates are in ``examples/config/file-parameters.{tsv,yaml,json}``. Nested structured
lists represent replicates belonging to one biological sample. CLI values override bulk
values when both supply the same option. A table may contain columns for several tools;
columns that are not options for the current command are ignored. For
example, ``computeMatrix`` ignores a ``scaleGroups`` column, while a later plotting command
can read that column from a compatible plotting manifest. Other columns that also apply to
the plotting command are applied there. A biological ``samplesLabel`` list is expanded when
its length matches the matrix's unique parent indices: each displayed child receives the
parent label plus ``_sense`` or ``_antisense`` from matrix metadata. Already-expanded labels
matching the displayed sample count remain unchanged. Each non-empty cell beneath a relevant
header becomes one argument for that option. Columns are read independently, so they may
contain different numbers of values and rows need not extend through every declared column.
Add a ``regionsLabel`` column to the region manifest passed to ``computeMatrix`` to
store the labels in the matrix. Both plotters read those labels automatically. A
``regionsLabel`` column supplied at plot time overrides the stored labels, and
an explicit ``--regionsLabel`` on the command line takes precedence.

Stranded signals and replicates
-------------------------------

``--scoreFileName``, ``--signal``, and the ``--signalPlus``/``--signalMinus`` pair are
mutually exclusive signal-source interfaces. ``--scoreFileName`` is the legacy unstranded,
one-file-per-sample input. ``--signal`` is its replicate-aware unstranded replacement, while
the plus/minus pair provides replicate-aware stranded inputs for sense/antisense mapping.

``--signal``, ``--signalPlus``, and ``--signalMinus`` use space-separated samples and
comma-separated replicates. ``none`` preserves a missing strand. ``--replicateSummary``
combines replicates by mean or sum; its ``none`` mode instead emits every replicate as an
independent sample. Stranded replicates are paired by comma position before optional
sense/antisense expansion. ``--strandSummary`` combines strand magnitudes. Unequal
replicate counts are allowed with a warning, particularly because sums can be weighted
unevenly; in ``none`` mode an unmatched replicate has a missing opposite strand.

``--sense`` maps plus signal to plus regions and minus signal to minus regions.
``--antisense`` performs the reciprocal mapping and is negative unless negation is disabled.
Together they create separate ``*_sense`` and ``*_antisense`` samples in one matrix.
Unstranded ``.`` regions are skipped for directional mapping with a warning.

Transformations and variation
-----------------------------

Transformations take absolute signal by default. In ``computeMatrix``,
absolute values are taken before binning, and the transform is applied after
replicate and strand summarization. By default, its statistics use all
retained bins across output samples (global). With ``--scaleGroups``, each
sample group has its own pool. NaNs are excluded from those statistics. ``--absolutely-not`` preserves input signs. Mixed-sign inputs and
negative inputs used with ``--absolutely-not`` emit warnings.
The three percent transforms use the observed minimum ``lo`` and maximum
``hi`` for the selected scope.

* ``minmax`` uses ``100 * (x - lo) / (hi - lo)``.
* ``min`` uses ``100 * (x - lo) / lo``. A zero minimum emits a warning for the affected scope. The output is
  missing when the scope also contains nonzero data. An all-zero scope stays zero.
* ``max`` uses ``100 * x / hi``.

``computeMatrix`` and the plotters use explicitly supplied ``--scaleGroups``
for transform statistics by default. Explicit ``--transform-scope local``
or ``global`` overrides that choice. Scope controls automatic log
pseudocounts, z-score statistics, and the extrema used in percent scaling.

Stranded z-scores translate the observed minimum of each displayed
sample to zero and mirror antisense below zero. ``--no-negation`` leaves
ordinary transformed values. ``--replicateVariation sd`` or ``sem`` writes a
per-region, per-bin companion matrix and requires real replicates. It is
incompatible with ``--replicateSummary none``.

Regions and metagene behavior
-----------------------------

Region files may contain arbitrary extra columns once coordinates exist. Names and strands
are detected and normalized to BED6 with ``RegN`` and ``.`` placeholders. BED12 exon logic
is enabled only for valid block fields. With ``--metagene``, boundaries outside the region
of interest are not spliced, so divergent-promoter antisense can retain exon boundaries.
When the chosen GTF identifier (for example, ``gene_name``) occurs at multiple loci,
chromosome and strand keep those loci as independent metagenes instead of joining their
exons.

Signal selection and output
---------------------------

``computeMatrix`` keeps a region when at least one input track has its chromosome.
Standard chromosome aliases such as ``1`` and ``chr1`` are resolved per track.
A chromosome absent from a track emits a warning and contributes missing values
to replicate summaries. ``--missingDataAsZero`` fills gaps within covered
chromosomes. BED ``# label`` separators after region records label the
preceding group.

Matrix thresholds apply to unscaled signal before transformation and antisense
negation. ``--skipZeros`` ignores missing cells and removes rows with no nonzero
scaled raw signal. Signed values that cancel still carry signal. Signal-based
sorting uses the scaled output values. For legacy matrix files, plotting still
honors stored thresholds using their original behavior.

BAM coverage normalization uses genome-wide read counts even with ``--region``.
An explicit ``--scaleFactor`` multiplies the normalization factor. Track z-scores
weight each bedGraph interval by its length, so collapsing adjacent equal bins
leaves the result equivalent.

The Rust-backed tools accept one BED blacklist. BAM filtering excludes
reads whose reference spans overlap a blacklisted interval. Coverage track
bins keep their genomic coordinates and use NaN in bedGraph or an
uncovered interval in bigWig. Matrix and BED summary rows remain eligible.
Blacklisted bases contribute no signal to matrix bins, and a fully
masked bin is missing.

BPM uses the genome-wide sum of eligible unsmoothed bin counts, including
when ``--region`` limits the output.

Compatibility with deepTools 3
------------------------------

``multiBamSummary`` writes float32 values and padded UTF-8 byte rows for
labels in its NPZ archives. Flex plotters also accept the float64 matrices and
Unicode label arrays used in older archives. Scripts reading the archives
directly should decode the label rows and strip trailing NUL bytes.

The current ``plotPCA`` computes sample scores after standardizing features,
with eigenvalues derived from the squared singular values divided by the
number of observations minus one. The 3.5.1 output used feature loadings by
default, so the plotted values and eigenvalues can differ on the same input.
Use ``plotPCA --legacy-loadings`` for the deepTools 3.5.1 orientation,
sample loadings, and squared singular values.

``bamCompare --normalizeUsing`` normalizes each BAM separately and disables
read-count matching. The Rust-backed coverage commands use ``--samFlagExclude 1024``
for BAMs that already have duplicates marked. SES scaling and the retired
``computeGCBias`` and ``correctGCBias`` CLI entries are unavailable in this release.

Plot compatibility and labels
-----------------------------

``plotHeatmap`` and ``plotProfile`` provide ``--classicView`` for deepTools 3-style
rendering, with 1.5-point profile curves. Classic heatmaps use compact panel spacing
and reserve extra room wherever the profile scale labels are visible. Profile
compatibility covers line, fill, error-band, heatmap, and hexbin modes.
``--truncateLabels {always,never,auto,smart}`` remains authoritative in classic mode, using
16 retained characters per 4 cm for samples and regions, followed by ``...`` when truncated.
Replicate labels are separately controlled by ``--replicateLabels``. Explicit
``--samplesLabel`` values win; when individual-replicate mode receives one label per
source sample, it adds ``_repN`` to distinguish the expanded samples.

Independent and grouped plot ranges
-----------------------------------

Automatic heatmap (``z``) and profile (``y``) ranges are global by default. Use
``--scaleGroups local`` for independent panel ranges, or supply one group name per
biological sample (for example, ``--scaleGroups RNA RNA ChIP ChIP``) to pool automatic
ranges within named sets. Source-level group names are expanded across individual
replicates and their derived sense and anti samples. ``--scaleStrands separate`` then
calculates separate automatic ranges for sense and anti signals while retaining those named groups. With
``--perGroup``, scale-group entries instead correspond to region-group panels because all
lines in a panel share an axis. For the same reason, ``--scaleStrands separate`` is ignored
with a warning under ``--perGroup``. Sense/anti-specific bounds are rejected in that layout
because two different bounds cannot be represented on one shared axis.

``--scaleLocal {none,heat,plot,all}`` selectively makes heatmap or profile panels local.
``--scaleMin`` and ``--scaleMax`` provide convenient common bounds for both plot types;
``zMin``, ``zMax``, ``yMin``, and ``yMax`` remain the most specific overrides. Strand-aware
bounds are available as ``--scaleMinSense``, ``--scaleMaxSense``, ``--scaleMinAnti``, and
``--scaleMaxAnti``. Thus ``--scaleMinSense 0 --scaleMaxAnti 0`` explicitly zero-anchors
conventional sense/anti data without imposing sign assumptions on log-fold-change or other
mixed-sign inputs. Every bound accepts a finite number, ``auto``, or ``none``. ``auto`` pools
data according to the selected scale groups; ``none`` leaves that endpoint to each plotting
panel's native Matplotlib autoscaling and can therefore produce panel-specific scales.
Automatically resolved profile endpoints receive an additional 5% headroom so lines and
error bands do not touch the plot boundary. Explicit endpoints, including zero anchors,
remain exact.

Command-line compatibility aliases
----------------------------------

Documentation uses camelCase option names consistently. The following hyphenated aliases
remain accepted for compatibility:

* ``--fileParameters``: ``--file-parameters``
* ``--bulkSupply``: ``--bulk-supply``
* ``--signalPlus``: ``--signal-plus``
* ``--signalMinus``: ``--signal-minus``
* ``--replicateSummary``: ``--replicate-summary``
* ``--strandSummary``: ``--strand-summary``
* ``--absoluteValues``: ``--absolute-values``
* ``--absolutelyNot``: ``--absolutely-not``
* ``--noNegation``: ``--no-negation``
* ``--replicateVariation``: ``--replicate-variation``
* ``--classicView``: ``--classic-view``
* ``--truncateLabels``: ``--truncate-labels``
* ``--replicateLabels``: ``--replicate-labels``
* ``--regionsFileName``: ``--regions``
* ``--scaleGroups``: ``--scale-groups``
* ``--scaleStrands``: ``--scale-strands``
* ``--scaleLocal``: ``--scale-local``
* ``--scaleMin``: ``--scale-min``
* ``--scaleMax``: ``--scale-max``
* ``--scaleMinSense``: ``--scale-min-sense``
* ``--scaleMaxSense``: ``--scale-max-sense``
* ``--scaleMinAnti``: ``--scale-min-anti``
* ``--scaleMaxAnti``: ``--scale-max-anti``
