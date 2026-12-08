# deepToolsFlex

deepToolsFlex is a customized deepTools 4.1.0 fork for flexible stranded-signal analysis,
replicate-aware matrix generation, configurable transformations, and compatible classic
plot rendering. Existing deepTools command names and matrix workflows remain available.

> **Development-fork disclaimer:** deepToolsFlex is derived independently from the
> original deepTools project. The original deepTools authors and maintainers are not
> affiliated with, responsible for, or endorsing this development version.

Key additions include plus/minus bigWig inputs with sense and antisense mapping; replicate
summaries, labels, and SD/SEM matrices; signal transformations; flexible BED normalization;
classic deepTools 3.5.6 rendering; smarter labels; and configurable or tabular bulk inputs.

See [deepToolsFlex features](docs/content/deeptoolsflex_features.rst) for detailed behavior,
option interactions, and templates. Upstream documentation remains where still applicable.

## Recommended installation

Install deepToolsFlex in a separate environment from official deepTools. Both
provide the `deeptools` Python namespace, compiled extension, and tool executables.

```bash
git clone https://github.com/rfran010/deepToolsFlex.git
cd deepToolsFlex
bash scripts/install_deeptools_flex.sh
conda activate deeptools-flex
```

For a private repository, clone with authenticated HTTPS or SSH instead:

```bash
git clone git@github.com:rfran010/deepToolsFlex.git
cd deepToolsFlex
bash scripts/install_deeptools_flex.sh
```

The installer uses the checkout containing the script and installs the package into the
conda environment. Run `deepToolsFlex update` from any directory to pull and install a new
revision, including Python-only changes. Rerun the updater after a failed install, or use
`deepToolsFlex update --reinstall` to force installation of the current revision.

See the complete [installation guide](docs/content/installation.rst), including installer
configuration and alternative Pixi usage. Original upstream methods are retained in the
[legacy installation guide](docs/content/legacy_installation.rst).

## Compatibility and citation

The `deeptools` Python import namespace and original executable names remain compatible.
The shared help page is available as `deepTools --help` or `deepToolsFlex --help`.

*__Important:__* Install deepToolsFlex in a separate environment from official deepTools. Both packages share the same Python import namespace and executable names, and installing them in the same environment may result in conflicts, overwritten files, or unexpected behavior.


Please cite the upstream work on which this development version is based:

- Deboutte W et al. *deepTools4: Faster, Scalable, and Modernized Genomic Data Analysis.*
  bioRxiv (2026). PMID: not assigned (preprint). DOI: 10.64898/2026.11.11.765524.
- Ramírez F et al. *deepTools2: a next generation web server for deep-sequencing data
  analysis.* Nucleic Acids Research 44:W160–W165 (2016). PMID: 27079975.
  DOI: 10.1093/nar/gkw257.


You can also record the deepToolsFlex commit/version used for customized analyses.

Versions follow `X.Y.Z+flex.N`, where `X.Y.Z` identifies the upstream deepTools version and `N` identifies the deepToolsFlex revision.
