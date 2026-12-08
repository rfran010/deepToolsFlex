Installing and updating deepToolsFlex
======================================

The recommended installation is an editable checkout in a dedicated conda environment.
This exposes Python edits immediately while retaining the compiler needed for Rust changes.
Do not install official deepTools and deepToolsFlex into the same environment: both
provide the ``deeptools`` namespace, compiled extension, and tool executables.

Automated installation
----------------------

For the public repository:

.. code:: bash

   git clone https://github.com/rfran010/deepToolsFlex.git
   cd deepToolsFlex
   bash scripts/install_deeptools_flex.sh --repo-dir "$PWD"
   conda activate deeptools-flex

For a private repository, authenticate using SSH or HTTPS:

.. code:: bash

   git clone git@github.com:rfran010/deepToolsFlex.git
   cd deepToolsFlex
   bash scripts/install_deeptools_flex.sh --repo-dir "$PWD"

The script creates ``deeptools-flex`` with Python, pip, Rust, maturin, libclang/clang,
HTSlib, zlib, OpenSSL, and pkg-config. It stores the checkout, remote, branch, and build
variables through ``conda env config vars``, then runs ``python -m pip install -e``.
The stored checkout path is absolute, including when ``--repo-dir`` is relative.
For an existing checkout, switch to the requested branch explicitly before running
the installer. A detached HEAD or tracked local changes are rejected.

Installer configuration
^^^^^^^^^^^^^^^^^^^^^^^

================  ==================================  =============================
Option            Environment variable                Default
================  ==================================  =============================
``--env``         ``DEEPTOOLS_FLEX_ENV_NAME``          ``deeptools-flex``
``--repo-url``    ``DEEPTOOLS_FLEX_REPO_URL``          public HTTPS URL
``--repo-dir``    ``DEEPTOOLS_FLEX_REPO_DIR``          ``./deepToolsFlex``
``--branch``      ``DEEPTOOLS_FLEX_BRANCH``            checked-out/default branch
``--python``      ``DEEPTOOLS_FLEX_PYTHON``            ``3.12``
``--packages``    ``DEEPTOOLS_FLEX_CONDA_PACKAGES``    no extra packages
================  ==================================  =============================

For example: ``bash scripts/install_deeptools_flex.sh --env my-flex --repo-dir "$PWD"
--branch feat/my-work --packages "samtools bedtools"``.

Updating
--------

Run ``deepToolsFlex update`` from any directory in the activated environment. It performs a
fast-forward-only pull in the checkout saved at installation. For manual editable installs
and older installs with a relative saved path, the updater uses the checkout supplying the
imported package. Editable Python changes require no rebuild. Changes to Rust sources, Cargo files, or
``pyproject.toml`` trigger ``python -m pip install -e`` automatically. Use ``--reinstall``
to force this, or ``--repo``, ``--remote``, and ``--branch`` to override configured values.
The requested branch must match the checked-out branch. The updater pulls that
branch from the selected remote and refuses tracked local changes. A per-environment
checkpoint records successful updates so a failed rebuild is retried on the next
invocation, even if there are no new commits. Older installs without a checkpoint
rebuild once to establish it.

Manual equivalent
-----------------

.. code:: bash

   conda create -n deeptools-flex -c conda-forge -c bioconda \
       python=3.12 pip 'rust>=1.88,<1.98' 'maturin>=1,<2' \
       'libclang<22' 'clangdev<22' 'htslib<=1.19' zlib openssl pkg-config
   conda activate deeptools-flex
   python -m pip install -e .

Alternative development usage with Pixi
---------------------------------------

Pixi remains an alternative pinned development/CI workflow: ``pixi install``,
``pixi run build``, ``pixi run test``, and ``pixi run docs``.

Legacy upstream installation
----------------------------

Original deepTools pip, conda, uv, pipx, Pixi-global, source-build, and Galaxy instructions
are retained in :doc:`legacy_installation`. They may not install the custom feature set.
