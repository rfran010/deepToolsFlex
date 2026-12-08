Installing and updating deepToolsFlex
======================================

The recommended installation builds the package from a checkout and installs it into a
dedicated conda environment. The environment includes the compiler needed for updates.
Do not install official deepTools and deepToolsFlex into the same environment: both
provide the ``deeptools`` namespace, compiled extension, and tool executables.

Automated installation
----------------------

For the public repository:

.. code:: bash

   git clone https://github.com/rfran010/deepToolsFlex.git
   cd deepToolsFlex
   bash scripts/install_deeptools_flex.sh
   conda activate deeptools-flex

For a private repository, authenticate using SSH or HTTPS:

.. code:: bash

   git clone git@github.com:rfran010/deepToolsFlex.git
   cd deepToolsFlex
   bash scripts/install_deeptools_flex.sh

The script creates ``deeptools-flex`` with Python, pip, Rust, maturin, libclang/clang,
HTSlib, zlib, OpenSSL, and pkg-config. It stores the checkout, remote, branch, and build
variables through ``conda env config vars``, then runs ``python -m pip install`` on the
checkout. By default, it uses the parent of the script's directory. Use ``--repo-dir``
when running a copy of the script outside the checkout. ``--repo-dir`` takes precedence
over ``DEEPTOOLS_FLEX_REPO_DIR``. Relative overrides resolve from the directory where
you invoke the script. The stored checkout path is absolute.
For an existing checkout, switch to the requested branch explicitly before running
the installer. A detached HEAD or tracked local changes are rejected.

Installer configuration
^^^^^^^^^^^^^^^^^^^^^^^

================  ==================================  =============================
Option            Environment variable                Default
================  ==================================  =============================
``--env``         ``DEEPTOOLS_FLEX_ENV_NAME``          ``deeptools-flex``
``--repo-url``    ``DEEPTOOLS_FLEX_REPO_URL``          public HTTPS URL
``--repo-dir``    ``DEEPTOOLS_FLEX_REPO_DIR``          based on script location
``--branch``      ``DEEPTOOLS_FLEX_BRANCH``            checked-out/default branch
``--python``      ``DEEPTOOLS_FLEX_PYTHON``            ``3.12``
``--packages``    ``DEEPTOOLS_FLEX_CONDA_PACKAGES``    no extra packages
================  ==================================  =============================

For example: ``bash scripts/install_deeptools_flex.sh --env my-flex --repo-dir "$PWD"
--branch feat/my-work --packages "samtools bedtools"``.

Updating
--------

Run ``deepToolsFlex update`` from any directory in the activated environment. It performs a
fast-forward-only pull in the checkout saved at installation. If the checkout revision
differs from the last successful install, the updater rebuilds and installs the package.
This includes Python-only changes and revisions with the same package version. Use
``--reinstall`` to force installation, or ``--repo``, ``--remote``, and ``--branch`` to
override configured values. The updater builds a wheel and reinstalls only deepToolsFlex
when its dependency declarations match the installed package. If they differ, pip also
resolves dependencies.
The requested branch must match the checked-out branch. The updater pulls that
branch from the selected remote and refuses tracked local changes. A per-environment
checkpoint records the checkout and revision last installed successfully, so switching
checkouts triggers an install even when both have the same commit. A failed rebuild is
retried on the next invocation, even if there are no new commits. Older installs without
a checkpoint rebuild once to establish it.

To migrate an existing editable install, activate its environment and run
``deepToolsFlex update``. If the first invocation used the older updater to pull the new
code, run it again to install the package into the environment. If the saved checkout
path is missing or relative, set ``DEEPTOOLS_FLEX_REPO`` to the absolute checkout path
so future updates can find it after migration.

Manual equivalent
-----------------

.. code:: bash

   conda create -n deeptools-flex -c conda-forge -c bioconda \
       python=3.12 pip 'rust>=1.88,<1.98' 'maturin>=1,<2' \
       'libclang<22' 'clangdev<22' 'htslib<=1.19' zlib openssl pkg-config
   conda activate deeptools-flex
   conda env config vars set DEEPTOOLS_FLEX_REPO="$PWD" \
       LIBCLANG_PATH="$CONDA_PREFIX/lib" OPENSSL_NO_VENDOR=1 OPENSSL_DIR="$CONDA_PREFIX"
   conda deactivate
   conda activate deeptools-flex
   python -m pip install "$DEEPTOOLS_FLEX_REPO"

Alternative development usage with Pixi
---------------------------------------

Pixi remains an alternative pinned development/CI workflow: ``pixi install``,
``pixi run build``, ``pixi run test``, and ``pixi run docs``.

Legacy upstream installation
----------------------------

Original deepTools pip, conda, uv, pipx, Pixi-global, source-build, and Galaxy instructions
are retained in :doc:`legacy_installation`. They may not install the custom feature set.
