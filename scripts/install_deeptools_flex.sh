#!/usr/bin/env bash
set -euo pipefail

ENV_NAME="${DEEPTOOLS_FLEX_ENV_NAME:-deeptools-flex}"
REPO_URL="${DEEPTOOLS_FLEX_REPO_URL:-https://github.com/rfran010/deepToolsFlex.git}"
REPO_DIR="${DEEPTOOLS_FLEX_REPO_DIR:-}"
BRANCH="${DEEPTOOLS_FLEX_BRANCH:-}"
PYTHON_VERSION="${DEEPTOOLS_FLEX_PYTHON:-3.12}"
CONDA_EXE_NAME="${CONDA_EXE:-conda}"
EXTRA_PACKAGES="${DEEPTOOLS_FLEX_CONDA_PACKAGES:-}"

usage() {
    echo "Usage: $0 [--env NAME] [--repo-url URL] [--repo-dir PATH] [--branch NAME] [--python VERSION] [--packages 'PKG ...']"
    echo "Checkout defaults to DEEPTOOLS_FLEX_REPO_DIR, the checkout containing this script, or deepToolsFlex beside a standalone script."
}

while [[ $# -gt 0 ]]; do
    case "$1" in
        --env) ENV_NAME="$2"; shift 2 ;;
        --repo-url) REPO_URL="$2"; shift 2 ;;
        --repo-dir) REPO_DIR="$2"; shift 2 ;;
        --branch) BRANCH="$2"; shift 2 ;;
        --python) PYTHON_VERSION="$2"; shift 2 ;;
        --packages) EXTRA_PACKAGES="$2"; shift 2 ;;
        -h|--help) usage; exit 0 ;;
        *) echo "Unknown option: $1" >&2; usage >&2; exit 2 ;;
    esac
done

if [[ -z "$REPO_DIR" ]]; then
    SCRIPT_DIR="$(CDPATH= cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)"
    CHECKOUT_DIR="$(dirname -- "$SCRIPT_DIR")"
    if [[ -e "$CHECKOUT_DIR/.git" && -f "$CHECKOUT_DIR/pyproject.toml" && -f "$CHECKOUT_DIR/Cargo.toml" ]]; then
        REPO_DIR="$CHECKOUT_DIR"
    else
        REPO_DIR="$SCRIPT_DIR/deepToolsFlex"
    fi
fi

if [[ ! -e "$REPO_DIR/.git" ]]; then
    if [[ -n "$BRANCH" ]]; then
        git clone --branch "$BRANCH" "$REPO_URL" "$REPO_DIR"
    else
        git clone "$REPO_URL" "$REPO_DIR"
    fi
fi
REPO_DIR="$(CDPATH= cd -- "$REPO_DIR" && pwd -P)"
if [[ "$(git -C "$REPO_DIR" rev-parse --show-toplevel)" != "$REPO_DIR" ]]; then
    echo "Not a Git checkout root: $REPO_DIR" >&2
    exit 1
fi
CURRENT_BRANCH="$(git -C "$REPO_DIR" branch --show-current)"
if [[ -z "$CURRENT_BRANCH" ]]; then
    echo "Cannot configure updates for a detached HEAD; switch to a branch first." >&2
    exit 1
fi
if [[ -n "$BRANCH" && "$BRANCH" != "$CURRENT_BRANCH" ]]; then
    echo "Requested branch '$BRANCH' differs from checked-out branch '$CURRENT_BRANCH'. Switch branches explicitly before installing." >&2
    exit 1
fi
BRANCH="$CURRENT_BRANCH"
git -C "$REPO_DIR" remote get-url origin >/dev/null
if [[ -n "$(git -C "$REPO_DIR" status --porcelain --untracked-files=no)" ]]; then
    echo "Commit or stash tracked checkout changes before installing." >&2
    exit 1
fi

read -r -a OPTIONAL_PACKAGES <<< "$EXTRA_PACKAGES"
"$CONDA_EXE_NAME" create -y -n "$ENV_NAME" -c conda-forge -c bioconda \
    "python=$PYTHON_VERSION" pip "rust>=1.88,<1.98" "maturin>=1,<2" \
    "libclang<22" "clangdev<22" "htslib<=1.19" zlib openssl pkg-config \
    "${OPTIONAL_PACKAGES[@]}"

ENV_PREFIX="$("$CONDA_EXE_NAME" run -n "$ENV_NAME" python -c 'import sys; print(sys.prefix)')"
"$CONDA_EXE_NAME" env config vars set -n "$ENV_NAME" \
    DEEPTOOLS_FLEX_REPO="$REPO_DIR" \
    DEEPTOOLS_FLEX_REMOTE="origin" \
    DEEPTOOLS_FLEX_BRANCH="$BRANCH" \
    LIBCLANG_PATH="$ENV_PREFIX/lib" \
    OPENSSL_NO_VENDOR="1" \
    OPENSSL_DIR="$ENV_PREFIX"
REVISION="$(git -C "$REPO_DIR" rev-parse HEAD)"
"$CONDA_EXE_NAME" run -n "$ENV_NAME" python -m pip install "$REPO_DIR"

# Record a successful initial installation for the updater.
"$CONDA_EXE_NAME" run -n "$ENV_NAME" python -c \
    'from deeptools.update import _checkout_path, _record_revision, _state_path; import sys; _record_revision(_state_path(_checkout_path(sys.argv[1])), sys.argv[2])' \
    "$REPO_DIR" "$REVISION"

echo "Installed deepToolsFlex in conda environment '$ENV_NAME'."
echo "Activate with: conda activate $ENV_NAME"
echo "Update with:   deepToolsFlex update"
