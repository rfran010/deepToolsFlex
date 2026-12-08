"""Update an editable deepToolsFlex checkout."""

import argparse
import hashlib
import os
import subprocess
import sys
import tempfile
from pathlib import Path

RUST_PATHS = ("Cargo.toml", "Cargo.lock", "src/")
REINSTALL_PATHS = (*RUST_PATHS, "pyproject.toml", "build.rs", "pydeeptools/deeptools/__init__.py")


def _git(repo, *args):
    return subprocess.run(
        ["git", "-C", str(repo), *args], check=True, text=True,
        capture_output=True,
    ).stdout.strip()


def _changed_paths(repo, before, after):
    if before == after:
        return []
    return _git(repo, "diff", "--name-only", "--no-renames", before, after).splitlines()


def _requires_reinstall(paths):
    return any(path == prefix or path.startswith(prefix) for path in paths for prefix in REINSTALL_PATHS)


def _checkout_path(repo):
    if repo:
        return Path(repo).expanduser().resolve()

    configured = os.environ.get("DEEPTOOLS_FLEX_REPO")
    if configured:
        configured = Path(configured).expanduser()
        if configured.is_absolute():
            return configured.resolve()

    # Editable installs import this module directly from the source checkout.
    package_dir = Path(__file__).resolve().parent
    source_dir = package_dir.parent
    if source_dir.name == "pydeeptools" and (source_dir.parent / ".git").exists():
        return source_dir.parent

    raise RuntimeError(
        "Cannot locate the installed checkout. Set DEEPTOOLS_FLEX_REPO to its "
        "absolute path or pass --repo."
    )


def _state_path(repo):
    # One build checkpoint per environment and source checkout.
    key = hashlib.sha256(os.fsencode(repo)).hexdigest()
    return Path(sys.prefix) / "share" / "deeptoolsflex" / "updates" / key


def _record_revision(path, revision):
    path.parent.mkdir(parents=True, exist_ok=True)
    # Atomic replacement avoids leaving a partially written checkpoint.
    with tempfile.NamedTemporaryFile(mode="w", dir=path.parent, delete=False) as handle:
        temporary = Path(handle.name)
        handle.write(revision + "\n")
    try:
        temporary.replace(path)
    finally:
        temporary.unlink(missing_ok=True)


def update_checkout(repo=None, remote=None, branch=None, reinstall=False):
    repo = _checkout_path(repo)
    remote = remote or os.environ.get("DEEPTOOLS_FLEX_REMOTE", "origin")
    branch = branch or os.environ.get("DEEPTOOLS_FLEX_BRANCH")
    if not (repo / ".git").exists() or Path(_git(repo, "rev-parse", "--show-toplevel")).resolve() != repo:
        raise RuntimeError(f"{repo} is not a Git checkout root; set DEEPTOOLS_FLEX_REPO or use --repo")
    current_branch = _git(repo, "branch", "--show-current")
    if not current_branch:
        raise RuntimeError("Cannot update a detached HEAD; switch to a branch first.")
    if branch and branch != current_branch:
        raise RuntimeError(f"Configured branch {branch!r} differs from checked-out branch {current_branch!r}.")
    if _git(repo, "status", "--porcelain", "--untracked-files=no"):
        raise RuntimeError("Commit or stash tracked checkout changes before updating.")
    before = _git(repo, "rev-parse", "HEAD")
    state = _state_path(repo)
    installed = state.read_text().strip() if state.exists() else None
    _git(repo, "pull", "--ff-only", "--", remote, branch or current_branch)
    after = _git(repo, "rev-parse", "HEAD")
    changed = _changed_paths(repo, before, after)
    # Missing/invalid checkpoints trigger a conservative rebuild. Compare with
    # the last successful update, not merely the most recent pull.
    did_reinstall = reinstall or not installed
    if not did_reinstall:
        try:
            did_reinstall = _requires_reinstall(_changed_paths(repo, installed, after))
        except subprocess.CalledProcessError:
            did_reinstall = True
    if did_reinstall:
        # A failed or interrupted reinstall must leave no successful checkpoint.
        state.unlink(missing_ok=True)
        subprocess.run([sys.executable, "-m", "pip", "install", "-e", str(repo)], check=True)
    _record_revision(state, after)
    return before, after, changed, did_reinstall


def main(args=None):
    parser = argparse.ArgumentParser(description="Update an editable deepToolsFlex checkout.")
    parser.add_argument(
        "--repo", help="Checkout path. Defaults to the absolute DEEPTOOLS_FLEX_REPO "
        "path or the source checkout of the editable install.",
    )
    parser.add_argument("--remote", help="Git remote; defaults to DEEPTOOLS_FLEX_REMOTE or origin.")
    parser.add_argument("--branch", help="Branch; defaults to DEEPTOOLS_FLEX_BRANCH or the checked-out branch.")
    parser.add_argument("--reinstall", action="store_true", help="Reinstall even if no build metadata or Rust files changed.")
    options = parser.parse_args(args)
    try:
        before, after, changed, reinstalled = update_checkout(
            options.repo, options.remote, options.branch, options.reinstall)
    except (RuntimeError, OSError, subprocess.CalledProcessError) as error:
        parser.error(f"{error}. If a rebuild failed, rerun the update or use --reinstall.")
    if before == after:
        print("deepToolsFlex is already up to date.")
    else:
        print(f"Updated deepToolsFlex from {before[:8]} to {after[:8]} ({len(changed)} files changed).")
    print("Reinstalled editable package." if reinstalled else "Python edits are active through the editable install; reinstall not required.")
