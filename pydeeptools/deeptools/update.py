"""Update an editable deepToolsFlex checkout."""

import argparse
import os
import subprocess
import sys
from pathlib import Path

RUST_PATHS = ("Cargo.toml", "Cargo.lock", "src/")
REINSTALL_PATHS = (*RUST_PATHS, "pyproject.toml")


def _git(repo, *args):
    return subprocess.run(
        ["git", "-C", str(repo), *args], check=True, text=True,
        capture_output=True,
    ).stdout.strip()


def _changed_paths(repo, before, after):
    if before == after:
        return []
    return _git(repo, "diff", "--name-only", before, after).splitlines()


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


def update_checkout(repo=None, remote=None, branch=None, reinstall=False):
    repo = _checkout_path(repo)
    remote = remote or os.environ.get("DEEPTOOLS_FLEX_REMOTE", "origin")
    branch = branch or os.environ.get("DEEPTOOLS_FLEX_BRANCH")
    if not (repo / ".git").exists():
        raise RuntimeError(f"{repo} is not a Git checkout; set DEEPTOOLS_FLEX_REPO or use --repo")
    before = _git(repo, "rev-parse", "HEAD")
    if branch:
        _git(repo, "pull", "--ff-only", remote, branch)
    else:
        _git(repo, "pull", "--ff-only")
    after = _git(repo, "rev-parse", "HEAD")
    changed = _changed_paths(repo, before, after)
    did_reinstall = reinstall or _requires_reinstall(changed)
    if did_reinstall:
        subprocess.run([sys.executable, "-m", "pip", "install", "-e", str(repo)], check=True)
    return before, after, changed, did_reinstall


def main(args=None):
    parser = argparse.ArgumentParser(description="Update an editable deepToolsFlex checkout.")
    parser.add_argument(
        "--repo", help="Checkout path. Defaults to the absolute DEEPTOOLS_FLEX_REPO "
        "path or the source checkout of the editable install.",
    )
    parser.add_argument("--remote", help="Git remote; defaults to DEEPTOOLS_FLEX_REMOTE or origin.")
    parser.add_argument("--branch", help="Branch; defaults to DEEPTOOLS_FLEX_BRANCH or the tracked branch.")
    parser.add_argument("--reinstall", action="store_true", help="Reinstall even if no build metadata or Rust files changed.")
    options = parser.parse_args(args)
    try:
        before, after, changed, reinstalled = update_checkout(
            options.repo, options.remote, options.branch, options.reinstall)
    except (RuntimeError, subprocess.CalledProcessError) as error:
        parser.error(str(error))
    if before == after:
        print("deepToolsFlex is already up to date.")
    else:
        print(f"Updated deepToolsFlex from {before[:8]} to {after[:8]} ({len(changed)} files changed).")
    print("Reinstalled editable package." if reinstalled else "Python edits are active through the editable install; reinstall not required.")
