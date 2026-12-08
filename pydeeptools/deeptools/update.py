"""Update deepToolsFlex from its configured checkout."""

import argparse
import json
import os
import subprocess
import sys
import tempfile
from email.parser import BytesParser
from importlib.metadata import PackageNotFoundError, requires
from pathlib import Path
from zipfile import ZipFile

if os.name == "nt":
    import msvcrt
else:
    import fcntl


def _git(repo, *args):
    return subprocess.run(
        ["git", "-C", str(repo), *args], check=True, text=True,
        capture_output=True,
    ).stdout.strip()


def _changed_paths(repo, before, after):
    if before == after:
        return []
    return _git(repo, "diff", "--name-only", "--no-renames", before, after).splitlines()


def _editable_checkout():
    source_dir = Path(__file__).resolve().parent.parent
    if source_dir.name == "pydeeptools" and (source_dir.parent / ".git").exists():
        return source_dir.parent
    return None


def _checkout_path(repo):
    if repo:
        return Path(repo).expanduser().resolve()

    configured = os.environ.get("DEEPTOOLS_FLEX_REPO")
    if configured:
        configured = Path(configured).expanduser()
        if configured.is_absolute():
            return configured.resolve()

    # Editable installs import this module directly from the source checkout.
    editable_checkout = _editable_checkout()
    if editable_checkout is not None:
        return editable_checkout

    raise RuntimeError(
        "Cannot locate the installed checkout. Set DEEPTOOLS_FLEX_REPO to its "
        "absolute path or pass --repo."
    )


def _state_path():
    return Path(sys.prefix) / "share" / "deeptoolsflex" / "installed.json"


def _record_install(repo, revision):
    path = _state_path()
    path.parent.mkdir(parents=True, exist_ok=True)
    # Atomic replacement avoids leaving a partially written checkpoint.
    temporary = None
    try:
        with tempfile.NamedTemporaryFile(mode="w", encoding="utf-8", dir=path.parent, delete=False) as handle:
            temporary = Path(handle.name)
            json.dump({"checkout": str(repo), "revision": revision}, handle)
            handle.write("\n")
        temporary.replace(path)
    finally:
        if temporary is not None:
            temporary.unlink(missing_ok=True)


def _installed_checkout(path):
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except (FileNotFoundError, ValueError):
        return None


def _install_checkout(repo):
    pip = [sys.executable, "-m", "pip"]
    with tempfile.TemporaryDirectory() as directory:
        subprocess.run([*pip, "wheel", "--no-deps", "--wheel-dir", directory, str(repo)], check=True)
        wheels = list(Path(directory).glob("*.whl"))
        if len(wheels) != 1:
            raise RuntimeError("Expected pip to build one deepToolsFlex wheel.")
        wheel = wheels[0]
        try:
            installed_requirements = sorted(requires("deepToolsFlex") or [])
        except PackageNotFoundError:
            installed_requirements = None
        with ZipFile(wheel) as archive:
            metadata = [name for name in archive.namelist() if name.endswith(".dist-info/METADATA")]
            if len(metadata) != 1:
                raise RuntimeError("Expected one METADATA file in the deepToolsFlex wheel.")
            wheel_requirements = sorted(BytesParser().parsebytes(archive.read(metadata[0])).get_all("Requires-Dist", []))
        options = ["--no-deps"] if installed_requirements == wheel_requirements else []
        subprocess.run([*pip, "install", "--force-reinstall", *options, str(wheel)], check=True)


def update_checkout(repo=None, remote=None, branch=None, reinstall=False):
    repo = _checkout_path(repo)
    remote = remote or os.environ.get("DEEPTOOLS_FLEX_REMOTE", "origin")
    branch = branch or os.environ.get("DEEPTOOLS_FLEX_BRANCH")
    state = _state_path()
    state.parent.mkdir(parents=True, exist_ok=True)
    with state.with_suffix(".lock").open("a+b") as lock:
        if os.name == "nt":
            lock.seek(0)
            msvcrt.locking(lock.fileno(), msvcrt.LK_LOCK, 1)
        else:
            fcntl.flock(lock, fcntl.LOCK_EX)
        return _update_checkout(repo, remote, branch, reinstall, state)


def _update_checkout(repo, remote, branch, reinstall, state):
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
    installed = _installed_checkout(state)
    _git(repo, "pull", "--ff-only", "--", remote, branch or current_branch)
    after = _git(repo, "rev-parse", "HEAD")
    changed = _changed_paths(repo, before, after)
    # An editable install may already have a checkpoint for this revision.
    did_reinstall = reinstall or installed != {"checkout": str(repo), "revision": after} or _editable_checkout() is not None
    if did_reinstall:
        # A failed or interrupted reinstall must leave no successful checkpoint.
        state.unlink(missing_ok=True)
        _install_checkout(repo)
        _record_install(repo, after)
    return before, after, changed, did_reinstall


def main(args=None):
    parser = argparse.ArgumentParser(description="Update deepToolsFlex from its configured checkout.")
    parser.add_argument(
        "--repo", help="Checkout path. Defaults to the absolute DEEPTOOLS_FLEX_REPO "
        "path or the source checkout of the editable install.",
    )
    parser.add_argument("--remote", help="Git remote; defaults to DEEPTOOLS_FLEX_REMOTE or origin.")
    parser.add_argument("--branch", help="Branch; defaults to DEEPTOOLS_FLEX_BRANCH or the checked-out branch.")
    parser.add_argument("--reinstall", action="store_true", help="Reinstall even if the checkout revision has not changed.")
    options = parser.parse_args(args)
    try:
        before, after, changed, reinstalled = update_checkout(
            options.repo, options.remote, options.branch, options.reinstall)
    except (RuntimeError, OSError, subprocess.CalledProcessError) as error:
        parser.error(f"{error}. If a rebuild failed, rerun the update or use --reinstall.")
    if before != after:
        print(f"Updated checkout from {before[:8]} to {after[:8]} ({len(changed)} files changed).")
    if reinstalled:
        print(f"Installed deepToolsFlex from revision {after[:8]}.")
    else:
        print("deepToolsFlex is already up to date.")
