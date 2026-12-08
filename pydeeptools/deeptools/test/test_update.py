import subprocess
from pathlib import Path

import pytest

from deeptools import update
from deeptools.update import _requires_reinstall


def test_update_reinstalls_for_rust_and_build_metadata():
    assert _requires_reinstall(["src/lib.rs"])
    assert _requires_reinstall(["Cargo.lock"])
    assert _requires_reinstall(["pyproject.toml"])
    assert not _requires_reinstall(["pydeeptools/deeptools/plotHeatmap.py"])


@pytest.mark.parametrize("saved_path", [None, "old-relative-path", "absolute"])
def test_update_targets_install_checkout_from_another_git_directory(
        tmp_path, monkeypatch, saved_path):
    checkout = tmp_path / "installed"
    (checkout / ".git").mkdir(parents=True)
    elsewhere = tmp_path / "unrelated"
    (elsewhere / ".git").mkdir(parents=True)
    monkeypatch.chdir(elsewhere)
    monkeypatch.setattr(update, "__file__", str(checkout / "pydeeptools/deeptools/update.py"))
    monkeypatch.delenv("DEEPTOOLS_FLEX_REPO", raising=False)
    if saved_path is not None:
        monkeypatch.setenv("DEEPTOOLS_FLEX_REPO", str(checkout) if saved_path == "absolute" else saved_path)
    monkeypatch.delenv("DEEPTOOLS_FLEX_BRANCH", raising=False)
    monkeypatch.delenv("DEEPTOOLS_FLEX_REMOTE", raising=False)
    state = tmp_path / "checkpoint"
    state.write_text("same-revision\n")
    monkeypatch.setattr(update, "_state_path", lambda repo: state)
    calls = []

    def git(repo, *args):
        calls.append((repo, args))
        return {"rev-parse": str(repo) if "--show-toplevel" in args else "same-revision",
                "branch": "main", "status": "", "pull": ""}[args[0]]

    monkeypatch.setattr(update, "_git", git)
    update.update_checkout()
    assert len(calls) == 6
    assert all(repo == checkout for repo, _ in calls)


def test_explicit_repo_overrides_saved_checkout(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    monkeypatch.setenv("DEEPTOOLS_FLEX_REPO", str(tmp_path / "saved"))
    assert update._checkout_path("explicit") == tmp_path / "explicit"


def test_installer_stores_absolute_repo_path(tmp_path, monkeypatch):
    installer = Path(__file__).resolve().parents[3] / "scripts/install_deeptools_flex.sh"
    checkout = tmp_path / "local checkout"
    checkout.mkdir()
    subprocess.run(["git", "init", "-b", "main", str(checkout)], check=True, capture_output=True)
    subprocess.run(["git", "-C", str(checkout), "remote", "add", "origin", str(checkout)], check=True)
    conda = tmp_path / "conda"
    conda.write_text(
        "#!/usr/bin/env bash\n"
        'printf "%s\\n" "$@" >> "$INSTALLER_TEST_LOG"\n'
        'if [[ "$1" == run && "$*" == *sys.prefix* ]]; then echo /fake/env; fi\n'
    )
    conda.chmod(0o755)
    log = tmp_path / "conda.log"
    monkeypatch.setenv("INSTALLER_TEST_LOG", str(log))
    monkeypatch.setenv("CONDA_EXE", str(conda))

    subprocess.run(
        ["bash", str(installer), "--repo-dir", checkout.name, "--branch", "main"],
        cwd=tmp_path, check=True, capture_output=True,
    )
    arguments = log.read_text().splitlines()
    assert f"DEEPTOOLS_FLEX_REPO={checkout}" in arguments
    assert any(arguments[i:i + 2] == ["-e", str(checkout)] for i in range(len(arguments)))
    assert arguments[-1] == str(checkout)
    mismatch = subprocess.run(
        ["bash", str(installer), "--repo-dir", str(checkout), "--branch", "other"],
        cwd=tmp_path, capture_output=True, text=True,
    )
    assert mismatch.returncode != 0
    assert "differs from checked-out branch" in mismatch.stderr


def test_update_retries_failed_build_without_new_pull(tmp_path, monkeypatch):
    repo = tmp_path / "checkout"
    (repo / ".git").mkdir(parents=True)
    state = tmp_path / "checkpoint"
    state.write_text("old\n")
    monkeypatch.setattr(update, "_state_path", lambda repo: state)
    revision = ["old"]
    builds = []

    def git(repo, *args):
        if args[0] == "pull":
            revision[0] = "new"
            return ""
        if args[0] == "diff":
            return "src/lib.rs"
        if args == ("rev-parse", "--show-toplevel"):
            return str(repo)
        if args[0] == "rev-parse":
            return revision[0]
        if args[0] == "branch":
            return "main"
        if args[0] == "status":
            return ""
        raise AssertionError(args)

    def build(args, **kwargs):
        builds.append(args)
        if len(builds) == 1:
            raise subprocess.CalledProcessError(1, args)

    monkeypatch.setattr(update, "_git", git)
    monkeypatch.setattr(update.subprocess, "run", build)
    with pytest.raises(subprocess.CalledProcessError):
        update.update_checkout(repo, branch="main")
    assert not state.exists()
    before, after, changed, reinstalled = update.update_checkout(repo, branch="main")
    assert before == after == "new"
    assert changed == []
    assert reinstalled
    assert state.read_text().strip() == "new"
    assert not update.update_checkout(repo, branch="main")[3]
    assert len(builds) == 2


def test_update_rejects_wrong_branch(tmp_path, monkeypatch):
    repo = tmp_path / "checkout"
    (repo / ".git").mkdir(parents=True)

    def git(repo, *args):
        if args == ("rev-parse", "--show-toplevel"):
            return str(repo)
        if args == ("branch", "--show-current"):
            return "development"
        raise AssertionError(args)

    monkeypatch.setattr(update, "_git", git)
    with pytest.raises(RuntimeError, match="differs from checked-out branch"):
        update.update_checkout(repo, branch="master")
