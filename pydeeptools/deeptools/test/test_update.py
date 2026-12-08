import shutil
import subprocess
import sys
from pathlib import Path

import pytest

from deeptools import update


@pytest.mark.parametrize("saved_path", [None, "old-relative-path", "absolute"])
def test_update_targets_install_checkout_from_another_git_directory(
        tmp_path, monkeypatch, saved_path):
    checkout = tmp_path / "installed"
    (checkout / ".git").mkdir(parents=True)
    elsewhere = tmp_path / "unrelated"
    (elsewhere / ".git").mkdir(parents=True)
    monkeypatch.chdir(elsewhere)
    installed_module = checkout / "pydeeptools/deeptools/update.py"
    if saved_path == "absolute":
        installed_module = tmp_path / "site-packages/deeptools/update.py"
    monkeypatch.setattr(update, "__file__", str(installed_module))
    monkeypatch.delenv("DEEPTOOLS_FLEX_REPO", raising=False)
    if saved_path is not None:
        monkeypatch.setenv("DEEPTOOLS_FLEX_REPO", str(checkout) if saved_path == "absolute" else saved_path)
    monkeypatch.delenv("DEEPTOOLS_FLEX_BRANCH", raising=False)
    monkeypatch.delenv("DEEPTOOLS_FLEX_REMOTE", raising=False)
    state = tmp_path / "checkpoint"
    state.write_text("same-revision\n")
    monkeypatch.setattr(update, "_state_path", lambda repo: state)
    calls = []
    installs = []

    def git(repo, *args):
        calls.append((repo, args))
        return {"rev-parse": str(repo) if "--show-toplevel" in args else "same-revision",
                "branch": "main", "status": "", "pull": ""}[args[0]]

    monkeypatch.setattr(update, "_git", git)
    monkeypatch.setattr(update.subprocess, "run", lambda args, *, check: installs.append(args))
    assert update.update_checkout()[3] == (saved_path != "absolute")
    assert bool(installs) == (saved_path != "absolute")
    assert len(calls) == 6
    assert all(repo == checkout for repo, _ in calls)


def test_explicit_repo_overrides_saved_checkout(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    monkeypatch.setenv("DEEPTOOLS_FLEX_REPO", str(tmp_path / "saved"))
    assert update._checkout_path("explicit") == tmp_path / "explicit"


@pytest.mark.parametrize("repo_selection", ["default", "env", "cli", "standalone"])
def test_installer_stores_absolute_repo_path(tmp_path, monkeypatch, repo_selection):
    source = Path(__file__).resolve().parents[3] / "scripts/install_deeptools_flex.sh"
    checkout = tmp_path / "local checkout"
    installer = checkout / "scripts" / source.name
    if repo_selection == "standalone":
        installer = tmp_path / "standalone" / source.name
    installer.parent.mkdir(parents=True)
    shutil.copyfile(source, installer)
    subprocess.run(["git", "init", "-b", "main", str(checkout)], check=True, capture_output=True)
    (checkout / "pyproject.toml").touch()
    (checkout / "Cargo.toml").touch()
    subprocess.run(["git", "-C", str(checkout), "-c", "user.name=Test", "-c", "user.email=test@example.com",
                    "commit", "--allow-empty", "-m", "Initial commit"], check=True, capture_output=True)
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
    monkeypatch.delenv("DEEPTOOLS_FLEX_REPO_DIR", raising=False)

    options = []
    expected_checkout = checkout
    if repo_selection == "env":
        monkeypatch.setenv("DEEPTOOLS_FLEX_REPO_DIR", checkout.name)
        installer = source
    elif repo_selection == "cli":
        monkeypatch.setenv("DEEPTOOLS_FLEX_REPO_DIR", "ignored")
        options = ["--repo-dir", checkout.name]
        installer = source
    elif repo_selection == "standalone":
        options = ["--repo-url", str(checkout)]
        expected_checkout = installer.parent / "deepToolsFlex"
    subprocess.run(
        ["bash", str(installer), "--branch", "main", *options],
        cwd=tmp_path, check=True, capture_output=True,
    )
    arguments = log.read_text().splitlines()
    assert f"DEEPTOOLS_FLEX_REPO={expected_checkout}" in arguments
    install = arguments.index("install")
    assert arguments[install - 2:install + 2] == ["-m", "pip", "install", str(expected_checkout)]
    revision = subprocess.check_output(["git", "-C", str(checkout), "rev-parse", "HEAD"], text=True).strip()
    assert arguments[-2:] == [str(expected_checkout), revision]
    mismatch = subprocess.run(
        ["bash", str(installer), "--repo-dir", str(checkout), "--branch", "other"],
        cwd=tmp_path, check=False, capture_output=True, text=True,
    )
    assert mismatch.returncode != 0
    assert "differs from checked-out branch" in mismatch.stderr


def test_update_retries_failed_build_without_new_pull(tmp_path, monkeypatch):
    repo = tmp_path / "checkout"
    (repo / ".git").mkdir(parents=True)
    state = tmp_path / "checkpoint"
    state.write_text("old\n")
    monkeypatch.setattr(update, "_state_path", lambda repo: state)
    monkeypatch.setattr(update, "__file__", str(tmp_path / "site-packages/deeptools/update.py"))
    revision = ["old"]
    builds = []

    def git(repo, *args):
        if args[0] == "pull":
            revision[0] = "new"
            return ""
        if args[0] == "diff":
            return "pydeeptools/deeptools/plotHeatmap.py"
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
    assert update.update_checkout(repo, branch="main", reinstall=True)[3]
    assert builds == [[sys.executable, "-m", "pip", "install", "--force-reinstall", str(repo)]] * 3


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
