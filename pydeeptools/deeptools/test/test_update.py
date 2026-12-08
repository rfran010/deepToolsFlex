import shutil
import subprocess
import sys
from pathlib import Path
from zipfile import ZipFile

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
    monkeypatch.setattr(update, "_state_path", lambda: state)
    update._record_install(checkout, "same-revision")
    calls = []
    installs = []

    def git(repo, *args):
        calls.append((repo, args))
        return {"rev-parse": str(repo) if "--show-toplevel" in args else "same-revision",
                "branch": "main", "status": "", "pull": ""}[args[0]]

    monkeypatch.setattr(update, "_git", git)
    monkeypatch.setattr(update, "_install_checkout", installs.append)
    assert update.update_checkout()[3] == (saved_path != "absolute")
    assert bool(installs) == (saved_path != "absolute")
    assert len(calls) == 6
    assert all(repo == checkout for repo, _ in calls)

    if saved_path == "absolute":
        assert update.update_checkout(elsewhere)[3]
        assert update.update_checkout()[3]
        assert not update.update_checkout()[3]
        assert installs == [elsewhere, checkout]


def test_explicit_repo_overrides_saved_checkout(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    monkeypatch.setenv("DEEPTOOLS_FLEX_REPO", str(tmp_path / "saved"))
    assert update._checkout_path("explicit") == tmp_path / "explicit"


@pytest.mark.parametrize("repo_selection", ["default", "env", "cli"])
def test_installer_stores_absolute_repo_path(tmp_path, monkeypatch, repo_selection):
    source = Path(__file__).resolve().parents[3] / "scripts/install_deeptools_flex.sh"
    checkout = tmp_path / "local checkout"
    installer = checkout / "scripts" / source.name
    installer.parent.mkdir(parents=True)
    shutil.copyfile(source, installer)
    subprocess.run(["git", "init", "-b", "main", str(checkout)], check=True, capture_output=True)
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
    if repo_selection == "env":
        monkeypatch.setenv("DEEPTOOLS_FLEX_REPO_DIR", checkout.name)
        installer = source
    elif repo_selection == "cli":
        monkeypatch.setenv("DEEPTOOLS_FLEX_REPO_DIR", "ignored")
        options = ["--repo-dir", checkout.name]
        installer = source
    subprocess.run(
        ["bash", str(installer), "--branch", "main", *options],
        cwd=tmp_path, check=True, capture_output=True,
    )
    arguments = log.read_text().splitlines()
    assert f"DEEPTOOLS_FLEX_REPO={checkout}" in arguments
    install = arguments.index("install")
    assert arguments[install - 2:install + 2] == ["-m", "pip", "install", str(checkout)]
    revision = subprocess.check_output(["git", "-C", str(checkout), "rev-parse", "HEAD"], text=True).strip()
    assert arguments[-2:] == [str(checkout), revision]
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
    monkeypatch.setattr(update, "_state_path", lambda: state)
    update._record_install(repo, "old")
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

    def build(checkout):
        builds.append(checkout)
        if len(builds) == 1:
            raise subprocess.CalledProcessError(1, ["pip", "wheel"])

    monkeypatch.setattr(update, "_git", git)
    monkeypatch.setattr(update, "_install_checkout", build)
    with pytest.raises(subprocess.CalledProcessError):
        update.update_checkout(repo, branch="main")
    assert not state.exists()
    before, after, changed, reinstalled = update.update_checkout(repo, branch="main")
    assert before == after == "new"
    assert changed == []
    assert reinstalled
    assert update._installed_checkout(state) == {"checkout": str(repo), "revision": "new"}
    assert not update.update_checkout(repo, branch="main")[3]
    assert update.update_checkout(repo, branch="main", reinstall=True)[3]
    assert builds == [repo] * 3


@pytest.mark.parametrize("requirements_changed", [False, True])
def test_update_resolves_dependencies_only_when_requirements_change(tmp_path, monkeypatch, requirements_changed):
    numpy_requirement = "numpy>=2.1" if requirements_changed else "numpy>=2.0"
    monkeypatch.setattr(update, "requires", lambda name: ["scipy>=1.13", "numpy>=2.0"])
    commands = []

    def run(args, *, check):
        commands.append(args)
        if args[3] == "wheel":
            wheel = Path(args[args.index("--wheel-dir") + 1]) / "deeptoolsflex.whl"
            with ZipFile(wheel, "w") as archive:
                archive.writestr("deeptoolsflex.dist-info/METADATA",
                                 f"Requires-Dist: {numpy_requirement}\nRequires-Dist: scipy>=1.13\n")

    monkeypatch.setattr(update.subprocess, "run", run)
    update._install_checkout(tmp_path)
    build, install = commands
    assert build[:6] == [sys.executable, "-m", "pip", "wheel", "--no-deps", "--wheel-dir"]
    assert build[-1] == str(tmp_path)
    assert install[:5] == [sys.executable, "-m", "pip", "install", "--force-reinstall"]
    assert ("--no-deps" in install) == (not requirements_changed)
    assert install[-1] == str(Path(build[-2]) / "deeptoolsflex.whl")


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
