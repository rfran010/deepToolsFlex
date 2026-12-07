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
    calls = []

    def git(repo, *args):
        calls.append((repo, args))
        return "same-revision"

    monkeypatch.setattr(update, "_git", git)
    update.update_checkout()
    assert len(calls) == 3
    assert all(repo == checkout for repo, _ in calls)


def test_explicit_repo_overrides_saved_checkout(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    monkeypatch.setenv("DEEPTOOLS_FLEX_REPO", str(tmp_path / "saved"))
    assert update._checkout_path("explicit") == tmp_path / "explicit"


def test_installer_stores_absolute_repo_path(tmp_path, monkeypatch):
    installer = Path(__file__).resolve().parents[3] / "scripts/install_deeptools_flex.sh"
    checkout = tmp_path / "local checkout"
    (checkout / ".git").mkdir(parents=True)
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
    assert arguments[-2:] == ["-e", str(checkout)]
