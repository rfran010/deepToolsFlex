from pathlib import Path

import deeptools.deeptools_list_tools


def test_shared_help_contains_disclaimer_and_references(capsys):
    try:
        deeptools.deeptools_list_tools.main(["--help"])
    except SystemExit as error:
        assert error.code == 0
    output = capsys.readouterr().out
    assert "independently derived from v4.1.0" in output
    assert "bioRxiv (2026)" in output
    assert "doi:10.64898/2026.11.11.765524" in output
    assert "PMID:27079975" in output
    assert "doi:10.1093/nar/gkw257" in output


def test_all_help_entry_point_aliases_are_declared():
    pyproject = Path(__file__).parents[3] / "pyproject.toml"
    text = pyproject.read_text()
    for command in ("deeptools", "deepTools", "deepToolsFlex", "deeptools-flex", "deeptoolsflex"):
        assert f'{command} = "deeptools.deeptools_list_tools:main"' in text
