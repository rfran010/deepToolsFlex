import argparse
import json

import pytest

from deeptools.config import add_config_arguments, parse_tool_args


def parser():
    result = argparse.ArgumentParser()
    result.add_argument("--truncate-labels", "--truncateLabels", default="always")
    result.add_argument("--signal-plus", "--signalPlus", nargs="+")
    result.add_argument("--signal-minus", "--signalMinus", nargs="+")
    result.add_argument("--samplesLabel", nargs="+")
    add_config_arguments(result)
    return result


def test_yaml_tool_defaults_and_cli_precedence(tmp_path):
    config = tmp_path / "config.yaml"
    config.write_text("plotHeatmap:\n  truncate-labels: never\n")
    assert parse_tool_args(parser(), ["--config", str(config)], "plotHeatmap").truncate_labels == "never"
    args = parse_tool_args(
        parser(), ["--config", str(config), "--truncate-labels", "smart"], "plotHeatmap")
    assert args.truncate_labels == "smart"


@pytest.mark.parametrize("option", ["--fileParameters", "--bulkSupply"])
def test_camel_case_bulk_control_aliases(option, tmp_path):
    manifest = tmp_path / "files.json"
    manifest.write_text(json.dumps({"computeMatrix": {"signalPlus": ["a.bw"]}}))
    args = parse_tool_args(parser(), [option, str(manifest)], "computeMatrix")
    assert args.signal_plus == [str(tmp_path / "a.bw")]


def test_json_bulk_nested_replicates(tmp_path):
    manifest = tmp_path / "files.json"
    manifest.write_text(json.dumps({
        "computeMatrix": {
            "signal-plus": [["a.bw", "b.bw"], ["c.bw"]],
            "samplesLabel": ["first", "second"],
        }
    }))
    args = parse_tool_args(parser(), ["--file-parameters", str(manifest)], "computeMatrix")
    assert args.signal_plus[0] == f"{tmp_path / 'a.bw'},{tmp_path / 'b.bw'}"
    assert args.samplesLabel == ["first", "second"]


def test_table_headers_blanks_and_relative_paths(tmp_path):
    manifest = tmp_path / "files.tsv"
    manifest.write_text(
        "--signal-plus\tsignal-minus\tsampleLabels\tempty\n"
        "plus1.bw\tminus1.bw\tfirst\t\n"
        "\tminus2.bw\tsecond\t\n"
        "\t\t\t\n"
    )
    args = parse_tool_args(parser(), ["--file-parameters", str(manifest)], "computeMatrix")
    assert args.signal_plus[0] == str(tmp_path / "plus1.bw")
    assert args.signal_plus[1] == "none"
    assert args.signal_minus == [str(tmp_path / "minus1.bw"), str(tmp_path / "minus2.bw")]
    assert args.samplesLabel == ["first", "second"]


def test_unknown_config_option_reports_source(tmp_path):
    config = tmp_path / "bad.yaml"
    config.write_text("plotHeatmap:\n  not-an-option: true\n")
    with pytest.raises(SystemExit):
        parse_tool_args(parser(), ["--config", str(config)], "plotHeatmap")


def test_single_column_extensionless_table(tmp_path):
    manifest = tmp_path / "regions"
    manifest.write_text("regionFiles\nfirst.bed\nsecond.bed\n")
    test_parser = parser()
    test_parser.add_argument("--regionsFileName", nargs="+")
    args = parse_tool_args(test_parser, ["--file-parameters", str(manifest)], "computeMatrix")
    assert args.regionsFileName == [str(tmp_path / "first.bed"), str(tmp_path / "second.bed")]
