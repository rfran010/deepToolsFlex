import argparse
import json

import pytest

from deeptools.config import _table_mapping, add_config_arguments, parse_tool_args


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


def test_multiple_bulk_tables_combine_distinct_and_repeated_columns(tmp_path):
    plus_one = tmp_path / "plus-one.tsv"
    plus_one.write_text("signalPlus\nplus1.bw\n")
    minus = tmp_path / "minus.tsv"
    minus.write_text("signalMinus\tscaleGroups\nminus1.bw\tRNA\nminus2.bw\tPS\n")
    plus_two = tmp_path / "plus-two.tsv"
    plus_two.write_text("signal-plus\nplus2.bw\n")

    args = parse_tool_args(parser(), [
        "--fileParameters", str(plus_one), str(minus),
        "--fileParameters", str(plus_two),
    ], "computeMatrix")
    assert args.signal_plus == [
        str(tmp_path / "plus1.bw"), str(tmp_path / "plus2.bw")]
    assert args.signal_minus == [
        str(tmp_path / "minus1.bw"), str(tmp_path / "minus2.bw")]


def test_multiple_structured_bulk_files_concatenate_lists_and_override_scalars(tmp_path):
    first = tmp_path / "first.yaml"
    first.write_text(
        "plotHeatmap:\n  truncateLabels: never\n  samplesLabel: [one]\n")
    second = tmp_path / "second.json"
    second.write_text(json.dumps({
        "plotHeatmap": {"truncateLabels": "smart", "samplesLabel": ["two"]},
    }))
    args = parse_tool_args(
        parser(), ["--fileParameters", str(first), str(second)], "plotHeatmap")
    assert args.truncate_labels == "smart"
    assert args.samplesLabel == ["one", "two"]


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


def test_tab_delimiter_wins_over_replicate_commas(tmp_path):
    manifest = tmp_path / "signals.tsv"
    manifest.write_text(
        "signal-minus\tsignal-plus\tsamplesLabel\tscaleGroups\n"
        "minus1.bw,minus2.bw\tplus1.bw,plus2.bw\tRNA_NT\tRNA\n"
        "minus3.bw,minus4.bw\tplus3.bw,plus4.bw\tRNA_DOX48\tRNA\n"
    )
    mapping = _table_mapping(manifest)
    assert list(mapping) == ["signal-minus", "signal-plus", "samplesLabel", "scaleGroups"]
    assert mapping["signal-plus"] == [
        f"{tmp_path / 'plus1.bw'},{tmp_path / 'plus2.bw'}",
        f"{tmp_path / 'plus3.bw'},{tmp_path / 'plus4.bw'}",
    ]
    assert mapping["samplesLabel"] == ["RNA_NT", "RNA_DOX48"]


def test_bulk_table_ignores_columns_for_other_commands(tmp_path):
    manifest = tmp_path / "signals.tsv"
    manifest.write_text(
        "signal-minus\tsignal-plus\tsamplesLabel\tscaleGroups\n"
        "minus1.bw,minus2.bw\tplus1.bw,plus2.bw\tRNA_NT\tRNA\n"
    )
    args = parse_tool_args(
        parser(), ["--fileParameters", str(manifest)], "computeMatrix")
    assert args.signal_minus == [
        f"{tmp_path / 'minus1.bw'},{tmp_path / 'minus2.bw'}"]
    assert args.signal_plus == [
        f"{tmp_path / 'plus1.bw'},{tmp_path / 'plus2.bw'}"]
    assert args.samplesLabel == ["RNA_NT"]


def test_table_columns_are_independent_and_rows_may_be_short(tmp_path):
    manifest = tmp_path / "signals.tsv"
    manifest.write_text(
        "signal-minus\tsignal-plus\tsamplesLabel\tscaleGroups\n"
        "minus1.bw\tplus1.bw\tRNA_NT\tRNA\n"
        "minus2.bw\tplus2.bw\n"
        "\tplus3.bw\tPS_NT\n"
    )
    mapping = _table_mapping(manifest)
    assert mapping["signal-minus"] == [
        str(tmp_path / "minus1.bw"), str(tmp_path / "minus2.bw"), "none",
    ]
    assert mapping["signal-plus"] == [
        str(tmp_path / "plus1.bw"), str(tmp_path / "plus2.bw"),
        str(tmp_path / "plus3.bw"),
    ]
    assert mapping["samplesLabel"] == ["RNA_NT", "Sample2", "PS_NT"]
    assert mapping["scaleGroups"] == ["RNA"]


def test_whitespace_aligned_headers_are_rejected(tmp_path):
    manifest = tmp_path / "signals.txt"
    manifest.write_text(
        "signal-minus signal-plus samplesLabel scaleGroups\n"
        "minus.bw plus.bw PS_NT PS\n"
    )
    with pytest.raises(ValueError, match="tab-delimited headers"):
        _table_mapping(manifest)
