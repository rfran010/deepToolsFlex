"""Configuration and bulk argument loading for deepToolsFlex command-line tools."""

import csv
import json
import os
import sys
from pathlib import Path

import yaml

CONTROL_OPTIONS = {"config", "fileparameters"}


def add_config_arguments(parser):
    group = parser.add_argument_group("Configuration files")
    group.add_argument(
        "--config", metavar="FILE",
        help="YAML or JSON file containing tool-scoped default option values. Explicit command-line options take precedence.",
    )
    group.add_argument(
        "--file-parameters", "--fileParameters", "--bulk-supply", "--bulkSupply",
        metavar="FILE",
        help="Bulk option values in YAML, JSON, or a header-based delimited table. The format is detected automatically.",
    )
    return parser


def _normalise(name):
    value = str(name).strip().lstrip("-").replace("_", "").replace("-", "").lower()
    aliases = {"samplelabels": "sampleslabel", "regionfiles": "regionsfilename"}
    return aliases.get(value, value)


def _extract_control(argv, names):
    values = {name: None for name in names}
    remaining = []
    idx = 0
    while idx < len(argv):
        token = argv[idx]
        matched = False
        for name in names:
            option = f"--{name}"
            aliases = [option]
            if name == "file-parameters":
                aliases.extend(("--fileParameters", "--bulk-supply", "--bulkSupply"))
            if token in aliases:
                if idx + 1 >= len(argv):
                    raise ValueError(f"{token} requires a file name")
                values[name] = argv[idx + 1]
                idx += 2
                matched = True
                break
            for alias in aliases:
                if token.startswith(f"{alias}="):
                    values[name] = token.split("=", 1)[1]
                    idx += 1
                    matched = True
                    break
            if matched:
                break
        if not matched:
            remaining.append(token)
            idx += 1
    return values, remaining


def _structured_data(path):
    text = Path(path).read_text(encoding="utf-8")
    suffix = Path(path).suffix.lower()
    if suffix == ".json" or text.lstrip().startswith(("{", "[")):
        return json.loads(text)
    return yaml.safe_load(text)


def _tool_mapping(data, tool_name):
    if data is None:
        return {}
    if not isinstance(data, dict):
        raise TypeError("configuration content must be a mapping of option names to values")
    normalised = {_normalise(key): value for key, value in data.items()}
    selected = {}
    defaults = normalised.get("defaults")
    if isinstance(defaults, dict):
        selected.update(defaults)
    tool_data = normalised.get(_normalise(tool_name))
    if isinstance(tool_data, dict):
        selected.update(tool_data)
    elif not any(isinstance(value, dict) for value in data.values()):
        selected.update(data)
    return selected


def _looks_like_file_option(name):
    name = _normalise(name)
    return any(part in name for part in ("file", "signal", "region", "matrix")) and "label" not in name


def _resolve_value(value, base_dir, option_name):
    if isinstance(value, (list, tuple)):
        return [_resolve_value(item, base_dir, option_name) for item in value]
    if not _looks_like_file_option(option_name) or not isinstance(value, str):
        return value
    values = []
    for component in value.split(","):
        component = os.path.expandvars(os.path.expanduser(component.strip()))
        if component and not os.path.isabs(component):
            component = str((base_dir / component).resolve())
        values.append(component)
    return ",".join(values)


def _table_mapping(path):
    text = Path(path).read_text(encoding="utf-8-sig")
    populated = [line for line in text.splitlines() if line.strip()]
    if not populated:
        return {}
    sample = "\n".join(populated[:20])
    try:
        dialect = csv.Sniffer().sniff(sample, delimiters="\t,;|")
    except csv.Error:
        dialect = csv.excel_tab if "\t" in populated[0] else csv.excel
    reader = csv.DictReader(populated, dialect=dialect)
    if not reader.fieldnames:
        raise ValueError(f"bulk parameter table {path} has no header")
    headers = [header for header in reader.fieldnames if header and header.strip()]
    rows = [row for row in reader if row and any(str(value or "").strip() for value in row.values())]
    active_headers = [
        header for header in headers
        if any(str(row.get(header) or "").strip() for row in rows)
    ]
    result = {header: [] for header in active_headers}
    base_dir = Path(path).resolve().parent
    for row_index, row in enumerate(rows, 1):
        for header in active_headers:
            value = str(row.get(header) or "").strip()
            if not value:
                if _normalise(header) in {"signal", "signalplus", "signalminus"}:
                    result[header].append("none")
                elif _normalise(header) == "sampleslabel":
                    result[header].append(f"Sample{row_index}")
                continue
            result[header].append(_resolve_value(value, base_dir, header))
    return {key: value for key, value in result.items() if value}


def _load_mapping(path, tool_name, bulk=False):
    suffix = Path(path).suffix.lower()
    text = Path(path).read_text(encoding="utf-8-sig")
    first_line = next((line for line in text.splitlines() if line.strip()), "")
    structured_suffix = suffix in {".yaml", ".yml", ".json"}
    structured_content = text.lstrip().startswith(("{", "[", "---")) or ":" in first_line
    if bulk and not structured_suffix and not structured_content:
        try:
            return _table_mapping(path)
        except (csv.Error, UnicodeDecodeError):
            pass
    data = _structured_data(path)
    mapping = _tool_mapping(data, tool_name)
    base_dir = Path(path).resolve().parent
    return {
        key: _resolve_value(value, base_dir, key)
        for key, value in mapping.items()
    }


def _all_actions(parser):
    actions = list(parser._actions)
    for action in list(actions):
        choices = getattr(action, "choices", None)
        if isinstance(choices, dict):
            for subparser in choices.values():
                actions.extend(_all_actions(subparser))
    return actions


def _option_lookup(parser):
    lookup = {}
    for action in _all_actions(parser):
        long_options = [option for option in action.option_strings if option.startswith("--")]
        if not long_options:
            continue
        preferred = long_options[0]
        lookup[_normalise(action.dest)] = preferred
        for option in long_options:
            lookup[_normalise(option)] = preferred
    return lookup


def _flatten_values(value):
    if isinstance(value, (list, tuple)):
        for item in value:
            if isinstance(item, (list, tuple)):
                yield ",".join(str(part) for part in item if part is not None and str(part) != "")
            elif item is not None and str(item) != "":
                yield str(item)
    elif value is not None:
        yield str(value)


def _mapping_tokens(parser, mapping, source):
    lookup = _option_lookup(parser)
    tokens = []
    for key, value in mapping.items():
        normalised = _normalise(key)
        if normalised in CONTROL_OPTIONS:
            continue
        option = lookup.get(normalised)
        if option is None:
            raise ValueError(f"unknown option {key!r} in {source}")
        if isinstance(value, bool):
            if value:
                tokens.append(option)
            continue
        values = list(_flatten_values(value))
        if values:
            tokens.append(option)
            tokens.extend(values)
    return tokens


def parse_tool_args(parser, args, tool_name):
    """Parse CLI args after applying defaults and bulk arguments from files."""
    argv = list(sys.argv[1:] if args is None else args)
    try:
        controls, cli = _extract_control(argv, ("config", "file-parameters"))
    except ValueError as error:
        parser.error(str(error))
    injected = []
    for name, bulk in (("config", False), ("file-parameters", True)):
        path = controls[name]
        if path:
            try:
                mapping = _load_mapping(path, tool_name, bulk=bulk)
                injected.extend(_mapping_tokens(parser, mapping, path))
            except (OSError, ValueError, TypeError, json.JSONDecodeError, yaml.YAMLError) as error:
                parser.error(f"could not load {name} file {path!r}: {error}")
    if cli and cli[0] in {"scale-regions", "reference-point"}:
        argv = [cli[0], *injected, *cli[1:]]
    else:
        argv = [*injected, *cli]
    return parser.parse_args(argv)
