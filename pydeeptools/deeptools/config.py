"""Configuration and bulk argument loading for deepToolsFlex command-line tools."""

import json
import os
import sys
from pathlib import Path

import yaml

CONTROL_OPTIONS = {"config", "fileparameters"}
KNOWN_INPUT_PATH_OPTIONS = {
    "matrixfile", "regionsfilename", "scorefilename",
    "signal", "signalplus", "signalminus",
}


def add_config_arguments(parser):
    group = parser.add_argument_group("Configuration files")
    group.add_argument(
        "--config", metavar="FILE",
        help="YAML or JSON file containing tool-scoped default option values. Explicit command-line options take precedence.",
    )
    group.add_argument(
        "--file-parameters", "--fileParameters", "--bulk-supply", "--bulkSupply",
        metavar="FILE", nargs="+",
        help="Bulk option values in YAML, JSON, or a header-based tab-delimited table. The format is detected automatically.",
    )
    return parser


def _normalise(name):
    value = str(name).strip().lstrip("-").replace("_", "").replace("-", "").lower()
    aliases = {"samplelabels": "sampleslabel", "regionfiles": "regionsfilename"}
    return aliases.get(value, value)


def _extract_control(argv, names):
    values = {
        name: [] if name == "file-parameters" else None
        for name in names
    }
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
                if name == "file-parameters":
                    paths = []
                    idx += 1
                    while idx < len(argv) and not argv[idx].startswith("-"):
                        paths.append(argv[idx])
                        idx += 1
                    if not paths:
                        raise ValueError(f"{token} requires at least one file name")
                    values[name].extend(paths)
                else:
                    values[name] = argv[idx + 1]
                    idx += 2
                matched = True
                break
            for alias in aliases:
                if token.startswith(f"{alias}="):
                    value = token.split("=", 1)[1]
                    if name == "file-parameters":
                        values[name].append(value)
                    else:
                        values[name] = value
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


def _resolve_value(value, base_dir, option_name, path_options):
    if isinstance(value, (list, tuple)):
        return [_resolve_value(item, base_dir, option_name, path_options) for item in value]
    if _normalise(option_name) not in path_options or not isinstance(value, str):
        return value
    values = []
    for component in value.split(","):
        component = os.path.expandvars(os.path.expanduser(component.strip()))
        if component.lower() == "none" or component.startswith(
                ("http://", "https://", "ftp://")):
            values.append(component)
            continue
        if component and not os.path.isabs(component):
            component = str((base_dir / component).resolve())
        values.append(component)
    return ",".join(values)


def _table_mapping(path, accepted_options=None, path_options=None):
    """Load independent option columns from a tab-delimited table."""
    text = Path(path).read_text(encoding="utf-8-sig")
    populated = [line for line in text.splitlines() if line.strip()]
    if not populated:
        return {}
    if "\t" in populated[0]:
        headers = [header.strip() for header in populated[0].split("\t")]
    elif len(populated[0].split()) == 1:
        headers = [populated[0].strip()]
    else:
        raise ValueError(
            f"bulk parameter table {path} must have tab-delimited headers")
    if not any(headers):
        raise ValueError(f"bulk parameter table {path} has no header")
    accepted_options = set(accepted_options or ())
    path_options = set(path_options or KNOWN_INPUT_PATH_OPTIONS)
    selected = [
        (index, header) for index, header in enumerate(headers)
        if header and (not accepted_options or _normalise(header) in accepted_options)
    ]
    result = {header: [] for _, header in selected}
    base_dir = Path(path).resolve().parent
    for row_index, line in enumerate(populated[1:], 1):
        cells = line.split("\t")
        for column_index, header in selected:
            value = cells[column_index].strip() if column_index < len(cells) else ""
            if not value:
                if _normalise(header) in {"signal", "signalplus", "signalminus"}:
                    result[header].append("none")
                elif _normalise(header) == "sampleslabel":
                    result[header].append(f"Sample{row_index}")
                continue
            result[header].append(
                _resolve_value(value, base_dir, header, path_options))
    return {key: value for key, value in result.items() if value}


def _load_mapping(path, tool_name, bulk=False, accepted_options=None,
                  path_options=None):
    suffix = Path(path).suffix.lower()
    text = Path(path).read_text(encoding="utf-8-sig")
    first_line = next((line for line in text.splitlines() if line.strip()), "")
    structured_suffix = suffix in {".yaml", ".yml", ".json"}
    structured_content = text.lstrip().startswith(("{", "[", "---")) or ":" in first_line
    if bulk and not structured_suffix and not structured_content:
        return _table_mapping(
            path, accepted_options=accepted_options, path_options=path_options)
    data = _structured_data(path)
    mapping = _tool_mapping(data, tool_name)
    if bulk and accepted_options:
        mapping = {
            key: value for key, value in mapping.items()
            if _normalise(key) in accepted_options
        }
    base_dir = Path(path).resolve().parent
    path_options = set(path_options or ())
    return {
        key: _resolve_value(value, base_dir, key, path_options)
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


def _action_lookup(parser):
    lookup = {}
    for action in _all_actions(parser):
        for option in action.option_strings:
            if option.startswith("--"):
                lookup[_normalise(option)] = action
        lookup[_normalise(action.dest)] = action
    return lookup


def _path_option_lookup(parser):
    """Return normalized options whose values represent filesystem paths."""
    paths = set(KNOWN_INPUT_PATH_OPTIONS)
    for action in _all_actions(parser):
        type_name = getattr(action.type, "__name__", "")
        is_path = type_name in {"existingFile", "writableFile"} or \
            _normalise(action.dest) in KNOWN_INPUT_PATH_OPTIONS
        if not is_path:
            continue
        paths.add(_normalise(action.dest))
        paths.update(_normalise(option) for option in action.option_strings)
    return paths


def _flatten_values(value):
    if isinstance(value, (list, tuple)):
        for item in value:
            if isinstance(item, (list, tuple)):
                yield ",".join(str(part) for part in item if part is not None and str(part) != "")
            elif item is not None and str(item) != "":
                yield str(item)
    elif value is not None:
        yield str(value)


def _merge_mappings(parser, mappings):
    """Merge bulk mappings using each CLI action's value cardinality."""
    actions = _action_lookup(parser)
    merged = {}
    keys = {}
    for mapping in mappings:
        for key, value in mapping.items():
            normalised = _normalise(key)
            existing_key = keys.get(normalised)
            if existing_key is None:
                merged[key] = value
                keys[normalised] = key
                continue
            action = actions.get(normalised)
            if action is not None and action.nargs in ("+", "*"):
                merged[existing_key] = [
                    *list(_flatten_values(merged[existing_key])),
                    *list(_flatten_values(value)),
                ]
            elif isinstance(merged[existing_key], bool) and isinstance(value, bool):
                merged[existing_key] = merged[existing_key] or value
            else:
                merged[existing_key] = value
    return merged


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
    config_path = controls["config"]
    path_options = _path_option_lookup(parser)
    if config_path:
        try:
            mapping = _load_mapping(
                config_path, tool_name, path_options=path_options)
            injected.extend(_mapping_tokens(parser, mapping, config_path))
        except (OSError, ValueError, TypeError, json.JSONDecodeError, yaml.YAMLError) as error:
            parser.error(f"could not load config file {config_path!r}: {error}")
    bulk_paths = controls["file-parameters"]
    if bulk_paths:
        try:
            accepted = set(_option_lookup(parser))
            mappings = [
                _load_mapping(
                    path, tool_name, bulk=True, accepted_options=accepted,
                    path_options=path_options)
                for path in bulk_paths
            ]
            mapping = _merge_mappings(parser, mappings)
            injected.extend(_mapping_tokens(
                parser, mapping, ", ".join(bulk_paths)))
        except (OSError, ValueError, TypeError, json.JSONDecodeError, yaml.YAMLError) as error:
            parser.error(
                f"could not load file-parameters files {bulk_paths!r}: {error}")
    if cli and cli[0] in {"scale-regions", "reference-point"}:
        argv = [cli[0], *injected, *cli[1:]]
    else:
        argv = [*injected, *cli]
    return parser.parse_args(argv)
