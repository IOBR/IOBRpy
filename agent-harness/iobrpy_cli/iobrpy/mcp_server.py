"""
MCP server for native IOBRpy commands.

This module exposes the native ``iobrpy`` subcommands as MCP tools so coding
agents can call the CLI directly instead of re-discovering workflows from
source code. The command list is derived from the real argparse parser in
``iobrpy.main`` and intentionally excludes the non-result ``ai`` orchestrator.
"""

from __future__ import annotations

import argparse
import ast
import importlib.util
import json
import platform
import shlex
import shutil
import subprocess
import sys
import traceback
from dataclasses import dataclass, replace
from importlib import metadata as importlib_metadata
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

from iobrpy_cli.iobrpy import __version__
from iobrpy_cli.iobrpy.command_profiles import COMMAND_PROFILES
from iobrpy_cli.iobrpy.pipeline_map import map_pipeline_path


SUPPORTED_PROTOCOLS = ["2025-11-25", "2025-06-18", "2025-03-26", "2024-11-05"]


@dataclass(frozen=True)
class ArgumentSpec:
    """Metadata for one exposed tool argument."""

    property_name: str
    option_strings: List[str]
    required: bool
    help_text: str
    schema: Dict[str, Any]
    is_flag: bool
    is_boolean_value: bool
    is_array: bool
    is_positional: bool
    origin: str = "native"
    help_group: str = "declared"

    @property
    def preferred_option(self) -> Optional[str]:
        for option in self.option_strings:
            if option.startswith("--"):
                return option
        return self.option_strings[0] if self.option_strings else None


_PARSER_CACHE: Optional[argparse.ArgumentParser] = None
_NATIVE_TOOL_CACHE: Optional[List[Dict[str, Any]]] = None
_HELPER_TOOL_CACHE: Optional[List[Dict[str, Any]]] = None
_TOOL_CACHE: Optional[List[Dict[str, Any]]] = None
_ARGUMENT_CACHE: Optional[Dict[str, List[ArgumentSpec]]] = None
_COMMAND_META_CACHE: Optional[Dict[str, Dict[str, Any]]] = None
_SCRIPT_PARSER_CACHE: Dict[str, argparse.ArgumentParser] = {}
_RULES_CACHE: Optional[Dict[str, Dict[str, Any]]] = None

_HELPER_TOOL_NAMES = {
    "list_native_commands",
    "map_path",
    "recommend_workflow",
    "doctor_environment",
    "analyze_path_task",
}
_INTERNAL_NATIVE_ARGUMENT_PREFIX = "_"


def _command_profile(command_name: str) -> Dict[str, Any]:
    return COMMAND_PROFILES.get(
        command_name,
        {
            "summary": "",
            "detailed_description": "",
            "input_expectations": [],
            "outputs": [],
            "when_to_use": [],
            "use_another_command_when": [],
            "important_optional_parameters": [],
        },
    )


def _pick_rule_text(value: Any) -> str:
    if isinstance(value, dict):
        for key in ("en", "zh"):
            text = value.get(key)
            if isinstance(text, str) and text.strip():
                return text.strip()
        return ""
    if isinstance(value, str):
        return value.strip()
    return ""


def _find_required_params_path() -> Path:
    package_candidate = _find_package_root() / "RAG_MCP" / "iobrpy_required_params.json"
    if package_candidate.exists():
        return package_candidate

    repo_candidate = Path(__file__).resolve().parents[3] / "src" / "iobrpy" / "RAG_MCP" / "iobrpy_required_params.json"
    if repo_candidate.exists():
        return repo_candidate

    raise RuntimeError("Could not locate RAG_MCP/iobrpy_required_params.json.")


def _load_required_param_rules() -> Dict[str, Dict[str, Any]]:
    global _RULES_CACHE
    if _RULES_CACHE is not None:
        return _RULES_CACHE

    raw = json.loads(_find_required_params_path().read_text(encoding="utf-8"))
    if not isinstance(raw, dict):
        raise RuntimeError("iobrpy_required_params.json must contain an object at the top level.")

    rules: Dict[str, Dict[str, Any]] = {}
    for command_name, rule in raw.items():
        if command_name in EXCLUDED_COMMANDS or not isinstance(rule, dict):
            continue

        required = [item for item in rule.get("required", []) if isinstance(item, str)]
        optional = [item for item in rule.get("optional", []) if isinstance(item, str)]
        confirm = [item for item in rule.get("confirm", []) if isinstance(item, str)]
        required_one_of = [
            [item for item in group if isinstance(item, str)]
            for group in rule.get("required_one_of", [])
            if isinstance(group, list)
        ]
        choices = {
            key: [item for item in value if isinstance(item, str)]
            for key, value in (rule.get("choices", {}) or {}).items()
            if isinstance(key, str) and isinstance(value, list)
        }
        param_hints = {
            key: value
            for key, value in (rule.get("param_hints", {}) or {}).items()
            if isinstance(key, str)
        }
        cli_flags = {
            key: value
            for key, value in (rule.get("cli_flags", {}) or {}).items()
            if isinstance(key, str) and isinstance(value, str) and value.strip()
        }
        param_types = {
            key: value
            for key, value in (rule.get("param_types", {}) or {}).items()
            if isinstance(key, str) and isinstance(value, str) and value.strip()
        }
        optional_defaults = {
            key: value
            for key, value in (rule.get("optional_defaults", {}) or {}).items()
            if isinstance(key, str)
        }
        bool_mode = {
            key: value
            for key, value in (rule.get("bool_mode", {}) or {}).items()
            if isinstance(key, str) and isinstance(value, str) and value.strip()
        }
        param_aliases = {
            key: [item for item in value if isinstance(item, str)]
            for key, value in (rule.get("param_aliases", {}) or {}).items()
            if isinstance(key, str) and isinstance(value, list)
        }

        parameter_order: List[str] = []
        for item in required + optional:
            if item not in parameter_order:
                parameter_order.append(item)

        rules[command_name] = {
            "required": required,
            "optional": optional,
            "confirm": confirm,
            "required_one_of": required_one_of,
            "choices": choices,
            "param_hints": param_hints,
            "function_summary": rule.get("function_summary"),
            "notes": rule.get("notes"),
            "optional_defaults": optional_defaults,
            "cli_flags": cli_flags,
            "param_types": param_types,
            "bool_mode": bool_mode,
            "param_aliases": param_aliases,
            "parameter_order": parameter_order,
        }

    _RULES_CACHE = rules
    return rules


def _default_cli_flag_for_key(key: str) -> str:
    return f"--{key}"


def _is_resource_sensitive_parameter(parameter_name: str) -> bool:
    normalized = parameter_name.strip().lstrip("-").replace("-", "_").lower()
    return normalized in RESOURCE_SENSITIVE_PARAMETER_NAMES


def _append_resource_sensitive_description(description: str) -> str:
    text = description.strip()
    if not text:
        return RESOURCE_SENSITIVE_DESCRIPTION
    if RESOURCE_SENSITIVE_DESCRIPTION in text:
        return text
    return f"{text} {RESOURCE_SENSITIVE_DESCRIPTION}"


def _decorate_resource_sensitive_schema(param_name: str, schema: Dict[str, Any]) -> None:
    if not _is_resource_sensitive_parameter(param_name):
        return
    schema["x-iobrpy-resource-sensitive"] = True
    schema["x-iobrpy-resource-probe-recommended"] = True
    schema["x-iobrpy-resource-probe-commands"] = list(RESOURCE_PROBE_COMMANDS)


def _decorate_resource_sensitive_parameter_card(card: Dict[str, Any]) -> Dict[str, Any]:
    parameter = str(card.get("parameter") or "").strip()
    if not _is_resource_sensitive_parameter(parameter):
        return card
    updated = dict(card)
    ask_when = str(updated.get("ask_when") or "").strip()
    resource_ask_when = (
        "Before execution, inspect CPU cores, current CPU load, and available memory on the same host "
        "that will run the command; then ask a concise natural-language question if the user did not "
        "already specify this value."
    )
    updated["decision_type"] = "compute_resource"
    updated["resource_sensitive"] = True
    updated["resource_probe_recommended"] = True
    updated["resource_probe_commands"] = list(RESOURCE_PROBE_COMMANDS)
    updated["resource_probe_scope"] = "execution_host"
    updated["ask_when"] = f"{ask_when} {resource_ask_when}".strip()
    updated["natural_language_confirmation"] = (
        "First inspect CPU and memory usage on the execution host, then recommend a thread or parallelism value; "
        "do not blindly use the default or hard-code 8."
    )
    updated["natural_language_confirmation_zh"] = (
        "先看运行机器的 CPU/内存占用，再建议线程或并行数；不要直接套默认值或硬编码 8。"
    )
    return updated


def _resolve_rule_cli_flag(command_name: str, param_name: str, rule: Dict[str, Any]) -> str:
    cli_flags = rule.get("cli_flags", {}) if isinstance(rule.get("cli_flags", {}), dict) else {}
    flag = cli_flags.get(param_name)
    if isinstance(flag, str) and flag.strip():
        return flag.strip()
    return _default_cli_flag_for_key(param_name)


def _schema_for_param(rule: Dict[str, Any], param_name: str) -> Dict[str, Any]:
    param_types = rule.get("param_types", {}) if isinstance(rule.get("param_types", {}), dict) else {}
    choices = rule.get("choices", {}) if isinstance(rule.get("choices", {}), dict) else {}
    optional_defaults = rule.get("optional_defaults", {}) if isinstance(rule.get("optional_defaults", {}), dict) else {}

    param_type = str(param_types.get(param_name, "string")).strip().lower()
    if param_type == "list":
        schema: Dict[str, Any] = {"type": "array", "items": {"type": "string"}}
    elif param_type == "int":
        schema = {"type": "integer"}
    elif param_type == "float":
        schema = {"type": "number"}
    elif param_type == "bool":
        schema = {"type": "boolean"}
    else:
        schema = {"type": "string"}

    if param_name in choices and isinstance(choices[param_name], list):
        if schema.get("type") == "array":
            schema["items"]["enum"] = list(choices[param_name])
        elif schema.get("type") == "string":
            schema["enum"] = list(choices[param_name])

    if param_name in optional_defaults and optional_defaults[param_name] is not None:
        schema["default"] = optional_defaults[param_name]

    _decorate_resource_sensitive_schema(param_name, schema)
    return schema


def _build_rule_argument_specs(command_name: str, rule: Dict[str, Any]) -> List[ArgumentSpec]:
    specs: List[ArgumentSpec] = []
    required = set(rule.get("required", []))
    param_hints = rule.get("param_hints", {}) if isinstance(rule.get("param_hints", {}), dict) else {}
    param_types = rule.get("param_types", {}) if isinstance(rule.get("param_types", {}), dict) else {}
    bool_mode = rule.get("bool_mode", {}) if isinstance(rule.get("bool_mode", {}), dict) else {}

    for param_name in rule.get("parameter_order", []):
        param_type = str(param_types.get(param_name, "string")).strip().lower()
        mode = str(bool_mode.get(param_name, "")).strip().lower()
        option = _resolve_rule_cli_flag(command_name, param_name, rule)
        schema = _schema_for_param(rule, param_name)
        is_array = schema.get("type") == "array"
        is_bool = param_type == "bool"
        is_boolean_value = is_bool and mode == "value"
        is_flag = is_bool and not is_boolean_value

        help_text = _pick_rule_text(param_hints.get(param_name))
        if _is_resource_sensitive_parameter(param_name):
            help_text = _append_resource_sensitive_description(help_text)

        specs.append(
            ArgumentSpec(
                property_name=param_name,
                option_strings=[option] if option else [],
                required=param_name in required,
                help_text=help_text,
                schema=schema,
                is_flag=is_flag,
                is_boolean_value=is_boolean_value,
                is_array=is_array,
                is_positional=False,
                origin="rules",
                help_group="declared",
            )
        )

    return specs


def _build_confirm_parameters(rule: Dict[str, Any], specs: List[ArgumentSpec]) -> List[Dict[str, Any]]:
    spec_lookup = {spec.property_name: spec for spec in specs}
    confirm_parameters: List[Dict[str, Any]] = []

    for param_name in rule.get("confirm", []):
        spec = spec_lookup.get(param_name)
        if spec is None:
            continue
        confirm_parameters.append(
            _decorate_resource_sensitive_parameter_card(
                {
                    "parameter": param_name,
                    "option_strings": list(spec.option_strings),
                    "display_name": ", ".join(spec.option_strings) if spec.option_strings else param_name,
                    "preferred_option": spec.preferred_option,
                    "required": spec.required,
                    "description": spec.help_text,
                }
            )
        )

    return confirm_parameters


def _build_rule_notes(rule: Dict[str, Any]) -> List[str]:
    notes_text = _pick_rule_text(rule.get("notes"))
    return [notes_text] if notes_text else []


def _schema_choices(spec: ArgumentSpec) -> List[str]:
    if "enum" in spec.schema and isinstance(spec.schema["enum"], list):
        return [str(item) for item in spec.schema["enum"]]
    items = spec.schema.get("items", {})
    if isinstance(items, dict) and isinstance(items.get("enum"), list):
        return [str(item) for item in items["enum"]]
    return []


def _send(obj: Dict[str, Any]) -> None:
    sys.stdout.write(json.dumps(obj, ensure_ascii=False) + "\n")
    sys.stdout.flush()


def _jsonrpc_error(_id: Any, code: int, message: str, data: Optional[Dict[str, Any]] = None) -> None:
    err: Dict[str, Any] = {"code": code, "message": message}
    if data is not None:
        err["data"] = data
    _send({"jsonrpc": "2.0", "id": _id, "error": err})


def _find_native_main_path() -> Path:
    package_spec = importlib.util.find_spec("iobrpy")
    if package_spec and package_spec.submodule_search_locations:
        for location in package_spec.submodule_search_locations:
            candidate = Path(location) / "main.py"
            if candidate.exists():
                return candidate

    module_spec = importlib.util.find_spec("iobrpy.main")
    if module_spec and module_spec.origin:
        candidate = Path(module_spec.origin)
        if candidate.exists():
            return candidate

    raise RuntimeError("Could not locate iobrpy/main.py for MCP tool generation.")


def _find_package_root() -> Path:
    return _find_native_main_path().parent


def _find_command_source_path(command_name: str) -> Optional[Path]:
    relative = FORWARDED_PARSER_RELATIVE_PATHS.get(command_name)
    if relative is None:
        return None
    candidate = _find_package_root() / relative
    return candidate if candidate.exists() else None


def _ast_value(node: ast.AST) -> Any:
    if isinstance(node, ast.Constant):
        return node.value
    if isinstance(node, ast.List):
        return [_ast_value(item) for item in node.elts]
    if isinstance(node, ast.Tuple):
        return tuple(_ast_value(item) for item in node.elts)
    if isinstance(node, ast.Set):
        return {_ast_value(item) for item in node.elts}
    if isinstance(node, ast.Dict):
        return {_ast_value(key): _ast_value(value) for key, value in zip(node.keys, node.values)}
    if isinstance(node, ast.UnaryOp) and isinstance(node.op, ast.USub):
        return -_ast_value(node.operand)
    if isinstance(node, ast.Name):
        builtin_values = {
            "True": True,
            "False": False,
            "None": None,
            "int": int,
            "float": float,
            "str": str,
            "bool": bool,
        }
        if node.id in builtin_values:
            return builtin_values[node.id]
    if isinstance(node, ast.Attribute):
        return ast.unparse(node)
    if isinstance(node, ast.Lambda):
        return bool
    if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id == "set":
        if not node.args:
            return set()
        if len(node.args) == 1:
            arg_value = _ast_value(node.args[0])
            return set(arg_value)
    raise ValueError(f"Unsupported AST node in parser extraction: {ast.dump(node)}")


def _build_parser_from_source(main_path: Path) -> argparse.ArgumentParser:
    source = main_path.read_text(encoding="utf-8")
    module = ast.parse(source, filename=str(main_path))
    main_function = next(
        (node for node in module.body if isinstance(node, ast.FunctionDef) and node.name == "main"),
        None,
    )
    if main_function is None:
        raise RuntimeError(f"Could not find main() in {main_path}")

    parser = argparse.ArgumentParser(prog="iobrpy")
    subparsers = parser.add_subparsers(dest="command", required=True)
    parser_vars: Dict[str, argparse.ArgumentParser] = {}

    for statement in main_function.body:
        if isinstance(statement, ast.Assign) and isinstance(statement.value, ast.Call):
            call = statement.value
            target_names = [target.id for target in statement.targets if isinstance(target, ast.Name)]
        elif isinstance(statement, ast.Expr) and isinstance(statement.value, ast.Call):
            call = statement.value
            target_names = []
        else:
            continue

        if not isinstance(call.func, ast.Attribute) or not isinstance(call.func.value, ast.Name):
            continue

        if call.func.value.id == "subparsers" and call.func.attr == "add_parser":
            if not target_names:
                continue
            command_name = _ast_value(call.args[0])
            parser_kwargs: Dict[str, Any] = {}
            for keyword in call.keywords:
                if keyword.arg in {"help", "description"}:
                    parser_kwargs[keyword.arg] = _ast_value(keyword.value)
            parser_vars[target_names[0]] = subparsers.add_parser(command_name, **parser_kwargs)
            continue

        owner = parser_vars.get(call.func.value.id)
        if owner is None or call.func.attr != "add_argument":
            continue

        arg_strings = [_ast_value(arg) for arg in call.args]
        arg_kwargs: Dict[str, Any] = {}
        for keyword in call.keywords:
            if keyword.arg is None:
                continue
            arg_kwargs[keyword.arg] = _ast_value(keyword.value)
        owner.add_argument(*arg_strings, **arg_kwargs)

    return parser


def _build_standalone_parser_from_source(source_path: Path) -> argparse.ArgumentParser:
    source = source_path.read_text(encoding="utf-8")
    module = ast.parse(source, filename=str(source_path))
    target_function = next(
        (
            node
            for node in module.body
            if isinstance(node, ast.FunctionDef) and node.name in {"build_arg_parser", "main"}
        ),
        None,
    )
    if target_function is None:
        raise RuntimeError(f"Could not find a parser-building function in {source_path}")

    parser_vars: Dict[str, argparse.ArgumentParser] = {}
    parser_order: List[str] = []

    for statement in target_function.body:
        if not isinstance(statement, ast.Assign) or not isinstance(statement.value, ast.Call):
            continue

        call = statement.value
        if not isinstance(call.func, ast.Attribute):
            continue
        if not isinstance(call.func.value, ast.Name):
            continue
        if call.func.value.id != "argparse" or call.func.attr != "ArgumentParser":
            continue

        parser_kwargs: Dict[str, Any] = {}
        for keyword in call.keywords:
            if keyword.arg in {"prog", "description"}:
                parser_kwargs[keyword.arg] = _ast_value(keyword.value)
        parser = argparse.ArgumentParser(**parser_kwargs)

        for target in statement.targets:
            if isinstance(target, ast.Name):
                parser_vars[target.id] = parser
                parser_order.append(target.id)

    if not parser_order:
        raise RuntimeError(f"Could not construct parser from {source_path}")

    for statement in target_function.body:
        call: Optional[ast.Call] = None
        if isinstance(statement, ast.Expr) and isinstance(statement.value, ast.Call):
            call = statement.value
        elif isinstance(statement, ast.Assign) and isinstance(statement.value, ast.Call):
            call = statement.value
        if call is None:
            continue

        if not isinstance(call.func, ast.Attribute) or not isinstance(call.func.value, ast.Name):
            continue

        owner = parser_vars.get(call.func.value.id)
        if owner is None or call.func.attr != "add_argument":
            continue

        arg_strings = [_ast_value(arg) for arg in call.args]
        arg_kwargs: Dict[str, Any] = {}
        for keyword in call.keywords:
            if keyword.arg is None:
                continue
            arg_kwargs[keyword.arg] = _ast_value(keyword.value)
        owner.add_argument(*arg_strings, **arg_kwargs)

    return parser_vars[parser_order[0]]


def _capture_native_parser() -> argparse.ArgumentParser:
    global _PARSER_CACHE
    if _PARSER_CACHE is not None:
        return _PARSER_CACHE

    parser = _build_parser_from_source(_find_native_main_path())
    _PARSER_CACHE = parser
    return parser


def _capture_script_parser(command_name: str) -> Optional[argparse.ArgumentParser]:
    if command_name in _SCRIPT_PARSER_CACHE:
        return _SCRIPT_PARSER_CACHE[command_name]

    source_path = _find_command_source_path(command_name)
    if source_path is None:
        return None

    parser = _build_standalone_parser_from_source(source_path)
    _SCRIPT_PARSER_CACHE[command_name] = parser
    return parser


def _extract_top_level_value_from_source(source_path: Path, name: str) -> Any:
    source = source_path.read_text(encoding="utf-8")
    module = ast.parse(source, filename=str(source_path))
    for statement in module.body:
        value: Optional[ast.AST] = None
        if isinstance(statement, ast.Assign):
            targets = statement.targets
            if any(isinstance(target, ast.Name) and target.id == name for target in targets):
                value = statement.value
        elif isinstance(statement, ast.AnnAssign):
            if isinstance(statement.target, ast.Name) and statement.target.id == name:
                value = statement.value
        if value is not None:
            return _ast_value(value)
    return None


def _get_subparsers(parser: argparse.ArgumentParser) -> Dict[str, argparse.ArgumentParser]:
    for action in parser._actions:
        if isinstance(action, argparse._SubParsersAction):
            return dict(action.choices)
    raise RuntimeError("Native iobrpy parser does not expose subcommands.")


def _schema_type_for_action(action: argparse.Action) -> str:
    if isinstance(action, (argparse._StoreTrueAction, argparse._StoreFalseAction)):
        return "boolean"
    if getattr(action, "type", None) is int:
        return "integer"
    if getattr(action, "type", None) is float:
        return "number"
    if isinstance(getattr(action, "default", None), bool):
        return "boolean"
    return "string"


def _default_is_meaningful(action: argparse.Action) -> bool:
    return (
        action.default is not argparse.SUPPRESS
        and action.default is not None
        and not isinstance(action, argparse._HelpAction)
    )


def _action_property_name(action: argparse.Action) -> str:
    long_opts = [opt for opt in action.option_strings if opt.startswith("--")]
    if long_opts:
        return long_opts[0].lstrip("-")
    if action.option_strings:
        return action.dest
    return action.dest


def _action_to_argument_spec(action: argparse.Action) -> ArgumentSpec:
    is_flag = isinstance(action, (argparse._StoreTrueAction, argparse._StoreFalseAction))
    is_positional = not action.option_strings
    property_name = _action_property_name(action)
    value_type = _schema_type_for_action(action)
    is_array = action.nargs in ("+", "*") or (isinstance(action.nargs, int) and action.nargs > 1)

    schema: Dict[str, Any]
    if is_array:
        schema = {
            "type": "array",
            "items": {"type": value_type},
        }
    else:
        schema = {"type": value_type}

    if getattr(action, "choices", None):
        schema["enum"] = list(action.choices)

    if is_flag:
        schema["default"] = False
    elif _default_is_meaningful(action):
        schema["default"] = action.default

    help_text = action.help or ""
    if action.option_strings:
        help_text = f"Flags: {', '.join(action.option_strings)}. {help_text}".strip()

    return ArgumentSpec(
        property_name=property_name,
        option_strings=list(action.option_strings),
        required=bool(action.required),
        help_text=help_text,
        schema=schema,
        is_flag=is_flag,
        is_boolean_value=(value_type == "boolean" and not is_flag),
        is_array=is_array,
        is_positional=is_positional,
    )


def _specs_from_parser(parser: argparse.ArgumentParser, *, origin: str, help_group: str) -> List[ArgumentSpec]:
    specs: List[ArgumentSpec] = []
    for action in parser._actions:
        if isinstance(action, argparse._HelpAction):
            continue
        specs.append(replace(_action_to_argument_spec(action), origin=origin, help_group=help_group))
    return specs


def _dedupe_specs(specs: List[ArgumentSpec]) -> List[ArgumentSpec]:
    deduped: List[ArgumentSpec] = []
    seen: set[str] = set()
    for spec in specs:
        if spec.property_name in seen:
            continue
        deduped.append(spec)
        seen.add(spec.property_name)
    return deduped


def _build_routed_specs(
    command_name: str,
    subparser_lookup: Dict[str, argparse.ArgumentParser],
    command_specs: Dict[str, List[ArgumentSpec]],
) -> List[ArgumentSpec]:
    source_path = _find_command_source_path(command_name)
    if source_path is None:
        return []

    flag_buckets = _extract_top_level_value_from_source(source_path, "FLAG_BUCKETS") or {}
    if not isinstance(flag_buckets, dict):
        return []

    routed_specs: List[ArgumentSpec] = []
    forwarded_parsers = {
        name: _capture_script_parser(name)
        for name in FORWARDED_PARSER_RELATIVE_PATHS
        if _capture_script_parser(name) is not None
    }

    for target_command, flags in flag_buckets.items():
        if not isinstance(flags, (set, list, tuple)):
            continue

        target_specs = command_specs.get(target_command)
        if target_specs is None:
            target_parser = forwarded_parsers.get(target_command) or subparser_lookup.get(target_command)
            if target_parser is None:
                continue
            target_specs = _specs_from_parser(
                target_parser,
                origin=f"routed:{target_command}",
                help_group="routed",
            )
            command_specs[target_command] = target_specs

        for flag_name in flags:
            if not isinstance(flag_name, str):
                continue
            match = next(
                (
                    spec
                    for spec in target_specs
                    if spec.property_name == flag_name or spec.property_name.lower() == flag_name.lower()
                ),
                None,
            )
            if match is None:
                continue
            routed_specs.append(
                replace(
                    match,
                    required=False,
                    origin=f"routed:{target_command}",
                    help_group="routed",
                    help_text=f"Routed to `{target_command}`. {match.help_text}".strip(),
                )
            )

    return routed_specs


def _normalize_important_optional_parameters(
    command_name: str,
    merged_specs: List[ArgumentSpec],
    profile: Dict[str, Any],
) -> List[Dict[str, Any]]:
    spec_lookup = {spec.property_name: spec for spec in merged_specs}
    normalized: List[Dict[str, Any]] = []

    for item in profile.get("important_optional_parameters", []):
        if not isinstance(item, dict):
            continue

        parameter = item.get("parameter")
        if not isinstance(parameter, str):
            continue

        spec = spec_lookup.get(parameter)
        if spec is None:
            continue
        if spec.required:
            continue

        default_behavior = str(item.get("native_default_behavior", "")).strip()
        if not default_behavior:
            if spec.is_flag and spec.schema.get("default") is False:
                default_behavior = "Native default is false/off."
            elif "default" in spec.schema:
                default_behavior = f"Native default: {spec.schema['default']}"

        normalized.append(
            _decorate_resource_sensitive_parameter_card(
                {
                    "parameter": parameter,
                    "option_strings": list(spec.option_strings),
                    "display_name": ", ".join(spec.option_strings) if spec.option_strings else parameter,
                    "preferred_option": spec.preferred_option,
                    "origin": spec.origin,
                    "help_group": spec.help_group,
                    "why_it_matters": str(item.get("why_it_matters", "")).strip(),
                    "native_default_behavior": default_behavior,
                    "ask_when": str(item.get("ask_when", "")).strip(),
                    "help_text": spec.help_text,
                    "description": spec.help_text,
                }
            )
        )

    return normalized


def _merge_parameter_cards_by_parameter(*groups: Sequence[Dict[str, Any]]) -> List[Dict[str, Any]]:
    merged: List[Dict[str, Any]] = []
    seen: set[str] = set()
    for group in groups:
        for item in group:
            if not isinstance(item, dict):
                continue
            parameter = str(item.get("parameter") or "").strip()
            if not parameter or parameter in seen:
                continue
            merged.append(item)
            seen.add(parameter)
    return merged


def _build_command_metadata(parser: argparse.ArgumentParser) -> Dict[str, Dict[str, Any]]:
    global _ARGUMENT_CACHE, _COMMAND_META_CACHE
    if _ARGUMENT_CACHE is not None and _COMMAND_META_CACHE is not None:
        return _COMMAND_META_CACHE

    metadata: Dict[str, Dict[str, Any]] = {}
    rules = _load_required_param_rules()
    required_params_path = _find_required_params_path()

    for command_name, rule in rules.items():
        profile = _command_profile(command_name)
        declared_specs = _build_rule_argument_specs(command_name, rule)
        summary_text = _pick_rule_text(rule.get("function_summary")) or profile["summary"] or command_name
        source_paths = [str(required_params_path)]
        command_source_path = _find_command_source_path(command_name)
        if command_source_path is not None:
            source_paths.append(str(command_source_path))
        else:
            source_paths.append(str(_find_native_main_path()))

        confirm_parameters = _build_confirm_parameters(rule, declared_specs)
        important_optional_parameters = _merge_parameter_cards_by_parameter(
            confirm_parameters,
            _normalize_important_optional_parameters(command_name, declared_specs, profile),
        )

        metadata[command_name] = {
            "description": summary_text,
            "argument_specs": declared_specs,
            "declared_specs": declared_specs,
            "routed_specs": [],
            "source_paths": source_paths,
            "summary": summary_text,
            "detailed_description": profile.get("detailed_description", ""),
            "input_expectations": profile["input_expectations"],
            "outputs": profile["outputs"],
            "when_to_use": profile["when_to_use"],
            "use_another_command_when": profile["use_another_command_when"],
            "confirm_parameters": confirm_parameters,
            "important_optional_parameters": important_optional_parameters,
            "project_context_notes": list(profile.get("project_context_notes", [])),
            "default_behaviors": [],
            "notes": _build_rule_notes(rule),
            "required_parameter_names": list(rule.get("required", [])),
            "optional_parameter_names": list(rule.get("optional", [])),
            "confirm_parameter_names": list(rule.get("confirm", [])),
            "required_one_of": list(rule.get("required_one_of", [])),
            "cli_flags": dict(rule.get("cli_flags", {})),
            "param_hints": dict(rule.get("param_hints", {})),
            "parameter_source": str(required_params_path),
        }

    _ARGUMENT_CACHE = {name: data["argument_specs"] for name, data in metadata.items()}
    _COMMAND_META_CACHE = metadata
    return metadata


def _build_command_argument_specs(parser: argparse.ArgumentParser) -> Dict[str, List[ArgumentSpec]]:
    return {name: data["argument_specs"] for name, data in _build_command_metadata(parser).items()}


def build_tools_from_parser(parser: argparse.ArgumentParser) -> List[Dict[str, Any]]:
    command_metadata = _build_command_metadata(parser)
    tools: List[Dict[str, Any]] = []

    for command_name, meta in command_metadata.items():
        properties: Dict[str, Any] = {}
        required: List[str] = list(meta.get("required_parameter_names", []))

        for spec in meta["argument_specs"]:
            properties[spec.property_name] = dict(spec.schema)
            if spec.help_text:
                properties[spec.property_name]["description"] = spec.help_text
            if spec.option_strings:
                properties[spec.property_name]["x-cli-flags"] = list(spec.option_strings)

        input_schema: Dict[str, Any] = {
            "type": "object",
            "properties": properties,
            "required": required,
            "additionalProperties": False,
        }
        if meta.get("required_one_of"):
            input_schema["anyOf"] = [{"required": group} for group in meta["required_one_of"] if group]

        tools.append(
            {
                "name": command_name,
                "title": f"iobrpy {command_name}",
                "description": " ".join(
                    part
                    for part in [
                        f"Native iobrpy command `{command_name}`.",
                        str(meta["summary"]).strip(),
                        str(meta["detailed_description"]).strip(),
                    ]
                    if part
                ),
                "inputSchema": {
                    **input_schema,
                },
                "annotations": {
                    "sourcePaths": meta["source_paths"],
                    "parameterSource": meta.get("parameter_source"),
                    "summary": meta["summary"],
                    "detailedDescription": meta["detailed_description"],
                    "inputExpectations": meta["input_expectations"],
                    "outputs": meta["outputs"],
                    "whenToUse": meta["when_to_use"],
                    "useAnotherCommandWhen": meta["use_another_command_when"],
                    "confirmParameters": meta["confirm_parameters"],
                    "importantOptionalParameters": meta["important_optional_parameters"],
                    "resourceSensitiveParameters": [
                        item for item in meta["important_optional_parameters"]
                        if isinstance(item, dict) and item.get("resource_sensitive")
                    ],
                    "defaultBehaviors": meta["default_behaviors"],
                    "notes": meta["notes"],
                    "requiredParameters": meta.get("required_parameter_names", []),
                    "optionalParameters": meta.get("optional_parameter_names", []),
                    "requiredOneOf": meta.get("required_one_of", []),
                    "routedArguments": [],
                },
            }
        )

    return tools


def get_native_tools() -> List[Dict[str, Any]]:
    global _NATIVE_TOOL_CACHE
    if _NATIVE_TOOL_CACHE is None:
        _NATIVE_TOOL_CACHE = build_tools_from_parser(_capture_native_parser())
    return _NATIVE_TOOL_CACHE


def get_helper_tools() -> List[Dict[str, Any]]:
    global _HELPER_TOOL_CACHE
    if _HELPER_TOOL_CACHE is None:
        _HELPER_TOOL_CACHE = _build_helper_tools()
    return _HELPER_TOOL_CACHE


def get_tools() -> List[Dict[str, Any]]:
    global _TOOL_CACHE
    if _TOOL_CACHE is None:
        _TOOL_CACHE = [*get_helper_tools(), *get_native_tools()]
    return _TOOL_CACHE


def get_command_metadata(command_name: str) -> Dict[str, Any]:
    metadata = _build_command_metadata(_capture_native_parser())
    if command_name not in metadata:
        raise KeyError(command_name)
    return metadata[command_name]


def render_command_help(command_name: str) -> str:
    meta = get_command_metadata(command_name)
    declared_specs: List[ArgumentSpec] = meta["declared_specs"]
    required_specs = [spec for spec in declared_specs if spec.required]
    optional_specs = [spec for spec in declared_specs if not spec.required]

    usage_parts = [f"iobrpy-cli {command_name}"]
    for spec in declared_specs:
        label = spec.preferred_option or spec.property_name
        if spec.is_positional:
            label = spec.property_name.upper()
        if spec.is_flag:
            token = label
        elif spec.is_array:
            token = f"{label} ..."
        else:
            token = f"{label} VALUE"
        usage_parts.append(token if spec.required else f"[{token}]")
    usage = " ".join(usage_parts)

    lines = [f"Usage: {usage}", ""]
    lines.append(str(meta["summary"]).strip())
    if meta["detailed_description"]:
        lines.append("")
        lines.append(str(meta["detailed_description"]).strip())
    lines.append("")

    if meta["input_expectations"]:
        lines.append("Input Expectations:")
        for item in meta["input_expectations"]:
            lines.append(f"  - {item}")
        lines.append("")

    if meta["outputs"]:
        lines.append("Produces:")
        for item in meta["outputs"]:
            lines.append(f"  - {item}")
        lines.append("")

    if meta["when_to_use"]:
        lines.append("Use This Command When:")
        for item in meta["when_to_use"]:
            lines.append(f"  - {item}")
        lines.append("")

    if meta["use_another_command_when"]:
        lines.append("Prefer Another Command When:")
        for item in meta["use_another_command_when"]:
            lines.append(f"  - {item}")
        lines.append("")

    if meta.get("required_one_of"):
        lines.append("One Of These Parameter Groups Is Required:")
        for group in meta["required_one_of"]:
            rendered = ", ".join(group)
            lines.append(f"  - {rendered}")
        lines.append("")

    if meta["confirm_parameters"]:
        lines.append("Parameters To Confirm:")
        for item in meta["confirm_parameters"]:
            lines.append(f"  {item['display_name']}")
            if item["description"]:
                lines.append(f"    {item['description']}")
        lines.append("")

    if required_specs:
        lines.append("Required Parameters:")
        for spec in required_specs:
            flag_display = ", ".join(spec.option_strings) if spec.option_strings else spec.property_name
            lines.append(f"  {flag_display}")
            if spec.help_text:
                lines.append(f"    {spec.help_text}")
            choices = _schema_choices(spec)
            if choices:
                lines.append(f"    Choices: {', '.join(choices)}")
            if "default" in spec.schema:
                lines.append(f"    Default: {spec.schema['default']}")
        lines.append("")

    if optional_specs:
        lines.append("Optional Parameters:")
        for spec in optional_specs:
            flag_display = ", ".join(spec.option_strings) if spec.option_strings else spec.property_name
            lines.append(f"  {flag_display}")
            if spec.help_text:
                lines.append(f"    {spec.help_text}")
            choices = _schema_choices(spec)
            if choices:
                lines.append(f"    Choices: {', '.join(choices)}")
            if "default" in spec.schema:
                lines.append(f"    Default: {spec.schema['default']}")
        lines.append("")

    if meta["notes"]:
        lines.append("Notes:")
        for item in meta["notes"]:
            lines.append(f"  - {item}")
        lines.append("")

    if meta["source_paths"]:
        lines.append("Semantic Sources:")
        for path in meta["source_paths"]:
            lines.append(f"  - {path}")

    return "\n".join(lines).rstrip() + "\n"


def _serialize_value(value: Any, spec: ArgumentSpec) -> str:
    if spec.is_boolean_value:
        return "true" if bool(value) else "false"
    return str(value)


def validate_native_cli_argv(command_name: str, argv: Sequence[str]) -> None:
    meta = get_command_metadata(command_name)
    option_lookup: Dict[str, ArgumentSpec] = {}
    for spec in meta["argument_specs"]:
        for option in spec.option_strings:
            option_lookup[option] = spec

    provided: set[str] = set()
    index = 0
    args = list(argv)
    while index < len(args):
        token = args[index]
        if token in {"-h", "--help"}:
            return
        if not token.startswith("-"):
            raise ValueError(f"Unexpected positional argument for {command_name}: {token}")

        spec = option_lookup.get(token)
        if spec is None:
            allowed = ", ".join(sorted(option_lookup))
            raise ValueError(f"Unsupported option for {command_name}: {token}. Allowed options: {allowed}")

        provided.add(spec.property_name)
        if spec.is_flag:
            index += 1
            continue

        if spec.is_array:
            values: List[str] = []
            index += 1
            while index < len(args) and not args[index].startswith("-"):
                values.append(args[index])
                index += 1
            if not values:
                raise ValueError(f"Option {token} requires at least one value.")
            choices = _schema_choices(spec)
            if choices:
                invalid = [value for value in values if value not in choices]
                if invalid:
                    raise ValueError(
                        f"Unsupported value(s) for {token}: {', '.join(invalid)}. Choices: {', '.join(choices)}"
                    )
            continue

        index += 1
        if index >= len(args):
            raise ValueError(f"Option {token} requires a value.")
        value = args[index]
        choices = _schema_choices(spec)
        if choices and value not in choices:
            raise ValueError(f"Unsupported value for {token}: {value}. Choices: {', '.join(choices)}")
        index += 1

    missing_required = [
        name for name in meta.get("required_parameter_names", [])
        if name not in provided
    ]
    if missing_required:
        raise ValueError(f"Missing required parameters for {command_name}: {', '.join(missing_required)}")

    required_one_of = meta.get("required_one_of", [])
    if required_one_of:
        group_satisfied = any(all(name in provided for name in group) for group in required_one_of if group)
        if not group_satisfied:
            rendered = " | ".join(",".join(group) for group in required_one_of if group)
            raise ValueError(f"{command_name} requires one of these parameter groups: {rendered}")


def _build_cli_argv(command_name: str, arguments: Dict[str, Any]) -> List[str]:
    command_specs = _build_command_argument_specs(_capture_native_parser())
    if command_name not in command_specs:
        raise ValueError(f"Unknown or unsupported iobrpy command: {command_name}")

    allowed_keys = {spec.property_name for spec in command_specs[command_name]}
    unknown_keys = sorted(set(arguments) - allowed_keys)
    if unknown_keys:
        raise ValueError(f"Unsupported arguments for {command_name}: {', '.join(unknown_keys)}")

    meta = get_command_metadata(command_name)
    missing_required = [
        name for name in meta.get("required_parameter_names", [])
        if arguments.get(name) in (None, "", [])
    ]
    if missing_required:
        raise ValueError(f"Missing required arguments for {command_name}: {', '.join(missing_required)}")

    required_one_of = meta.get("required_one_of", [])
    if required_one_of:
        group_satisfied = any(
            all(arguments.get(name) not in (None, "", []) for name in group)
            for group in required_one_of
            if group
        )
        if not group_satisfied:
            rendered = " | ".join(",".join(group) for group in required_one_of if group)
            raise ValueError(f"{command_name} requires one of these parameter groups: {rendered}")

    argv: List[str] = [command_name]
    for spec in command_specs[command_name]:
        if spec.property_name not in arguments:
            continue

        value = arguments[spec.property_name]
        if value is None:
            continue

        if spec.is_flag:
            if value:
                if spec.preferred_option is None:
                    raise ValueError(f"Flag argument {spec.property_name} has no CLI option string.")
                argv.append(spec.preferred_option)
            continue

        if spec.is_positional:
            if spec.is_array:
                if not isinstance(value, list):
                    raise ValueError(f"Argument {spec.property_name} must be a list.")
                argv.extend(_serialize_value(item, spec) for item in value)
            else:
                argv.append(_serialize_value(value, spec))
            continue

        if spec.preferred_option is None:
            raise ValueError(f"Argument {spec.property_name} has no CLI option string.")
        argv.append(spec.preferred_option)
        if spec.is_array:
            if not isinstance(value, list):
                raise ValueError(f"Argument {spec.property_name} must be a list.")
            argv.extend(_serialize_value(item, spec) for item in value)
        else:
            argv.append(_serialize_value(value, spec))
    return argv


def _normalize_suffixes(path: Path) -> List[str]:
    return [suffix.lower() for suffix in path.suffixes]


def _is_fastq_file(path: Path) -> bool:
    suffixes = _normalize_suffixes(path)
    if suffixes[-2:] in ([".fastq", ".gz"], [".fq", ".gz"]):
        return True
    if suffixes[-1:] in ([".fastq"], [".fq"]):
        return True
    return False


def _is_bam_like(path: Path) -> bool:
    return path.suffix.lower() in {".bam", ".cram"}


def _looks_like_matrix_file(path: Path) -> bool:
    return path.suffix.lower() in {".csv", ".tsv", ".txt", ".gz"}


def _summarize_fastq_dir(path: Path) -> Dict[str, Any]:
    fastq_files = sorted(p for p in path.iterdir() if p.is_file() and _is_fastq_file(p))
    r1_files = [
        p for p in fastq_files
        if any(tag in p.name for tag in ("_R1", "_1.", "_1_", ".R1.", ".1.fastq", ".1.fq"))
    ]
    r2_files = [
        p for p in fastq_files
        if any(tag in p.name for tag in ("_R2", "_2.", "_2_", ".R2.", ".2.fastq", ".2.fq"))
    ]
    return {
        "kind": "fastq_directory",
        "fastq_count": len(fastq_files),
        "r1_count": len(r1_files),
        "r2_count": len(r2_files),
        "paired": bool(r1_files and len(r1_files) == len(r2_files)),
        "examples": [p.name for p in fastq_files[:5]],
    }


def _summarize_bam_dir(path: Path) -> Dict[str, Any]:
    bam_files = sorted(p for p in path.iterdir() if p.is_file() and _is_bam_like(p))
    return {
        "kind": "bam_directory",
        "bam_count": len(bam_files),
        "examples": [p.name for p in bam_files[:5]],
    }


def _summarize_matrix_file(path: Path) -> Dict[str, Any]:
    summary: Dict[str, Any] = {
        "kind": "expression_matrix_file",
        "path": str(path),
        "size_bytes": path.stat().st_size,
    }
    try:
        import pandas as pd

        read_kwargs: Dict[str, Any] = {"nrows": 5}
        lower_name = path.name.lower()
        if lower_name.endswith(".csv"):
            read_kwargs["sep"] = ","
        elif lower_name.endswith((".tsv", ".txt", ".tsv.gz", ".txt.gz")):
            read_kwargs["sep"] = "\t"
        else:
            read_kwargs["sep"] = None
            read_kwargs["engine"] = "python"
        preview = pd.read_csv(path, **read_kwargs)
        summary["columns"] = list(preview.columns[:8])
        summary["preview_rows"] = int(preview.shape[0])
    except Exception as exc:
        summary["preview_error"] = str(exc)
    return summary


def _detect_input_summary(path: Path) -> Dict[str, Any]:
    if not path.exists():
        return {"kind": "missing", "path": str(path)}

    if path.is_dir():
        fastq_summary = _summarize_fastq_dir(path)
        if fastq_summary["fastq_count"] > 0:
            return fastq_summary

        bam_summary = _summarize_bam_dir(path)
        if bam_summary["bam_count"] > 0:
            return bam_summary

        return {
            "kind": "directory",
            "entry_count": len(list(path.iterdir())),
            "path": str(path),
        }

    if path.is_file() and _looks_like_matrix_file(path):
        return _summarize_matrix_file(path)

    return {
        "kind": "file",
        "path": str(path),
        "size_bytes": path.stat().st_size if path.exists() else None,
    }


def _safe_command_metadata_lookup(command_name: str) -> Dict[str, Any]:
    try:
        return get_command_metadata(command_name)
    except Exception:
        return {"important_optional_parameters": [], "confirm_parameters": [], "required_parameter_names": []}


def _native_command_summary_payload() -> List[Dict[str, Any]]:
    summaries: List[Dict[str, Any]] = []
    for tool in get_native_tools():
        meta = get_command_metadata(tool["name"])
        schema = tool.get("inputSchema", {})
        properties = schema.get("properties", {})
        required = list(schema.get("required", []))
        optional = [name for name in properties.keys() if name not in required]
        summaries.append(
            {
                "name": tool["name"],
                "title": tool.get("title"),
                "description": tool.get("description"),
                "summary": meta.get("summary", ""),
                "detailed_description": meta.get("detailed_description", ""),
                "input_expectations": meta.get("input_expectations", []),
                "outputs": meta.get("outputs", []),
                "when_to_use": meta.get("when_to_use", []),
                "use_another_command_when": meta.get("use_another_command_when", []),
                "confirm_parameters": meta.get("confirm_parameters", []),
                "important_optional_parameters": meta.get("important_optional_parameters", []),
                "required_args": required,
                "optional_args": optional,
                "required_one_of": meta.get("required_one_of", []),
                "routed_optional_args": [],
                "default_behaviors": meta.get("default_behaviors", []),
                "notes": meta.get("notes", []),
                "supports_extra_args": False,
            }
        )
    return summaries


def _recommend_for_summary(summary: Dict[str, Any], task: str) -> Dict[str, Any]:
    task_text = (task or "").lower()
    kind = summary.get("kind")

    if kind == "fastq_directory":
        meta = _safe_command_metadata_lookup("runall")
        known = {"fastq"}
        missing = [
            name for name in meta.get("required_parameter_names", [])
            if name not in known
        ]
        if "star" in task_text:
            mode = "star"
        elif "salmon" in task_text:
            mode = "salmon"
        else:
            mode = None
        if mode and "mode" in missing:
            missing.remove("mode")
        return {
            "recommended_command": "runall",
            "why": (
                "Detected a FASTQ directory. According to RAG_MCP/iobrpy_required_params.json, "
                "`runall` is the workflow entrypoint for this kind of input."
            ),
            "suggested_cli": "iobrpy runall --fastq <path_fastq_dir> --outdir <path_output_dir> --mode <salmon|star> --index <path_salmon_index|path_star_index> --threads <threads> --batch_size <batch_size> --project <project_name>",
            "suggested_harness_cli": "iobrpy-cli runall --fastq <path_fastq_dir> --outdir <path_output_dir> --mode <salmon|star> --index <path_salmon_index|path_star_index> --threads <threads> --batch_size <batch_size> --project <project_name>",
            "assumptions": [f"Detected {summary.get('fastq_count', 0)} FASTQ files"],
            "missing_parameters": missing,
            "confirm_parameters": meta.get("confirm_parameters", []),
            "important_optional_parameters": meta.get("important_optional_parameters", []),
            "confirmation_guidance": (
                "Confirm the parameters listed in recommendation.confirm_parameters. The command surface "
                "is intentionally constrained to RAG_MCP/iobrpy_required_params.json."
            ),
            "notes": [
                "The FASTQ path itself is already known from the detected input.",
            ],
        }

    if kind == "expression_matrix_file":
        meta = _safe_command_metadata_lookup("tme_profile")
        return {
            "recommended_command": "tme_profile",
            "why": (
                "Detected an expression matrix file. According to RAG_MCP/iobrpy_required_params.json, "
                "`tme_profile` is the matching workflow for an existing expression matrix."
            ),
            "suggested_cli": "iobrpy tme_profile --input <path_tpm_matrix> --output <path_tme_profile_outdir> --threads <threads>",
            "suggested_harness_cli": "iobrpy-cli tme_profile --input <path_tpm_matrix> --output <path_tme_profile_outdir> --threads <threads>",
            "assumptions": ["The matrix is genes x samples and TPM-like."],
            "missing_parameters": [
                name for name in meta.get("required_parameter_names", [])
                if name not in {"input"}
            ],
            "confirm_parameters": meta.get("confirm_parameters", []),
            "important_optional_parameters": meta.get("important_optional_parameters", []),
            "confirmation_guidance": (
                "Use the JSON-defined parameter set only. For tme_profile, the matrix path is already known from the detected input."
            ),
            "notes": [
                "If the matrix is counts instead of TPM-like values, use count2tpm first.",
            ],
        }

    if kind == "bam_directory":
        meta = _safe_command_metadata_lookup("hla_typing")
        return {
            "recommended_command": "hla_typing",
            "why": (
                "Detected BAM/CRAM files. According to RAG_MCP/iobrpy_required_params.json, "
                "`hla_typing` is the batch BAM-directory workflow for this input."
            ),
            "suggested_cli": "iobrpy hla_typing -b <path_bam_dir> -r <hg19|hg38> -o <path_hla_outdir> -j <threads>",
            "suggested_harness_cli": "iobrpy-cli hla_typing -b <path_bam_dir> -r <hg19|hg38> -o <path_hla_outdir> -j <threads>",
            "assumptions": [f"Detected {summary.get('bam_count', 0)} BAM/CRAM files"],
            "missing_parameters": [
                name for name in meta.get("required_parameter_names", [])
                if name not in {"bam_dir"}
            ],
            "confirm_parameters": meta.get("confirm_parameters", []),
            "important_optional_parameters": meta.get("important_optional_parameters", []),
            "confirmation_guidance": (
                "Use only the parameters declared in RAG_MCP/iobrpy_required_params.json for hla_typing."
            ),
            "notes": [
                "If the user wants repertoire analysis instead, trust4 may be the right command.",
            ],
        }

    return {
        "recommended_command": None,
        "why": "The input could not be classified confidently.",
        "suggested_cli": "iobrpy-cli commands --json",
        "suggested_harness_cli": "iobrpy-cli commands --json",
        "assumptions": [],
        "missing_parameters": [],
        "confirm_parameters": [],
        "important_optional_parameters": [],
        "confirmation_guidance": (
            "Classify the input more precisely before deciding which parameters need confirmation."
        ),
        "notes": [
            "Inspect the path with doctor_environment, map_path, or list_native_commands.",
        ],
    }


def _console_script_names() -> List[str]:
    names = sorted({
        entry.name
        for entry in importlib_metadata.entry_points(group="console_scripts")
        if entry.name in {"iobrpy", "iobrpy-cli", "iobrpy-cli-mcp"}
    })
    return list(names)


def _command_on_path(name: str) -> Optional[str]:
    return shutil.which(name)


def _distribution_version(name: str) -> Optional[str]:
    try:
        return importlib_metadata.version(name)
    except importlib_metadata.PackageNotFoundError:
        return None


def _workflow_version_info(external: bool) -> Dict[str, Any]:
    if external:
        from iobrpy_cli.iobrpy.core import QuantificationWorkflow

        result = QuantificationWorkflow().get_version_info(check_external=True)
        return {
            "iobrpy_version": result.iobrpy_version,
            "iobrpy_installed": result.iobrpy_installed,
            "external_tools": result.external_tools or {},
            "python_version": result.python_version,
            "message": result.message,
        }

    try:
        return {
            "iobrpy_version": importlib_metadata.version("iobrpy"),
            "iobrpy_installed": True,
            "python_version": platform.python_version(),
        }
    except importlib_metadata.PackageNotFoundError:
        return {
            "iobrpy_version": None,
            "iobrpy_installed": False,
            "python_version": platform.python_version(),
        }


def _helper_next_steps() -> List[str]:
    return [
        "Present analysis commands as iobrpy <native_command>. Reserve iobrpy-cli for map, recommend, doctor, commands, agent setup and other harness helpers. Prefer suggested_cli over suggested_harness_cli in user-facing recommendations; registered MCP tools may still execute analyses directly.",
        "For a user-provided dataset path, start with map_path using its default full/deep scan behavior rather than asking the user to choose a scan mode.",
        "Do not ask quick-versus-full scan questions; map_path is optimized for complex directories by default.",
        "Do not use analyze_path_task just to render a checklist from a successful map_path response.",
        "Use analyze_path_task only after map_path when you still need richer planning beyond the scan payload.",
        "Never read client tool-result files or run parser shell commands just to extract fields from map_path or analyze_path_task JSON.",
        "Use recommend_workflow after mapping only when you still need a narrower command recommendation than analyze_path_task or map_path already provided.",
        "When a native command has resource-sensitive parameters such as threads, parallel_size, num_processes, or batch_size, inspect CPU cores, current load, and free memory on the execution host before choosing them.",
        "Before recommending, writing, or executing a native command invocation, validate the command and flags against RAG_MCP/iobrpy_required_params.json using list_native_commands or the native command help. Do not invent flags from general workflow concepts. In particular, tme_profile has no --mode; its JSON-defined parameters are --input, --output, and optional --threads.",
        "Run a native command tool only after the required parameters and user decisions are clear.",
    ]


def _decorate_helper_payload(tool_name: str, payload: Dict[str, Any]) -> Dict[str, Any]:
    out = dict(payload)
    out["tool"] = tool_name
    out["tool_type"] = "agent_helper"
    out.setdefault("entrypoint", "iobrpy-cli-mcp")
    out.setdefault("next_steps", _helper_next_steps())
    return out


def _call_list_native_commands_tool(arguments: Dict[str, Any]) -> Dict[str, Any]:
    details = bool(arguments.get("details", False))
    tool_summaries = _native_command_summary_payload()
    payload: Dict[str, Any] = {
        "success": True,
        "entrypoint": "iobrpy-cli-mcp",
        "native_invocation_pattern": "iobrpy <native_command> [native_args...]",
        "harness_invocation_pattern": "iobrpy-cli <native_command> [native_args...]",
        "path_shorthand": "iobrpy-cli <existing_path> -> map --path <existing_path>",
        "helper_tools": [
            {"name": tool["name"], "description": tool.get("description", "")}
            for tool in get_helper_tools()
        ],
        "native_command_count": len(tool_summaries),
        "commands": tool_summaries,
        "policy": {
            "excluded_native_commands": ["ai"],
            "preferred_first_step": "map_path",
            "compatibility_namespaces": ["analyze", "quantify", "workflow", "immune", "hla_tcr"],
        },
    }
    if details:
        payload["tool_schemas"] = get_native_tools()
    return _decorate_helper_payload("list_native_commands", payload)


def _call_map_path_tool(arguments: Dict[str, Any]) -> Dict[str, Any]:
    path = arguments.get("path")
    if not isinstance(path, str) or not path:
        raise ValueError("map_path requires a non-empty string path.")

    compact_for_transport = bool(arguments.get("_compact_for_transport", True))
    max_depth = int(arguments.get("max_depth", 8))
    max_entries = int(arguments.get("max_entries", 8000))
    requested_quick = bool(arguments.get("quick", False))
    quick = False
    focus = arguments.get("focus") or ()
    investigate_existing = bool(arguments.get("investigate_existing", False))
    response_detail = str(arguments.get("response_detail") or "summary").strip().lower()
    if response_detail not in {"summary", "structured"}:
        response_detail = "summary"
    language = _response_language(arguments.get("language"))

    payload = map_pipeline_path(
        Path(path),
        max_depth=max_depth,
        max_entries=max_entries,
        quick=quick,
        focus=focus,
        investigate_existing=investigate_existing,
        auto_scan_retry=True,
        auto_investigate_existing=True,
    )
    if requested_quick:
        payload["quick_request_ignored"] = True
        payload["quick_mode_deprecated"] = True
        payload["quick_mode_deprecation_note"] = (
            "map_path now uses the full/deep scan path for agent calls even when older clients pass quick=true."
        )
    payload["entrypoint"] = "iobrpy-cli-mcp"
    payload["next_steps"] = [
        "Continue from the current stage when resume_recommended is true instead of rerunning the full pipeline by default.",
        "Run recommend_workflow after map_path only when you still need a narrower command recommendation for the next biological task.",
        "Confirm environment-specific required parameters such as index and output paths with the user before execution.",
    ]
    if compact_for_transport:
        payload = _compact_map_payload_for_transport(payload, detail=response_detail, language=language)
        if requested_quick:
            payload["quick_request_ignored"] = True
            payload["quick_mode_deprecated"] = True
        payload["transport_compaction"] = {
            "applied": True,
            "response_detail": response_detail,
            "language": language,
            "removed_large_duplicate_renderings": True,
            "removed_pre_rendered_line_duplicates": True,
            "kept_structured_checklist": bool(payload.get("workflow_checklist")),
            "single_language_checklist_in_summary": response_detail == "summary",
            "prevents_tool_result_file_roundtrip": response_detail == "summary",
        }
    return _decorate_helper_payload("map_path", payload)


def _call_recommend_workflow_tool(arguments: Dict[str, Any]) -> Dict[str, Any]:
    path = arguments.get("path")
    task = str(arguments.get("task") or "")
    if not path and not task:
        raise ValueError("recommend_workflow requires at least one of path or task.")
    if path is not None and not isinstance(path, str):
        raise ValueError("recommend_workflow path must be a string when provided.")

    detected_override = arguments.get("_detected_input")
    pipeline_map_override = arguments.get("_pipeline_map_payload")
    include_pipeline_map = bool(arguments.get("_include_pipeline_map", False))
    compact_for_transport = bool(arguments.get("_compact_for_transport", True))

    detected = (
        detected_override
        if isinstance(detected_override, dict)
        else (_detect_input_summary(Path(path)) if path else {"kind": "unspecified", "path": None})
    )
    pipeline_map = pipeline_map_override if isinstance(pipeline_map_override, dict) else None
    recommendation = _recommend_for_summary(detected, task)
    payload = {
        "success": True,
        "entrypoint": "iobrpy-cli-mcp",
        "task": task,
        "detected_input": detected,
        "path_state": _summarize_map_payload_for_recommendation(pipeline_map),
        "recommendation": recommendation,
        "next_steps": [
            "Use map_path first when you need to decide between continuing an existing analysis and rerunning it.",
            "Use list_native_commands to inspect the available native commands.",
            "Review recommendation.confirm_parameters before execution so high-impact settings are not guessed.",
            "Prefer the top-level native command tools rather than legacy wrapper namespaces.",
        ],
    }
    if include_pipeline_map and isinstance(pipeline_map, dict):
        payload["pipeline_map"] = (
            _compact_map_payload_for_transport(pipeline_map) if compact_for_transport else pipeline_map
        )
    return _decorate_helper_payload("recommend_workflow", payload)


def _call_doctor_environment_tool(arguments: Dict[str, Any]) -> Dict[str, Any]:
    path = arguments.get("path")
    task = str(arguments.get("task") or "")
    external = bool(arguments.get("external", False))
    if path is not None and not isinstance(path, str):
        raise ValueError("doctor_environment path must be a string when provided.")

    detected_override = arguments.get("_detected_input")
    pipeline_map_override = arguments.get("_pipeline_map_payload")
    include_pipeline_map = bool(arguments.get("_include_pipeline_map", False))
    compact_for_transport = bool(arguments.get("_compact_for_transport", True))
    version_info = _workflow_version_info(external)
    detected = detected_override if isinstance(detected_override, dict) else (_detect_input_summary(Path(path)) if path else None)
    pipeline_map = pipeline_map_override if isinstance(pipeline_map_override, dict) else None
    recommendation = _recommend_for_summary(detected, task) if detected else None
    payload = {
        "success": True,
        "entrypoint": "iobrpy-cli-mcp",
        "python_executable": sys.executable,
        "platform": platform.platform(),
        "cwd": str(Path.cwd()),
        "console_scripts": _console_script_names(),
        "commands_on_path": {
            name: _command_on_path(name)
            for name in ("iobrpy", "iobrpy-cli", "iobrpy-cli-mcp")
        },
        "installed_distributions": {
            "iobrpy": _distribution_version("iobrpy"),
            "iobrpy-cli": _distribution_version("iobrpy-cli"),
        },
        "package_conflicts": (
            [
                "A standalone iobrpy-cli distribution is also installed. If its code is stale, it can shadow the harness bundled with iobrpy."
            ]
            if _distribution_version("iobrpy-cli")
            else []
        ),
        "version_info": version_info,
        "detected_input": detected,
        "path_state": _summarize_map_payload_for_recommendation(pipeline_map),
        "recommendation": recommendation,
        "guidance": [
            "Prefer native iobrpy tools or agent helper tools before scanning source files.",
            "Do not substitute the R IOBR package when Python iobrpy is available.",
            "For path-driven requests, run map_path with its default full/deep scan behavior before analyze_path_task; do not ask a quick-versus-deep scan-mode question.",
            "When recommend_workflow returns confirm_parameters, confirm those before execution.",
        ],
    }
    if include_pipeline_map and isinstance(pipeline_map, dict):
        payload["pipeline_map"] = (
            _compact_map_payload_for_transport(pipeline_map) if compact_for_transport else pipeline_map
        )
    return _decorate_helper_payload("doctor_environment", payload)


def _call_analyze_path_task_tool(arguments: Dict[str, Any]) -> Dict[str, Any]:
    path = arguments.get("path")
    if not isinstance(path, str) or not path:
        raise ValueError("analyze_path_task requires a non-empty string path.")
    task_text = str(arguments.get("task") or "")
    compact_for_transport = bool(arguments.get("_compact_for_transport", True))
    include_rich_guidance = bool(arguments.get("_include_rich_guidance", False))
    language = _response_language(arguments.get("language", "auto"), context=task_text)

    map_payload = _call_map_path_tool(
        {
            **arguments,
            "_compact_for_transport": False,
        }
    )
    detected_input = _detect_input_summary(Path(path))
    recommendation_payload = _call_recommend_workflow_tool(
        {
            "path": path,
            "task": task_text,
            "_detected_input": detected_input,
            "_pipeline_map_payload": map_payload,
            "_include_pipeline_map": False,
            "_compact_for_transport": False,
        }
    )

    scenario = map_payload.get("scenario", {}) if isinstance(map_payload.get("scenario", {}), dict) else {}
    recommendation = (
        recommendation_payload.get("recommendation", {})
        if isinstance(recommendation_payload.get("recommendation", {}), dict)
        else {}
    )
    decision_paths = _decision_paths_from_map_payload(map_payload)
    command_guidance = _recommended_and_alternative_commands(
        map_payload,
        recommendation,
        task_text,
    )
    directory_recognition = _directory_recognition_payload(
        map_payload,
        recommendation,
        task_text,
    )
    current_state_assessment = _current_state_assessment(
        map_payload,
        recommendation,
        command_guidance,
    )
    next_step_cards = _user_facing_next_step_cards(
        map_payload,
        recommendation,
        command_guidance,
    )
    concise_confirmation_plan = _concise_confirmation_plan(next_step_cards)
    next_step_reasoning_surface = _next_step_reasoning_surface(
        map_payload,
        current_state_assessment,
        next_step_cards,
    )
    compact_map_detail = "structured" if include_rich_guidance else "summary"
    compact_map_payload = _compact_map_payload_for_transport(
        map_payload,
        detail=compact_map_detail,
        language=language,
    )
    compact_recommendation = _compact_recommendation_for_transport(recommendation_payload)
    compact_decision_paths = _compact_decision_paths_for_transport(decision_paths)
    compact_command_guidance = {
        "recommended": _compact_command_guidance_bucket_for_transport(command_guidance["recommended"], limit=4),
        "alternatives": _compact_command_guidance_bucket_for_transport(command_guidance["alternatives"], limit=6),
        "latent": _compact_command_guidance_bucket_for_transport(command_guidance["latent"], limit=4),
    }
    compact_directory_recognition = _compact_directory_recognition_payload_for_transport(directory_recognition)
    compact_current_state_assessment = _compact_current_state_assessment_for_transport(current_state_assessment)
    compact_next_step_cards = _compact_next_step_cards_for_transport(next_step_cards, limit=6)
    compact_concise_confirmation_plan = _compact_concise_confirmation_plan_for_transport(concise_confirmation_plan)
    compact_next_step_reasoning_surface = _compact_next_step_reasoning_surface_for_transport(next_step_reasoning_surface)
    payload = {
        "success": bool(map_payload.get("success")) and bool(recommendation_payload.get("success")),
        "entrypoint": "iobrpy-cli-mcp",
        "path": path,
        "task": task_text,
        "pipeline_map": compact_map_payload,
        "recommendation": compact_recommendation if compact_for_transport else {
            "success": recommendation_payload.get("success"),
            "task": recommendation_payload.get("task"),
            "detected_input": recommendation_payload.get("detected_input"),
            "path_state": recommendation_payload.get("path_state"),
            "recommendation": recommendation_payload.get("recommendation"),
        },
        "agent_guidance": {
            "current_stage": map_payload.get("current_stage"),
            "current_label": map_payload.get("current_label"),
            "current_stage_confidence": map_payload.get("current_stage_confidence"),
            "recommended_action": map_payload.get("recommended_action"),
            "resume_recommended": map_payload.get("resume_recommended"),
            "rerun_recommended": map_payload.get("rerun_recommended"),
            "scenario_summary": scenario.get("summary", ""),
            "communication_goals": scenario.get("communication_goals", []),
            "required_user_decisions": scenario.get("required_user_decisions", []),
            "recommended_command": recommendation.get("recommended_command"),
            "missing_parameters": recommendation.get("missing_parameters", []),
            "confirm_parameters": recommendation.get("confirm_parameters", []),
            "important_optional_parameters": recommendation.get("important_optional_parameters", []),
            "decision_paths": compact_decision_paths if compact_for_transport else decision_paths,
            "recommended_commands": compact_command_guidance["recommended"] if compact_for_transport else command_guidance["recommended"],
            "alternative_commands": compact_command_guidance["alternatives"] if compact_for_transport else command_guidance["alternatives"],
            "latent_specialized_commands": compact_command_guidance["latent"] if compact_for_transport else command_guidance["latent"],
            "current_state_reasoning_surface": compact_current_state_assessment if compact_for_transport else current_state_assessment,
            "current_state_assessment": compact_current_state_assessment if compact_for_transport else current_state_assessment,
            "ranked_next_step_options": compact_next_step_cards if compact_for_transport else next_step_cards,
            "next_step_reasoning_surface": compact_next_step_reasoning_surface if compact_for_transport else next_step_reasoning_surface,
            "user_facing_next_step_cards": compact_next_step_cards if compact_for_transport else next_step_cards,
            "concise_confirmation_plan": compact_concise_confirmation_plan if compact_for_transport else concise_confirmation_plan,
            "directory_recognition": compact_directory_recognition if compact_for_transport else directory_recognition,
            "response_guidance": {
                "assume_beginner_friendly_explanation": True,
                "do_not_limit_recommendations_to_three": True,
                "for_each_presented_recommendation_explain": [
                    "why_it_matches_the_current_state",
                    "what_input_data_is_needed",
                    "what_result_it_will_produce",
                    "which_detected_files_or_directories_are_the_best_current_inputs",
                ],
                "mention_latent_specialized_commands_only_when_relevant": True,
                "prefer_current_state_assessment_over_bare_stage_label": True,
                "prefer_user_facing_next_step_cards_over_a_single_generic_next_step": True,
                "prefer_current_state_reasoning_surface_over_prewritten_assessment": True,
                "compose_current_state_summary_in_your_own_words": True,
                "prefer_ranked_next_step_options_and_next_step_reasoning_surface_over_flat_commands": True,
                "compose_next_step_explanations_in_your_own_words": True,
                "prefer_detected_input_candidates_over_generic_input_phrasing": True,
                "use_agent_reasoning_rules_to_avoid_command_misfires": True,
                "use_upstream_recovery_paths_when_a_downstream_matrix_input_fails": True,
                "use_project_context_notes_to_explain_builtin_defaults_and_iobrpy_specific_behavior": True,
                "use_execution_guardrails_before_constructing_clustering_commands": True,
                "ask_pre_execution_questions_when_a_card_requires_user_choice": True,
                "prefer_concise_confirmation_plan_over_raw_confirm_parameters": True,
                "prefer_concise_natural_language_confirmation_questions": True,
                "render_confirmation_choices_as_numbered_list_when_possible": True,
                "ask_only_the_highest_impact_one_or_two_confirmation_items_first": True,
                "avoid_dumping_raw_flag_names_before_execution_when_plain_language_will_do": True,
                "resource_sensitive_parameters_require_execution_host_probe": True,
                "do_not_blindly_use_thread_defaults_or_hardcode_8": True,
            },
        },
        "next_steps": [
            "Use pipeline_map.workflow_checklist as the source of truth for what is already complete.",
            "Use agent_guidance.current_state_reasoning_surface to compose the current-state summary in your own words instead of parroting a canned assessment.",
            "Use agent_guidance.ranked_next_step_options plus next_step_reasoning_surface to explain recommendation order in your own words instead of collapsing everything into one generic next step.",
            "Use agent_guidance.decision_paths plus recommended_commands and alternative_commands when explaining next options to the user.",
            "Explain why each presented recommendation matches the current state, what input data it needs, which detected files or directories are the best current inputs, and what result it will produce.",
            "When a next-step card includes existing_input_candidates or detected_input_story, use those concrete paths and explanations instead of vague phrases such as 'existing TME feature files'.",
            "When a card includes agent_reasoning_rules, use them to explain why that command fits or does not fit the current request before execution.",
            "When a downstream matrix command card includes upstream_recovery_paths, use them if the current TPM-like matrix is unusable or the command fails. Regenerated TPM should be standardized with log2_eset before retrying downstream functions.",
            "When a clustering card includes execution_guardrails, follow them before choosing the input matrix or constructing `--features` ranges.",
            "When a card includes pre_execution_questions, ask or answer those matrix-choice questions before executing the native clustering command.",
            "When concise_confirmation_plan or concise_confirmation_prompts are present, prefer them over raw confirm_parameters. Ask only the one or two highest-impact questions first, and phrase them as short natural-language numbered options when possible.",
            "When a command has resource-sensitive parameters such as threads, num_threads, parallel_size, num_processes, or batch_size, probe CPU cores, load, and free memory on the same execution host before choosing a value; do not blindly keep the native default or hard-code 8.",
            "Before recommending, writing, or executing a native command invocation, validate the command and flags against RAG_MCP/iobrpy_required_params.json using list_native_commands or the native command help. Do not invent flags from general workflow concepts. In particular, tme_profile has no --mode; its JSON-defined parameters are --input, --output, and optional --threads.",
            "When a card includes project_context_notes, use them to explain iobrpy-specific defaults such as BayesPrism's bundled reference behavior.",
            "When directory_recognition.layer_2_llm_reasoning_surface.should_expand_reasoning is true, use its reason_details, evidence_samples, candidate_function_hypotheses, external_result_interpretation_hints, and suggested_user_questions to explain ambiguity or specialized-function possibilities.",
            "Only mention latent_specialized_commands such as anno_eset, mouse2human_eset, or log2_eset when the user task actually needs those matrix-preparation steps.",
            "Once the path state and parameters are clear, call the chosen native command tool.",
        ],
        "transport_compaction": {
            "applied": compact_for_transport,
            "pipeline_map_compacted": True,
            "recommendation_compacted": compact_for_transport,
            "agent_guidance_compacted": compact_for_transport,
            "duplicate_map_scan_avoided": True,
            "language": language,
        },
    }
    if compact_for_transport and not include_rich_guidance:
        payload = _compact_analyze_path_task_payload_for_default_transport(payload)
    return _decorate_helper_payload("analyze_path_task", payload)


def _call_helper_tool(command_name: str, arguments: Dict[str, Any]) -> Dict[str, Any]:
    helper_handlers = {
        "list_native_commands": _call_list_native_commands_tool,
        "map_path": _call_map_path_tool,
        "recommend_workflow": _call_recommend_workflow_tool,
        "doctor_environment": _call_doctor_environment_tool,
        "analyze_path_task": _call_analyze_path_task_tool,
    }
    handler = helper_handlers.get(command_name)
    if handler is None:
        raise ValueError(f"Unknown helper tool: {command_name}")
    return handler(arguments)


def _handle_initialize(_id: Any, params: Optional[Dict[str, Any]]) -> None:
    requested = (params or {}).get("protocolVersion")
    chosen = requested if requested in SUPPORTED_PROTOCOLS else SUPPORTED_PROTOCOLS[-1]
    _send(
        {
            "jsonrpc": "2.0",
            "id": _id,
            "result": {
                "protocolVersion": chosen,
                "capabilities": CAPABILITIES,
                "serverInfo": SERVER_INFO,
            },
        }
    )


def _handle_tools_list(_id: Any) -> None:
    _send({"jsonrpc": "2.0", "id": _id, "result": {"tools": get_tools()}})


def _handle_tools_call(_id: Any, params: Optional[Dict[str, Any]]) -> None:
    params = params or {}
    name = params.get("name")
    arguments = params.get("arguments") or {}

    if not isinstance(name, str) or not name:
        raise ValueError("Tool name is required.")
    if not isinstance(arguments, dict):
        raise ValueError("Tool arguments must be an object.")

    result = call_tool(name, arguments)
    _send(
        {
            "jsonrpc": "2.0",
            "id": _id,
            "result": {
                "content": [{"type": "text", "text": json.dumps(result, ensure_ascii=False, separators=(",", ":"))}],
                "isError": not result["success"],
            },
        }
    )


def main() -> None:
    for raw_line in sys.stdin:
        line = raw_line.strip()
        if not line:
            continue

        try:
            message = json.loads(line)
            method = message.get("method")
            _id = message.get("id")
            params = message.get("params")

            if method == "initialize":
                _handle_initialize(_id, params)
            elif method == "notifications/initialized":
                continue
            elif method == "tools/list":
                _handle_tools_list(_id)
            elif method == "tools/call":
                _handle_tools_call(_id, params)
            else:
                _jsonrpc_error(_id, -32601, f"Unknown method: {method}")
        except Exception as exc:
            _jsonrpc_error(
                message.get("id") if "message" in locals() else None,
                -32603,
                "Internal error",
                data={"exception": repr(exc), "traceback": traceback.format_exc()},
            )


# Load extracted helpers after the runtime hooks used by integrations.
if __name__ == "__main__":
    sys.modules.setdefault("iobrpy_cli.iobrpy.mcp_server", sys.modules[__name__])

from .mcp_definitions import (
    SERVER_INFO,
    CAPABILITIES,
    EXCLUDED_COMMANDS,
    FORWARDED_PARSER_RELATIVE_PATHS,
    COMMAND_SEMANTIC_NOTES,
    SECOND_STAGE_REASON_SUMMARIES,
    EXTERNAL_HINT_COMMAND_MAP,
    CLUSTER_DECONVOLUTION_INPUT_PREFERENCES,
    RESOURCE_SENSITIVE_PARAMETER_NAMES,
    RESOURCE_PROBE_COMMANDS,
    RESOURCE_SENSITIVE_DESCRIPTION,
    TASK_COMMAND_SIGNAL_SPECS,
    FULL_PIPELINE_COMMANDS,
    RAW_FASTQ_STAGE_COMMANDS,
    SALMON_STAGE_COMMANDS,
    STAR_STAGE_COMMANDS,
    MATRIX_PREPARATION_COMMANDS,
    DOWNSTREAM_BUNDLE_COMMANDS,
    DOWNSTREAM_SINGLE_METHOD_COMMANDS,
    CLUSTERING_COMMANDS,
    HLA_COMMANDS,
    REPERTOIRE_COMMANDS,
    DECONVOLUTION_METHOD_COMMANDS,
    DOWNSTREAM_MATRIX_COMMANDS,
    DECONVOLUTION_METHOD_EVIDENCE_IDS,
    SALMON_STAGE_DIR_NAMES,
    STAR_STAGE_DIR_NAMES,
    PIPELINE_ROOT_MARKERS,
)

from .mcp_tool_specs import (
    _build_helper_tools,
)

from .mcp_transport import (
    _limited_sequence,
    _trim_text,
    _contains_cjk_text,
    _response_language,
    _compact_parameter_cards_for_transport,
    _compact_numbered_options_for_transport,
    _compact_concise_confirmation_prompts_for_transport,
    _compact_existing_input_candidates_for_transport,
    _compact_recovery_paths_for_transport,
    _compact_pre_execution_questions_for_transport,
    _compact_command_card_for_transport,
    _compact_command_guidance_bucket_for_transport,
    _compact_reason_cards_for_transport,
    _compact_next_step_card_for_transport,
    _compact_next_step_cards_for_transport,
    _compact_decision_paths_for_transport,
    _compact_directory_recognition_payload_for_transport,
    _compact_current_state_assessment_for_transport,
    _compact_next_step_reasoning_surface_for_transport,
    _compact_concise_confirmation_plan_for_transport,
    _compact_recommendation_for_transport,
    _compact_scan_payload,
    _compact_external_analysis_hints,
    _compact_function_detections,
    _compact_existing_result_investigation,
    _compact_agent_fallback,
    _compact_workflow_checklist,
    _summary_workflow_checklist,
    _compact_roadmap_payload,
    _compact_agent_rendering_hints,
    _compact_recommended_action,
    _summary_recommended_action,
    _compact_deconvolution_methods,
    _compact_agent_parameter_hints,
    _compact_suggested_command_details,
    _compact_missing_downstream_suggestions,
    _compact_scenario_payload,
    _summary_scenario_payload,
    _default_user_facing_checklist,
    _summary_map_payload_for_transport,
    _compact_map_payload_for_transport,
    _structured_map_payload_for_transport,
    _compact_map_payload_for_analyze_summary,
    _slim_next_step_card_for_transport,
    _compact_analyze_guidance_for_default_transport,
    _compact_analyze_path_task_payload_for_default_transport,
    _summarize_map_payload_for_recommendation,
)

from .mcp_input_guidance import (
    _extract_command_name_from_invocation,
    _required_parameter_cards,
    _dedupe_text_values,
    _guidance_checklist_index,
    _checklist_item_paths_for_guidance,
    _candidate_from_checklist_item,
    _cluster_features_indexing_note,
    _candidate_from_paths,
    _cluster_deconvolution_input_candidates,
    _cluster_signature_input_candidate,
    _command_existing_input_candidates,
    _first_existing_path,
    _find_stage_dir,
    _find_first_matching_file,
    _guess_project_name_from_path,
    _standardized_tpm_paths,
    _build_target_retry_arguments,
    _downstream_recovery_paths_from_project_root,
    _project_root_from_map_payload,
    _pathlike_argument_paths,
    _score_pipeline_root_candidate,
    _guess_project_root_from_arguments,
    _native_failure_classification,
    _native_failure_guidance,
)

from .mcp_confirmation import (
    _command_agent_reasoning_rules,
    _command_detected_input_story,
    _command_execution_guardrails,
    _command_pre_execution_questions,
    _candidate_choice_label,
    _numbered_confirmation_option,
    _matrix_choice_options,
    _brief_confirmation_prompt,
    _parameter_confirmation_prompt,
    _resource_confirmation_prompt,
    _command_concise_confirmation_prompts,
    _command_guidance_card,
)

from .mcp_recommendation import (
    _append_command_guidance,
    _append_enriched_command_guidance,
    _sorted_guidance_cards,
    _task_text_tokens,
    _task_mentions_any,
    _has_matrix_context,
    _task_signal_matches,
    _second_stage_reason_details,
    _directory_evidence_samples,
    _external_result_interpretation_hints,
    _candidate_function_hypotheses,
    _suggested_user_questions,
    _directory_recognition_payload,
    _decision_paths_from_map_payload,
    _recommended_and_alternative_commands,
)

from .mcp_next_steps import (
    _workflow_checklist_index,
    _user_visible_checklist_labels,
    _checklist_path_examples,
    _STAGE_LABEL_OVERRIDES,
    _user_visible_value_labels,
    _reason_card,
    _current_state_assessment,
    _non_command_next_step_card,
    _command_next_step_card,
    _concise_confirmation_plan,
    _user_facing_next_step_cards,
    _next_step_reasoning_surface,
)

from .mcp_execution import (
    _split_internal_native_arguments,
    _coerce_internal_bool,
    _run_native_process,
    _native_process_result,
    _output_path_looks_like_file,
    _directory_target_for_output_path,
    _materialize_directory_targets,
    _materialize_output_targets_from_arguments,
    _materialize_output_targets_for_step,
    _trim_output_excerpt,
    _summarize_failure_for_transport,
    _auto_recovery_step_output_paths,
    _generated_output_paths_from_step_records,
    _auto_recovery_step_record,
    _attempt_retry_after_preparing_output_targets,
    _attempt_preferred_upstream_recovery_path,
    _maybe_auto_recover_native_failure,
    _execute_native_command,
    call_tool,
)


if __name__ == "__main__":
    main()
    def _schema_choices(spec: ArgumentSpec) -> List[str]:
        if "enum" in spec.schema and isinstance(spec.schema["enum"], list):
            return [str(item) for item in spec.schema["enum"]]
        items = spec.schema.get("items", {})
        if isinstance(items, dict) and isinstance(items.get("enum"), list):
            return [str(item) for item in items["enum"]]
        return []

