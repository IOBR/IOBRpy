#!/usr/bin/env python3
"""
iobrpy_cli.py - Main CLI for IOBRpy CLI harness.

This module provides a Click-based command-line interface with REPL support
and JSON output mode for agent consumption.
"""

import json
import io
import os
import platform
import shutil
import subprocess
import sys
import textwrap
from contextlib import redirect_stdout
from importlib import metadata as importlib_metadata
from pathlib import Path
from typing import Optional, List, Dict, Any, Sequence, Tuple

import click

from iobrpy_cli.iobrpy.core import (
    Project,
    ProjectManager,
    SessionManager,
    Exporter,
    TMEAnalyzer,
    DeconvolutionMethod,
    ScoringMethod,
    QuantificationWorkflow,
    QuantificationMode,
    WorkflowExecutor,
    WorkflowResult,
)

from iobrpy_cli.iobrpy.utils import (
    to_json,
    success_response,
    error_response,
    format_table,
    format_file_info,
    format_directory_info,
)
from iobrpy_cli.iobrpy.mcp_server import (
    get_native_tools,
    get_command_metadata,
    render_command_help,
    validate_native_cli_argv,
)
from iobrpy_cli.iobrpy.agent_install import (
    SUPPORTED_AGENT_CLIENTS,
    agent_status_bundle,
    install_agent_bundle,
)
from iobrpy_cli.iobrpy import __version__
from iobrpy_cli.iobrpy.pipeline_map import (
    analyze_pipeline_path,
    format_pipeline_map_report,
    map_pipeline_path,
)


# Global JSON output mode flag
_json_output = False
_ORIGINAL_CLICK_ECHO = click.echo


def _routed_click_echo(message=None, file=None, nl=True, err=False, color=None):
    """Send non-JSON progress output to stderr when JSON mode is enabled."""
    if _json_output and file is None and not err:
        err = True
    return _ORIGINAL_CLICK_ECHO(message, file=file, nl=nl, err=err, color=color)


click.echo = _routed_click_echo


def _run_with_stdout_routed(func, *args, **kwargs):
    """Route plain stdout from native helpers to stderr when JSON mode is enabled."""
    if not _json_output:
        return func(*args, **kwargs)

    stdout_buffer = io.StringIO()
    with redirect_stdout(stdout_buffer):
        result = func(*args, **kwargs)

    buffered_output = stdout_buffer.getvalue()
    if buffered_output:
        print(buffered_output, file=sys.stderr, end="")

    return result


def print_json(data: dict) -> None:
    """Print data as JSON."""
    print(to_json(data, pretty=_json_output))


def print_result(data: dict, message: str = "") -> None:
    """Print result in appropriate format."""
    success = data.get('success') if isinstance(data, dict) else None

    if _json_output:
        if isinstance(data, dict) and 'success' in data:
            output = dict(data)
            if message and not (success is False and message == "Failed" and output.get('message')):
                output['message'] = message
        else:
            output = success_response(data, message=message) if message else {'success': True, 'data': data}
        print_json(output)
    else:
        if message:
            click.echo(click.style(message, fg='green'))
        if isinstance(data, dict) and 'data' in data:
            data = data['data']
        if data:
            print(json.dumps(data, indent=2, default=str))

    if success is False:
        raise click.exceptions.Exit(1)


def _print_structured(data: Dict[str, Any]) -> None:
    """Always print machine-readable JSON for agent-facing helper commands."""
    print_json(data)


def _format_agent_record_line(record: Dict[str, Any]) -> str:
    client = record.get("client", "unknown")
    component = record.get("component", "component")
    status = str(record.get("status", "unknown")).replace("_", " ")
    message = record.get("message", "")
    line = f"- {client} {component}: {status}"
    if message:
        line += f" - {message}"
    return line


def _print_agent_install_result(payload: Dict[str, Any]) -> None:
    if _json_output:
        _print_structured(payload)
        return

    results = payload.get("results", [])
    if results and all(record.get("status") == "dry_run" for record in results):
        click.echo("Agent setup preview")
    else:
        click.echo("Agent setup: success" if payload.get("success") else "Agent setup: failed")

    for record in results:
        click.echo(_format_agent_record_line(record))

    next_steps = payload.get("next_steps", [])
    if next_steps:
        click.echo("Next steps:")
        for step in next_steps:
            click.echo(f"- {step}")


def _print_agent_status_result(payload: Dict[str, Any]) -> None:
    if _json_output:
        _print_structured(payload)
        return

    click.echo("Agent status: healthy" if payload.get("healthy") else "Agent status: needs attention")
    for record in payload.get("results", []):
        click.echo(_format_agent_record_line(record))

    next_steps = payload.get("next_steps", [])
    if next_steps:
        click.echo("Suggested fixes:")
        for step in next_steps:
            click.echo(f"- {step}")


def _print_pipeline_map_result(payload: Dict[str, Any]) -> None:
    if _json_output:
        _print_structured(payload)
        return

    click.echo(format_pipeline_map_report(payload))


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


def _native_command_summary() -> List[Dict[str, Any]]:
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


def _safe_command_metadata(command_name: str) -> Dict[str, Any]:
    try:
        return get_command_metadata(command_name)
    except Exception:
        return {"important_optional_parameters": [], "confirm_parameters": [], "required_parameter_names": []}


def _recommend_for_summary(summary: Dict[str, Any], task: str) -> Dict[str, Any]:
    task_text = (task or "").lower()
    kind = summary.get("kind")

    if kind == "fastq_directory":
        meta = _safe_command_metadata("runall")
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
            "suggested_cli": "iobrpy runall --fastq <path> --outdir <outdir> --mode <salmon|star> --index <index> --threads <int> --batch_size <int> --project <name>",
            "suggested_harness_cli": "iobrpy-cli runall --fastq <path> --outdir <outdir> --mode <salmon|star> --index <index> --threads <int> --batch_size <int> --project <name>",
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
        meta = _safe_command_metadata("tme_profile")
        return {
            "recommended_command": "tme_profile",
            "why": (
                "Detected an expression matrix file. According to RAG_MCP/iobrpy_required_params.json, "
                "`tme_profile` is the matching workflow for an existing expression matrix."
            ),
            "suggested_cli": "iobrpy tme_profile --input <matrix> --output <outdir> --threads <int>",
            "suggested_harness_cli": "iobrpy-cli tme_profile --input <matrix> --output <outdir> --threads <int>",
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
        meta = _safe_command_metadata("hla_typing")
        return {
            "recommended_command": "hla_typing",
            "why": (
                "Detected BAM/CRAM files. According to RAG_MCP/iobrpy_required_params.json, "
                "`hla_typing` is the batch BAM-directory workflow for this input."
            ),
            "suggested_cli": "iobrpy hla_typing -b <path> -r <reference> -o <outdir>",
            "suggested_harness_cli": "iobrpy-cli hla_typing -b <path> -r <reference> -o <outdir>",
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
            "Inspect the path with iobrpy-cli info/ls or provide a task description.",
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


_LEGACY_NAMESPACE_ALIASES: Dict[str, Dict[str, str]] = {
    "analyze": {
        "tme-profile": "tme_profile",
        "signature-score": "calculate_sig_score",
        "estimate": "estimate",
        "ips": "IPS",
        "mcpcounter": "mcpcounter",
        "cibersort": "cibersort",
        "quantiseq": "quantiseq",
        "epic": "epic",
        "bayesprism": "bayesprism",
        "lr-analysis": "LR_cal",
    },
    "quantify": {
        "qc": "fastq_qc",
        "runall": "runall",
        "prepare-salmon": "prepare_salmon",
        "count2tpm": "count2tpm",
        "batch-salmon": "batch_salmon",
        "merge-salmon": "merge_salmon",
        "batch-star-count": "batch_star_count",
        "merge-star-count": "merge_star_count",
    },
    "workflow": {
        "prepare-salmon": "prepare_salmon",
        "count2tpm": "count2tpm",
        "anno-eset": "anno_eset",
        "calculate-sig-score": "calculate_sig_score",
        "batch-salmon": "batch_salmon",
        "merge-salmon": "merge_salmon",
        "batch-star-count": "batch_star_count",
        "merge-star-count": "merge_star_count",
        "fastq-qc": "fastq_qc",
        "log2-eset": "log2_eset",
        "tme-cluster": "tme_cluster",
        "nmf": "nmf",
        "mouse2human-eset": "mouse2human_eset",
        "lr-cal": "LR_cal",
    },
    "immune": {
        "trust4": "trust4",
        "spechla": "spechla",
        "extract-hla-read": "extract_hla_read",
        "hla": "hla_typing",
        "hla-typing": "hla_typing",
    },
    "hla-tcr": {
        "trust4": "trust4",
        "spechla": "spechla",
        "extract-hla-read": "extract_hla_read",
        "hla": "hla_typing",
        "hla-typing": "hla_typing",
    },
}
_LEGACY_NAMESPACE_HELPERS: Dict[str, List[str]] = {
    "analyze": ["combine", "deconvolute"],
    "quantify": ["scan-fastq", "clean", "validate"],
}
_ROOT_HELPERS = {
    "agent",
    "commands",
    "doctor",
    "map",
    "recommend",
    "repl",
    "info",
    "ls",
    "project",
    "export",
    "version",
}
_NATIVE_COMMAND_ALIAS_CACHE: Optional[Dict[str, str]] = None
_HELPER_DESCRIPTIONS: Dict[str, str] = {
    "agent": "Install persistent Codex and Claude Code iobrpy entrypoints, plugin assets, and MCP integrations.",
    "commands": "List native iobrpy commands with semantic summaries.",
    "doctor": "Show environment diagnostics and preferred entrypoints.",
    "map": "Detect the current IOBRpy pipeline stage for a path and suggest whether to continue or rerun.",
    "recommend": "Classify an input path, suggest the right workflow, and surface confirm_parameters from the required-params JSON.",
    "project": "Manage harness-local project metadata only; not a biological analysis command.",
    "info": "Show file or directory information.",
    "ls": "List directory contents in structured form.",
    "export": "Export or summarize existing result files.",
    "version": "Show installed iobrpy and external tool versions.",
    "repl": "Start the harness REPL.",
}


def _normalize_cli_token(token: str) -> str:
    return token.strip().lower().replace("_", "-")


def _native_command_aliases() -> Dict[str, str]:
    global _NATIVE_COMMAND_ALIAS_CACHE
    if _NATIVE_COMMAND_ALIAS_CACHE is not None:
        return _NATIVE_COMMAND_ALIAS_CACHE

    aliases: Dict[str, str] = {}
    for tool in get_native_tools():
        name = tool["name"]
        for alias in {
            name,
            name.lower(),
            name.replace("_", "-"),
            name.lower().replace("_", "-"),
            _normalize_cli_token(name),
        }:
            aliases[alias] = name

    aliases["ips"] = "IPS"
    aliases["lr-cal"] = "LR_cal"
    aliases["extract-hla-read"] = "extract_hla_read"
    aliases["tme-profile"] = "tme_profile"
    _NATIVE_COMMAND_ALIAS_CACHE = aliases
    return aliases


def _resolve_native_passthrough(args: Sequence[str]) -> Optional[List[str]]:
    if not args:
        return None

    native_aliases = _native_command_aliases()
    head = args[0]
    direct = native_aliases.get(head) or native_aliases.get(_normalize_cli_token(head))
    if direct:
        return [direct, *args[1:]]

    namespace = _normalize_cli_token(head)
    namespace_aliases = _LEGACY_NAMESPACE_ALIASES.get(namespace)
    if namespace_aliases and len(args) >= 2:
        subcommand = _normalize_cli_token(args[1])
        mapped = namespace_aliases.get(subcommand)
        if mapped:
            return [mapped, *args[2:]]

    return None


_LEGACY_CLICK_SUBCOMMAND_ALIASES: Dict[Tuple[str, str], str] = {
    ("workflow", "nmf"): "nmf-cluster",
    ("immune", "hla"): "hla-typing",
    ("hla-tcr", "hla-typing"): "hla",
}
_LEGACY_NATIVE_STYLE_OPTIONS: Dict[Tuple[str, str], set[str]] = {
    ("analyze", "tme-profile"): {"--input"},
    ("analyze", "signature-score"): {"--input"},
    ("analyze", "lr-analysis"): {"--input"},
    ("quantify", "runall"): {"--fastq", "--outdir", "--batch_size", "--project"},
}


def _looks_like_native_style_legacy_invocation(namespace: str, subcommand: str, args: Sequence[str]) -> bool:
    native_style_options = _LEGACY_NATIVE_STYLE_OPTIONS.get((namespace, subcommand), set())
    if any(token in native_style_options for token in args):
        return True
    return any(token.startswith("--") and "_" in token for token in args)


def _resolve_legacy_click_passthrough(args: Sequence[str]) -> Optional[List[str]]:
    """Route compatibility namespaces through the legacy Click wrappers.

    The preferred modern path is still the top-level native command
    (`iobrpy runall ...`, `iobrpy tme_profile ...`).  This helper only
    preserves the older namespace surface (`workflow`, `analyze`, etc.) where
    users and tests still expect hyphenated options and JSON wrapping.
    """
    if not args:
        return None

    output_args = list(args)
    json_prefix: List[str] = []
    namespace_index = 0
    if output_args[0] == "--json":
        if len(output_args) == 1:
            return None
        json_prefix = ["--json"]
        namespace_index = 1

    namespace = _normalize_cli_token(output_args[namespace_index])
    if namespace not in _LEGACY_NAMESPACE_ALIASES:
        return None

    output_args[namespace_index] = namespace
    group = cli.commands.get(namespace) if "cli" in globals() else None
    if not isinstance(group, click.Group):
        return None

    command_names = set(group.commands)
    subcommand_index = namespace_index + 1
    if len(output_args) <= subcommand_index or output_args[subcommand_index] in {"-h", "--help"}:
        return [*json_prefix, *output_args[namespace_index:]]

    subcommand = _normalize_cli_token(output_args[subcommand_index])
    subcommand = _LEGACY_CLICK_SUBCOMMAND_ALIASES.get((namespace, subcommand), subcommand)
    if subcommand not in command_names:
        return None
    if _looks_like_native_style_legacy_invocation(namespace, subcommand, output_args[subcommand_index + 1:]):
        return None

    output_args[subcommand_index] = subcommand
    return [*json_prefix, *output_args[namespace_index:]]


def _helper_command_names() -> List[str]:
    return sorted(_ROOT_HELPERS)


def _path_shorthand_click_args(args: Sequence[str]) -> Optional[List[str]]:
    non_json_args = [arg for arg in args if arg != "--json"]
    if len(non_json_args) != 1:
        return None

    candidate = Path(non_json_args[0])
    if not candidate.exists():
        return None

    click_args = ["map", "--path", non_json_args[0]]
    if "--json" in args:
        click_args = ["--json", *click_args]
    return click_args


def _native_help_lines() -> List[str]:
    lines: List[str] = []
    for summary in _native_command_summary():
        description = summary.get("summary") or summary.get("description") or ""
        description = description.splitlines()[0].strip()
        description = textwrap.shorten(description, width=78, placeholder="...")
        lines.append(f"  {summary['name']:<20} {description}")
    return lines


def _print_root_help() -> None:
    click.echo("Usage: iobrpy-cli [OPTIONS] COMMAND [ARGS]...")
    click.echo()
    click.echo(
        "Native-first IOBRpy harness. Agent-facing command schemas and help for all "
        "non-ai commands are constrained by `src/iobrpy/RAG_MCP/iobrpy_required_params.json`."
    )
    click.echo()
    click.echo("Quick start:")
    click.echo("  iobrpy-cli doctor --json")
    click.echo("  iobrpy-cli map --path <path> --json              # stage map: continue vs rerun")
    click.echo("  iobrpy-cli recommend --path <path> --task '<task>' --json   # review confirm_parameters")
    click.echo("  iobrpy runall --fastq <dir> --outdir <out> --mode salmon --index <idx> --threads <n> --batch_size <n> --project <name>")
    click.echo("  iobrpy-cli /path/to/data    # shorthand for map --path")
    click.echo()
    click.echo("Helper commands:")
    for name in _helper_command_names():
        click.echo(f"  {name:<10} {_HELPER_DESCRIPTIONS.get(name, '')}")
    click.echo()
    click.echo("Compatibility namespaces:")
    click.echo("  analyze, quantify, workflow, immune, hla_tcr")
    click.echo("  These namespaces forward raw args to the matching native command.")
    click.echo()
    click.echo("Native commands:")
    for line in _native_help_lines():
        click.echo(line)


def _print_namespace_help(namespace: str) -> None:
    mappings = _LEGACY_NAMESPACE_ALIASES[namespace]
    click.echo(f"Usage: iobrpy-cli {namespace} <subcommand> [ARGS]...")
    click.echo()
    click.echo(
        "Compatibility namespace. For native iobrpy commands, raw arguments are "
        "forwarded unchanged to the matching native subcommand."
    )
    click.echo()
    click.echo("Native mappings:")
    for alias, native in sorted(mappings.items()):
        click.echo(f"  {alias:<18} -> {native}")
    helper_subcommands = _LEGACY_NAMESPACE_HELPERS.get(namespace, [])
    if helper_subcommands:
        click.echo()
        click.echo("Helper-only subcommands:")
        for name in helper_subcommands:
            click.echo(f"  {name}")
    click.echo()
    sample_native = next(iter(sorted(set(mappings.values()))), None)
    if sample_native:
        click.echo("For real parameter help, run the native help directly. Example:")
        click.echo(f"  iobrpy-cli {sample_native} --help")


def _run_native_cli(args: Sequence[str]) -> int:
    if args:
        try:
            validate_native_cli_argv(str(args[0]), list(args[1:]))
        except ValueError as exc:
            click.echo(f"Error: {exc}", err=True)
            return 2
    result = subprocess.run([sys.executable, "-m", "iobrpy.main", *args])
    return int(result.returncode)


def _print_native_passthrough_help(args: Sequence[str]) -> int:
    passthrough = _resolve_native_passthrough(args)
    if passthrough is None:
        return 1
    command_name = passthrough[0]
    click.echo(render_command_help(command_name))
    return 0


def _run_click_cli(args: Sequence[str]) -> int:
    try:
        cli.main(args=list(args), prog_name="iobrpy-cli", standalone_mode=True)
        return 0
    except SystemExit as exc:
        code = exc.code
        if code is None:
            return 0
        if isinstance(code, int):
            return code
        return 1


def _dispatch_cli(argv: Sequence[str]) -> int:
    args = list(argv)
    if not args:
        _print_root_help()
        return 0

    if args[0] in {"-h", "--help"}:
        _print_root_help()
        return 0

    path_shorthand = _path_shorthand_click_args(args)
    if path_shorthand is not None:
        return _run_click_cli(path_shorthand)

    legacy_click_args = _resolve_legacy_click_passthrough(args)
    if legacy_click_args is not None:
        return _run_click_cli(legacy_click_args)

    if any(token in {"-h", "--help"} for token in args[1:]):
        passthrough = _resolve_native_passthrough([token for token in args if token not in {"-h", "--help"}])
        if passthrough is not None:
            return _print_native_passthrough_help(args)

    if "--json" in args and args[0] != "--json":
        json_index = args.index("--json")
        click_args = args[:json_index] + args[json_index + 1:]
        passthrough = _resolve_native_passthrough(click_args)
        if passthrough is not None:
            click.echo(
                "Error: --json is only supported for helper commands such as doctor, "
                "map, recommend, and commands.",
                err=True,
            )
            return 2
        return _run_click_cli(["--json", *click_args])

    if args[0] == "--json":
        passthrough = _resolve_native_passthrough(args[1:])
        if passthrough is not None:
            click.echo(
                "Error: --json is only supported for helper commands such as doctor, "
                "map, recommend, and commands.",
                err=True,
            )
            return 2
        return _run_click_cli(args)

    namespace = _normalize_cli_token(args[0])
    if namespace in _LEGACY_NAMESPACE_ALIASES and len(args) == 1:
        _print_namespace_help(namespace)
        return 0

    if namespace in _LEGACY_NAMESPACE_ALIASES and args[1] in {"-h", "--help"}:
        _print_namespace_help(namespace)
        return 0

    passthrough = _resolve_native_passthrough(args)
    if passthrough is not None:
        return _run_native_cli(passthrough)

    return _run_click_cli(args)


# ============================================================================
# CLI Group
# ============================================================================

@click.group()
@click.version_option(version=__version__, prog_name="iobrpy-cli")
@click.option('--json', is_flag=True, help='Output in JSON format for agent consumption')
def cli(json: bool):
    """IOBRpy CLI harness - Stateful CLI for TME analysis."""
    global _json_output
    _json_output = json


# ============================================================================
# Agent Setup Commands
# ============================================================================


@cli.group()
def agent():
    """Install persistent agent integrations such as Codex skills and MCP configs."""
    pass


@agent.command("install")
@click.option(
    "--client",
    "clients",
    multiple=True,
    type=click.Choice([*SUPPORTED_AGENT_CLIENTS, "all"]),
    default=("codex",),
    show_default=True,
    help="Agent client(s) to configure.",
)
@click.option("--skill/--no-skill", default=True, help="Install packaged `/iobrpy` and `/iobrpy-result` guidance, plugins, and entrypoints when supported.")
@click.option("--mcp/--no-mcp", default=True, help="Configure MCP integration for each selected client.")
@click.option("--force", is_flag=True, help="Overwrite the packaged Codex skill when it already exists.")
@click.option("--dry-run", is_flag=True, help="Show what would change without writing files or invoking client CLIs.")
@click.option("--server-name", default="iobrpy", show_default=True, help="MCP server name to register.")
@click.option("--codex-home", type=click.Path(path_type=Path, file_okay=False), help="Override the Codex home directory.")
@click.option("--claude-home", type=click.Path(path_type=Path, file_okay=False), help="Override the Claude Code home directory.")
@click.option("--claude-command", default="claude", show_default=True, help="Claude Code CLI command name.")
def agent_install(
    clients: Sequence[str],
    skill: bool,
    mcp: bool,
    force: bool,
    dry_run: bool,
    server_name: str,
    codex_home: Optional[Path],
    claude_home: Optional[Path],
    claude_command: str,
):
    """Install Codex and Claude Code iobrpy entrypoints, result assets, and MCP registrations."""
    payload = install_agent_bundle(
        list(clients),
        include_skill=skill,
        include_mcp=mcp,
        force=force,
        dry_run=dry_run,
        server_name=server_name,
        codex_home=codex_home,
        claude_home=claude_home,
        claude_command=claude_command,
    )
    _print_agent_install_result(payload)
    if not payload["success"]:
        raise click.exceptions.Exit(1)


@agent.command("status")
@click.option(
    "--client",
    "clients",
    multiple=True,
    type=click.Choice([*SUPPORTED_AGENT_CLIENTS, "all"]),
    default=("all",),
    show_default=True,
    help="Agent client(s) to inspect.",
)
@click.option("--skill/--no-skill", default=True, help="Inspect packaged `/iobrpy` and `/iobrpy-result` guidance, plugins, and entrypoint status.")
@click.option("--mcp/--no-mcp", default=True, help="Inspect MCP integration status for each selected client.")
@click.option("--server-name", default="iobrpy", show_default=True, help="MCP server name to inspect.")
@click.option("--codex-home", type=click.Path(path_type=Path, file_okay=False), help="Override the Codex home directory.")
@click.option("--claude-home", type=click.Path(path_type=Path, file_okay=False), help="Override the Claude Code home directory.")
@click.option("--claude-command", default="claude", show_default=True, help="Claude Code CLI command name.")
def agent_status(
    clients: Sequence[str],
    skill: bool,
    mcp: bool,
    server_name: str,
    codex_home: Optional[Path],
    claude_home: Optional[Path],
    claude_command: str,
):
    """Show IOBRpy workflow, result, plugin, and MCP status without modifying user configuration."""
    payload = agent_status_bundle(
        list(clients),
        include_skill=skill,
        include_mcp=mcp,
        server_name=server_name,
        codex_home=codex_home,
        claude_home=claude_home,
        claude_command=claude_command,
    )
    _print_agent_status_result(payload)


# ============================================================================
# Project Commands
# ============================================================================

@cli.group()
def project():
    """Manage harness-local project metadata; this does not analyze a dataset path by itself."""
    pass


@project.command()
@click.argument('name')
@click.option('--root', '-r', default='.', type=click.Path(), help='Root directory for projects')
@click.option('--description', '-d', help='Project description')
@click.option('--input-type', type=click.Choice(['fastq', 'tpm', 'counts']), help='Project input type')
@click.option('--fastq-dir', type=click.Path(), help='FASTQ input directory')
@click.option('--tpm-matrix', type=click.Path(), help='TPM matrix file')
@click.option('--count-matrix', type=click.Path(), help='Count matrix file')
@click.option('--organism', default='hsa', help='Organism (hsa or mmus)')
@click.option('--mode', type=click.Choice(['salmon', 'star']), help='Quantification mode')
@click.option('--threads', default=8, help='Thread count')
def create(name: str, root: str, description: str, input_type: str, fastq_dir: str,
           tpm_matrix: str, count_matrix: str, organism: str, mode: str, threads: int):
    """Create a new IOBRpy project."""
    manager = ProjectManager(Path(root))

    try:
        kwargs = {
            'description': description,
            'organism': organism,
            'threads': threads,
        }
        if input_type:
            kwargs['input_type'] = input_type
        if fastq_dir:
            kwargs['fastq_dir'] = Path(fastq_dir)
            kwargs['input_type'] = 'fastq'
        if tpm_matrix:
            kwargs['tpm_matrix'] = Path(tpm_matrix)
            kwargs['input_type'] = 'tpm'
        if count_matrix:
            kwargs['count_matrix'] = Path(count_matrix)
            kwargs['input_type'] = 'counts'
        if mode:
            kwargs['mode'] = mode

        proj = manager.create_project(name, **kwargs)
        print_result(proj.get_status(), f"Project '{name}' created at {proj.project_dir}")
    except FileExistsError:
        print_json(error_response(f"Project '{name}' already exists"))
        sys.exit(1)
    except Exception as e:
        print_json(error_response(f"Failed to create project: {str(e)}"))
        sys.exit(1)


@project.command('list')
@click.option('--root', '-r', default='.', type=click.Path(), help='Root directory for projects')
def list_projects(root: str):
    """List all IOBRpy projects."""
    manager = ProjectManager(Path(root))
    projects = manager.list_projects()

    if _json_output:
        print_json(success_response(projects, message=f"Found {len(projects)} projects"))
    else:
        if not projects:
            click.echo("No projects found.")
            return

        click.echo(click.style(f"Found {len(projects)} project(s):", fg='blue'))
        for p in projects:
            status_icon = "READY" if p.get('input_files', 0) > 0 else "EMPTY"
            click.echo(f"  {status_icon} {p['name']:20} | {p['input_type'] or 'No input type':10} | {p['organism']:4} | {p['input_files']} files")


@project.command()
@click.argument('name')
@click.option('--root', '-r', default='.', type=click.Path(), help='Root directory for projects')
def status(name: str, root: str):
    """Show project status."""
    manager = ProjectManager(Path(root))

    try:
        proj = manager.get_project(name)
        status = proj.get_status()
        print_result(status, f"Project '{name}' status")
    except FileNotFoundError:
        print_json(error_response(f"Project '{name}' not found"))
        sys.exit(1)


@project.command()
@click.argument('name')
@click.option('--root', '-r', default='.', type=click.Path(), help='Root directory for projects')
def show(name: str, root: str):
    """Show project details."""
    manager = ProjectManager(Path(root))

    try:
        proj = manager.get_project(name)
        details = {
            'name': proj.name,
            'path': str(proj.project_dir),
            'config': proj.config.to_dict(),
            'input_dir': str(proj.get_input_dir()),
            'output_dir': str(proj.get_output_dir()),
            'logs_dir': str(proj.get_logs_dir()),
        }
        if _json_output:
            print_json(success_response(details))
        else:
            click.echo(click.style(f"Project: {proj.name}", fg='blue', bold=True))
            click.echo(f"Path: {proj.project_dir}")
            click.echo(f"Input: {proj.get_input_dir()}")
            click.echo(f"Output: {proj.get_output_dir()}")
            click.echo(f"Logs: {proj.get_logs_dir()}")
            click.echo(f"Input type: {proj.config.input_type or 'Not set'}")
            click.echo(f"Organism: {proj.config.organism}")
            click.echo(f"Mode: {proj.config.mode or 'Not set'}")
    except FileNotFoundError:
        print_json(error_response(f"Project '{name}' not found"))
        sys.exit(1)


@project.command()
@click.argument('name')
@click.option('--root', '-r', default='.', type=click.Path(), help='Root directory for projects')
@click.option('--force', '-f', is_flag=True, help='Force deletion without confirmation')
def delete(name: str, root: str, force: bool):
    """Delete a project."""
    manager = ProjectManager(Path(root))

    try:
        if not force:
            if not click.confirm(f"Are you sure you want to delete project '{name}'?"):
                click.echo("Aborted.")
                return

        if manager.delete_project(name):
            click.echo(f"Project '{name}' deleted.")
        else:
            click.echo(f"Failed to delete project '{name}'.")
    except FileNotFoundError:
        print_json(error_response(f"Project '{name}' not found"))
        sys.exit(1)


# ============================================================================
# Analysis Commands
# ============================================================================


# Deconvolution shortcut commands - convenient aliases for common methods


# ============================================================================
# Immune Analysis Commands (HLA/TCR/BCR)
# ============================================================================


# ============================================================================
# Quantification Commands
# ============================================================================


# ============================================================================
# HLA/TCR/BCR Commands
# ============================================================================


# ============================================================================
# Workflow Commands
# ============================================================================


# ============================================================================
# Version Command
# ============================================================================

@cli.command('version')
@click.option('--external/--no-external', default=True, help='Check external tool versions')
def version_cmd(external: bool):
    """Show version information for IOBRpy and external tools."""
    from .core import QuantificationWorkflow

    workflow = QuantificationWorkflow()

    click.echo("Checking version information...")
    click.echo(f"  External tools: {external}")
    click.echo()

    result = workflow.get_version_info(check_external=external)

    result_data = {
        'iobrpy_version': result.iobrpy_version,
        'iobrpy_installed': result.iobrpy_installed,
        'external_tools': result.external_tools or {},
        'python_version': result.python_version,
    }

    # Print detailed version results
    if not _json_output:
        click.echo(click.style(result.message, fg='blue'))
        if result.external_tools:
            click.echo("\nExternal Tools:")
            for tool, version in result.external_tools.items():
                status_color = 'green' if 'not found' not in version and 'error' not in version else 'red'
                click.echo(f"  {tool:10} {click.style(version, fg=status_color)}")

    print_result(result_data, result.message)


# ============================================================================
# Export Commands
# ============================================================================

@cli.group()
def export():
    """Export analysis results."""
    pass


@export.command('json')
@click.argument('data-file', type=click.Path(exists=True))
@click.option('--output', '-o', type=click.Path(), help='Output file')
@click.option('--pretty', is_flag=True, help='Pretty-print JSON')
def export_json(data_file: str, output: str, pretty: bool):
    """Export file as JSON."""
    exporter = Exporter(Path(data_file).parent)

    # Read the data file
    try:
        import pandas as pd
        df = pd.read_csv(data_file)
        data = df.to_dict(orient='records')
    except Exception:
        with open(data_file, 'r') as f:
            data = f.read()

    result = exporter.export_json(data, Path(output) if output else None, pretty=pretty)
    print_result({'output': result.output_path}, result.message if result.success else "Failed")


@export.command('summary')
@click.argument('results-dir', type=click.Path(exists=True))
@click.option('--output', '-o', type=click.Path(), help='Output file')
def export_summary(results_dir: str, output: str):
    """Create a summary report of analysis results."""
    exporter = Exporter(Path(results_dir))

    result = exporter.create_summary_report(
        Path(results_dir),
        Path(output) if output else None,
    )

    print_result({'output': result.output_path}, result.message if result.success else "Failed")


# ============================================================================
# Utility Commands
# ============================================================================

@cli.command()
@click.argument('path', type=click.Path())
def info(path: str):
    """Show file or directory information."""
    p = Path(path)

    if p.is_file():
        result = format_file_info(p)
    elif p.is_dir():
        result = format_directory_info(p, recursive=False)
    else:
        result = error_response(f"Path not found: {path}")

    print_json(result)


@cli.command()
@click.argument('path', type=click.Path(exists=True))
def ls(path: str):
    """List directory contents."""
    p = Path(path)

    if not p.is_dir():
        print_json(error_response(f"Not a directory: {path}"))
        sys.exit(1)

    result = format_directory_info(p, recursive=False)
    print_json(result)


@cli.command()
@click.option('--details', is_flag=True, help='Include full tool schemas')
def commands(details: bool):
    """List native iobrpy commands with semantic summaries, inputs, outputs, and default behaviors."""
    tool_summaries = _native_command_summary()
    payload: Dict[str, Any] = {
        "success": True,
        "entrypoint": "iobrpy-cli",
        "native_invocation_pattern": "iobrpy <native_command> [native_args...]",
        "harness_invocation_pattern": "iobrpy-cli <native_command> [native_args...]",
        "path_shorthand": "iobrpy-cli <existing_path> -> map --path <existing_path>",
        "helper_commands": [
            {"name": name, "description": _HELPER_DESCRIPTIONS.get(name, "")}
            for name in _helper_command_names()
        ],
        "native_command_count": len(tool_summaries),
        "commands": tool_summaries,
        "policy": {
            "excluded_native_commands": ["ai"],
            "preferred_first_step": "map",
            "compatibility_namespaces": ["analyze", "quantify", "workflow", "immune", "hla_tcr"],
        },
    }
    if details:
        payload["tool_schemas"] = get_native_tools()
    _print_structured(payload)


@cli.command()
@click.option('--path', default='.', show_default=True, type=click.Path(), help='Input path to place on the IOBRpy roadmap')
@click.option('--max-depth', default=8, show_default=True, type=int, help='Maximum directory depth to inspect')
@click.option('--max-entries', default=8000, show_default=True, type=int, help='Maximum file or directory names to scan. Use 0 to disable the entry cap, which is useful for focused deep scans on complex result directories.')
@click.option('--quick', is_flag=True, hidden=True, help='Deprecated and ignored; map now always uses the default deep/full scan path.')
@click.option('--focus', multiple=True, type=click.Path(), help='Deep-scan one or more likely result subdirectories while only shallowly censusing other large generic branches')
@click.option('--investigate-existing', is_flag=True, help='Run CLI-native fallback investigation for nonstandard existing-result layouts')
def map(path: str, max_depth: int, max_entries: int, quick: bool, focus: Tuple[str, ...], investigate_existing: bool):
    """Detect the current IOBRpy pipeline stage for a path and suggest whether to continue or rerun.

    The default behavior is the deeper scan path, which is safer for structurally
    complex directories. The legacy ``--quick`` flag is accepted for backward
    compatibility but ignored. For deeper focused scans, ``--max-entries 0``
    disables the entry cap.
    """
    requested_quick = quick
    payload = map_pipeline_path(
        Path(path),
        max_depth=max_depth,
        max_entries=max_entries,
        quick=False,
        focus=focus,
        investigate_existing=investigate_existing,
        auto_scan_retry=True,
        auto_investigate_existing=True,
    )
    if requested_quick:
        payload["quick_request_ignored"] = True
        payload["quick_mode_deprecated"] = True
        payload["quick_mode_deprecation_note"] = (
            "The legacy --quick flag is ignored; map now uses the default deep/full scan path."
        )
    payload["entrypoint"] = "iobrpy-cli"
    payload["next_steps"] = [
        "Continue from the current stage when resume_recommended is true instead of rerunning the full pipeline by default.",
        "Run iobrpy-cli recommend --path <path> --task '<task>' --json after map when you want a command recommendation for the next biological task.",
        "Confirm environment-specific required parameters such as index and output paths with the user before execution.",
    ]
    _print_pipeline_map_result(payload)
    if not payload.get("success"):
        raise click.exceptions.Exit(1)


def _find_agent_manifest(start: Optional[Path] = None) -> Optional[Path]:
    current = (start or Path.cwd()).resolve()
    for directory in (current, *current.parents):
        candidate = directory / "agent-manifest.json"
        if candidate.is_file():
            return candidate.resolve()
    return None


@cli.command()
@click.option('--path', type=click.Path(), help='Input path to inspect')
@click.option('--task', default='', help='Natural-language task description')
@click.option('--external/--no-external', default=False, help='Check external tools like salmon/star/trust4')
def doctor(path: str, task: str, external: bool):
    """Show environment diagnostics plus the preferred analysis entrypoints for the current task/path."""
    version_info: Dict[str, Any] = {}
    root_version = _distribution_version("iobrpy")
    standalone_harness_version = _distribution_version("iobrpy-cli")
    if external:
        workflow = QuantificationWorkflow()
        result = workflow.get_version_info(check_external=True)
        version_info = {
            "iobrpy_version": result.iobrpy_version,
            "iobrpy_installed": result.iobrpy_installed,
            "external_tools": result.external_tools or {},
            "python_version": result.python_version,
            "message": result.message,
        }
    else:
        try:
            version_info = {
                "iobrpy_version": importlib_metadata.version("iobrpy"),
                "iobrpy_installed": True,
                "python_version": platform.python_version(),
            }
        except importlib_metadata.PackageNotFoundError:
            version_info = {
                "iobrpy_version": None,
                "iobrpy_installed": False,
                "python_version": platform.python_version(),
            }

    detected = _detect_input_summary(Path(path)) if path else None
    pipeline_map = analyze_pipeline_path(Path(path)) if path else None
    recommendation = _recommend_for_summary(detected, task) if detected else None
    agent_manifest = _find_agent_manifest()
    payload = {
        "success": True,
        "entrypoint": "iobrpy-cli",
        "python_executable": sys.executable,
        "platform": platform.platform(),
        "cwd": os.getcwd(),
        "console_scripts": _console_script_names(),
        "commands_on_path": {
            name: _command_on_path(name)
            for name in ("iobrpy", "iobrpy-cli", "iobrpy-cli-mcp")
        },
        "installed_distributions": {
            "iobrpy": root_version,
            "iobrpy-cli": standalone_harness_version,
        },
        "package_conflicts": (
            [
                "A standalone iobrpy-cli distribution is also installed. "
                "If its code is stale, it can shadow the harness bundled with iobrpy."
            ]
            if standalone_harness_version
            else []
        ),
        "version_info": version_info,
        "detected_input": detected,
        "pipeline_map": pipeline_map,
        "recommendation": recommendation,
        "agent_manifest": str(agent_manifest) if agent_manifest else None,
        "guidance": [
            "Prefer iobrpy <native_command> or iobrpy-cli-mcp before scanning source files.",
            "Do not substitute the R IOBR package when Python iobrpy is available.",
            "Run iobrpy-cli map --path <path> --json first for path-driven requests so you know whether to continue downstream or rerun.",
            "When recommend returns confirm_parameters, confirm those before execution.",
        ],
    }
    _print_structured(payload)


@cli.command()
@click.option('--path', type=click.Path(), help='Input path to inspect')
@click.option('--task', default='', help='Natural-language task description')
def recommend(path: str, task: str):
    """Classify an input path and recommend the correct native iobrpy workflow using the required-params JSON."""
    if not path and not task:
        _print_structured(
            error_response("Provide at least one of --path or --task so the harness can recommend a workflow.")
        )
        raise click.exceptions.Exit(1)

    detected = _detect_input_summary(Path(path)) if path else {"kind": "unspecified", "path": None}
    pipeline_map = analyze_pipeline_path(Path(path)) if path else None
    recommendation = _recommend_for_summary(detected, task)
    payload = {
        "success": True,
        "entrypoint": "iobrpy-cli",
        "task": task,
        "detected_input": detected,
        "pipeline_map": pipeline_map,
        "recommendation": recommendation,
        "next_steps": [
            "Use iobrpy-cli map --path <path> --json first when you need to decide between continuing an existing analysis and rerunning it.",
            "Use iobrpy-cli commands --json to inspect the available native commands.",
            "Review recommendation.confirm_parameters before running a command so the JSON-defined confirmations are not skipped.",
            "Prefer iobrpy <native_command> ... rather than analyze/quantify wrappers when possible.",
            "Use iobrpy-cli-mcp when your agent supports MCP tool registration.",
        ],
    }
    _print_structured(payload)


# ============================================================================
# REPL Mode
# ============================================================================

@cli.command('repl')
@click.option('--root', '-r', default='.', type=click.Path(), help='Root directory for projects')
@click.option('--sessions', type=click.Path(), help='Session directory')
def repl(root: str, sessions: str):
    """Start interactive REPL mode."""
    import time

    from prompt_toolkit import PromptSession
    from prompt_toolkit.history import FileHistory
    from prompt_toolkit.auto_suggest import AutoSuggestFromHistory

    click.echo(click.style("IOBRpy CLI Harness - REPL Mode", fg='blue', bold=True))
    click.echo("Type 'help' for available commands, 'exit' to quit.")
    click.echo()

    # Initialize managers
    proj_manager = ProjectManager(Path(root))
    session_dir = Path(sessions) if sessions else Path.home() / '.iobrpy' / 'sessions'
    session_manager = SessionManager(session_dir)
    current_session = session_manager.create_session()

    # Set up prompt session
    prompt_session = PromptSession(
        history=FileHistory(session_dir / 'history'),
        auto_suggest=AutoSuggestFromHistory(),
    )

    active_project = None

    while True:
        try:
            # Build prompt
            project_part = f"[{active_project}] " if active_project else ""
            prompt_text = f"{project_part}iobrpy> "

            user_input = prompt_session.prompt(prompt_text).strip()

            if not user_input:
                continue

            if user_input in ('exit', 'quit', 'q'):
                click.echo("Goodbye!")
                break

            if user_input == 'help':
                print_help()
                continue

            if user_input == 'status':
                if active_project:
                    proj = proj_manager.get_project(active_project)
                    click.echo(f"Project: {active_project}")
                    click.echo(f"  Path: {proj.project_dir}")
                    click.echo(f"  Input type: {proj.config.input_type or 'Not set'}")
                else:
                    click.echo("No active project. Use 'use <name>' to set one.")
                continue

            if user_input.startswith('use '):
                active_project = user_input[4:].strip()
                if active_project:
                    try:
                        proj_manager.get_project(active_project)
                        click.echo(f"Now using project: {active_project}")
                    except FileNotFoundError:
                        click.echo(f"Project '{active_project}' not found")
                        active_project = None
                continue

            if user_input == 'projects':
                projects = proj_manager.list_projects()
                for p in projects:
                    marker = "* " if p['name'] == active_project else "  "
                    click.echo(f"{marker}{p['name']}")
                continue

            if user_input == 'history':
                for i, entry in enumerate(current_session.get_history(limit=10), 1):
                    click.echo(f"  [{i}] {entry.command}")
                continue

            # Record and execute command
            start_time = time.time()
            exit_code = 0

            try:
                # Execute as shell command
                import subprocess
                result = subprocess.run(user_input, shell=True, cwd=Path.cwd())
                exit_code = result.returncode
            except Exception as e:
                click.echo(f"Error: {e}")
                exit_code = 1

            duration = int((time.time() - start_time) * 1000)
            current_session.record_command(user_input, str(Path.cwd()), exit_code, None, duration)

        except KeyboardInterrupt:
            click.echo("\nUse 'exit' to quit.")
        except EOFError:
            click.echo("\nGoodbye!")
            break


def print_help():
    """Print REPL help."""
    help_text = """
Available REPL commands:
  use <name>      Set active project
  projects         List all projects
  status           Show current status
  history          Show command history
  help             Show this help
  exit, quit, q    Exit REPL

Any IOBRpy command can be entered directly (e.g., 'analyze tme-profile input.csv').
"""
    click.echo(help_text)


# ============================================================================
# Main Entry Point
# ============================================================================

def main():
    """Main entry point."""
    raise SystemExit(_dispatch_cli(sys.argv[1:]))


# Load extracted helpers after the runtime hooks used by integrations.
if __name__ == "__main__":
    sys.modules.setdefault("iobrpy_cli.iobrpy.iobrpy_cli", sys.modules[__name__])

from .cli_legacy import (
    analyze,
    tme_profile,
    signature_score,
    estimate_command,
    ips_command,
    mcpcounter_command,
    deconvolute,
    lr_analysis,
    combine_results,
    cibersort_cmd,
    quantiseq_cmd,
    epic_cmd,
    bayesprism_cmd,
    immune,
    trust4_cmd,
    spechla_cmd,
    extract_hla_read_cmd,
    hla_typing_cmd,
    quantify,
    fastq_qc,
    runall_cmd,
    quantify_clean,
    quantify_validate,
    quantify_scan_fastq,
    hla_tcr,
    workflow,
    prepare_salmon,
    count2tpm,
    anno_eset,
    calculate_sig_score,
    batch_salmon,
    merge_salmon,
    batch_star_count,
    merge_star_count,
    log2_eset,
    tme_cluster,
    nmf_cluster,
    mouse2human,
    remove_version,
    mouse2human_eset,
    lr_cal,
)


if __name__ == '__main__':
    main()

