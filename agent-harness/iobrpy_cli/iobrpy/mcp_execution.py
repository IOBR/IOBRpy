"""Native command execution and bounded recovery.

Runtime hooks stay on the original module to preserve its public integration API.
"""

from __future__ import annotations

import shlex
import subprocess
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

from . import mcp_server as _host


def _split_internal_native_arguments(arguments: Dict[str, Any]) -> Tuple[Dict[str, Any], Dict[str, Any]]:
    public_arguments: Dict[str, Any] = {}
    internal_arguments: Dict[str, Any] = {}
    for key, value in arguments.items():
        if isinstance(key, str) and key.startswith(_host._INTERNAL_NATIVE_ARGUMENT_PREFIX):
            internal_arguments[key] = value
        else:
            public_arguments[key] = value
    return public_arguments, internal_arguments

def _coerce_internal_bool(value: Any, default: bool = True) -> bool:
    if value is None:
        return default
    if isinstance(value, bool):
        return value
    if isinstance(value, str):
        normalized = value.strip().lower()
        if normalized in {"false", "0", "no", "off"}:
            return False
        if normalized in {"true", "1", "yes", "on"}:
            return True
    return bool(value)

def _run_native_process(argv: Sequence[str]) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        [sys.executable, "-m", "iobrpy.main", *argv],
        capture_output=True,
        text=True,
        check=False,
    )

def _native_process_result(
    command_name: str,
    argv: Sequence[str],
    process: subprocess.CompletedProcess[str],
) -> Dict[str, Any]:
    invocation_parts = [sys.executable, "-m", "iobrpy.main", *argv]
    return {
        "success": process.returncode == 0,
        "command": command_name,
        "argv": list(argv),
        "invocation": " ".join(shlex.quote(part) for part in invocation_parts),
        "returncode": process.returncode,
        "stdout": process.stdout,
        "stderr": process.stderr,
    }

def _output_path_looks_like_file(path: Path) -> bool:
    name = path.name.lower()
    return name.endswith(
        (
            ".csv",
            ".csv.gz",
            ".tsv",
            ".tsv.gz",
            ".txt",
            ".txt.gz",
            ".json",
            ".json.gz",
            ".rds",
            ".pkl",
            ".pickle",
            ".xlsx",
            ".xls",
            ".gz",
        )
    )

def _directory_target_for_output_path(path: Path) -> Path:
    return path.parent if _output_path_looks_like_file(path) else path

def _materialize_directory_targets(paths: Sequence[Path]) -> List[str]:
    created: List[str] = []
    seen: set[str] = set()
    for path in paths:
        rendered = str(path)
        if not rendered or rendered in seen:
            continue
        path.mkdir(parents=True, exist_ok=True)
        seen.add(rendered)
        created.append(rendered)
    return created

def _materialize_output_targets_from_arguments(arguments: Dict[str, Any]) -> List[str]:
    output_dirs: List[Path] = []
    for key in ("output", "outdir"):
        value = arguments.get(key)
        if not isinstance(value, str) or not value:
            continue
        output_dirs.append(_directory_target_for_output_path(Path(value)))
    return _materialize_directory_targets(output_dirs)

def _trim_output_excerpt(text: str, limit: int = 1200) -> str:
    if len(text) <= limit:
        return text
    return f"...\n{text[-limit:]}"

def _summarize_failure_for_transport(result: Dict[str, Any]) -> Dict[str, Any]:
    summary = {
        "command": result.get("command"),
        "argv": result.get("argv"),
        "invocation": result.get("invocation"),
        "returncode": result.get("returncode"),
    }
    stdout = result.get("stdout")
    stderr = result.get("stderr")
    if isinstance(stdout, str) and stdout:
        summary["stdout_excerpt"] = _trim_output_excerpt(stdout)
    if isinstance(stderr, str) and stderr:
        summary["stderr_excerpt"] = _trim_output_excerpt(stderr)
    if "failure_guidance" in result:
        summary["failure_guidance"] = result["failure_guidance"]
    if result.get("recovered_from_failure"):
        summary["recovered_from_failure"] = True
    return summary

def _auto_recovery_step_record(
    index: int,
    step: Dict[str, Any],
    result: Dict[str, Any],
    created_output_targets: Sequence[str],
) -> Dict[str, Any]:
    record = {
        "index": index,
        "command": step.get("command"),
        "why": step.get("why"),
        "suggested_arguments": step.get("suggested_arguments", {}),
        "created_output_targets": list(created_output_targets),
        "success": result.get("success"),
        "returncode": result.get("returncode"),
        "invocation": result.get("invocation"),
    }
    if not result.get("success"):
        record["failure"] = _summarize_failure_for_transport(result)
    return record

def _attempt_retry_after_preparing_output_targets(
    command_name: str,
    arguments: Dict[str, Any],
) -> Tuple[Optional[Dict[str, Any]], Optional[Dict[str, Any]]]:
    created_output_targets = _materialize_output_targets_from_arguments(arguments)
    if not created_output_targets:
        return None, None

    retry_result = _execute_native_command(
        command_name,
        arguments,
        allow_output_dir_retry=False,
    )
    retry_step = _auto_recovery_step_record(
        1,
        {
            "command": command_name,
            "why": "Retry the original command after creating the missing output target directories.",
            "suggested_arguments": dict(arguments),
        },
        retry_result,
        created_output_targets,
    )
    payload = {
        "attempted": True,
        "mode": "retry_same_command_after_preparing_output_targets",
        "used_path_id": "retry_same_command_after_preparing_output_targets",
        "success": bool(retry_result.get("success")),
        "steps": [retry_step],
        "created_output_targets": created_output_targets,
    }
    if not retry_result.get("success"):
        payload["failed_step"] = retry_step
    return payload, retry_result if retry_result.get("success") else None

def _maybe_auto_recover_native_failure(
    command_name: str,
    arguments: Dict[str, Any],
    failure_guidance: Dict[str, Any],
    *,
    allow_output_dir_retry: bool,
) -> Tuple[Optional[Dict[str, Any]], Optional[Dict[str, Any]]]:
    classification = failure_guidance.get("classification", {})
    classification_id = classification.get("id")

    if allow_output_dir_retry and classification_id == "missing_output_directory":
        auto_recovery, recovered_result = _attempt_retry_after_preparing_output_targets(command_name, arguments)
        if auto_recovery is not None:
            return auto_recovery, recovered_result

    return None, None

def _execute_native_command(
    command_name: str,
    arguments: Dict[str, Any],
    *,
    allow_output_dir_retry: bool,
) -> Dict[str, Any]:
    argv = _host._build_cli_argv(command_name, arguments)
    process = _run_native_process(argv)
    result = _native_process_result(command_name, argv, process)

    if process.returncode == 0:
        return result

    failure_guidance = _host._native_failure_guidance(
        command_name,
        arguments,
        process.stdout,
        process.stderr,
    )
    result["failure_guidance"] = failure_guidance

    auto_recovery, recovered_result = _maybe_auto_recover_native_failure(
        command_name,
        arguments,
        failure_guidance,
        allow_output_dir_retry=allow_output_dir_retry,
    )
    if auto_recovery is not None:
        result["auto_recovery"] = auto_recovery
        if recovered_result is not None and recovered_result.get("success"):
            recovered = dict(recovered_result)
            recovered["recovered_from_failure"] = True
            recovered["initial_failure"] = _summarize_failure_for_transport(result)
            recovered["failure_guidance"] = failure_guidance
            recovered["auto_recovery"] = auto_recovery
            return recovered

    return result

def call_tool(command_name: str, arguments: Dict[str, Any]) -> Dict[str, Any]:
    if command_name in _host._HELPER_TOOL_NAMES:
        return _host._call_helper_tool(command_name, arguments)

    public_arguments, internal_arguments = _split_internal_native_arguments(arguments)
    allow_auto_recovery = _coerce_internal_bool(
        internal_arguments.get("_allow_auto_recovery"),
        default=False,
    )
    return _execute_native_command(
        command_name,
        public_arguments,
        allow_output_dir_retry=allow_auto_recovery,
    )
