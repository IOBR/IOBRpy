"""Agent helper tool schemas.

Runtime hooks stay on the original module to preserve its public integration API.
"""

from __future__ import annotations

from typing import Any, Dict, List, Optional, Sequence, Tuple


def _build_helper_tools() -> List[Dict[str, Any]]:
    return [
        {
            "name": "list_native_commands",
            "title": "List native iobrpy commands",
            "description": (
                "Return the native iobrpy command catalog with semantic summaries, inputs, outputs, "
                "defaults, and confirm-parameter hints."
            ),
            "inputSchema": {
                "type": "object",
                "properties": {
                    "details": {
                        "type": "boolean",
                        "default": False,
                        "description": "When true, include full native MCP tool schemas in the payload.",
                    },
                },
                "additionalProperties": False,
            },
            "annotations": {
                "toolType": "agent_helper",
                "returnsStructuredPayload": True,
                "recommendedUse": "Use before execution when the agent needs the native command surface.",
            },
        },
        {
            "name": "map_path",
            "title": "Map an analysis path to the IOBRpy roadmap",
            "description": (
                "Inspect a file or directory, detect the current IOBRpy workflow stage, and return the "
                "structured pipeline-map payload used for continue-versus-rerun reasoning. The default "
                "mode is the deeper scan path, which is more reliable for structurally complex directories."
            ),
            "inputSchema": {
                "type": "object",
                "properties": {
                    "path": {
                        "type": "string",
                        "description": "File or directory to place on the IOBRpy roadmap.",
                    },
                    "max_depth": {
                        "type": "integer",
                        "default": 8,
                        "description": "Maximum directory depth to inspect.",
                    },
                    "max_entries": {
                        "type": "integer",
                        "default": 8000,
                        "description": "Maximum file or directory names to scan. Use 0 to disable the entry cap for a focused deep scan.",
                    },
                    "quick": {
                        "type": "boolean",
                        "default": False,
                        "description": (
                            "Deprecated for agent helper calls. Older clients may still pass this, "
                            "but map_path ignores it and uses the full/deep scan path by default."
                        ),
                    },
                    "focus": {
                        "type": "array",
                        "items": {"type": "string"},
                        "description": (
                            "Deep-scan one or more likely result subdirectories while only shallowly "
                            "censusing other large generic branches. This is especially useful for "
                            "structurally complex directories when you want deeper inspection without "
                            "treating the whole tree as a flat full scan."
                        ),
                    },
                    "investigate_existing": {
                        "type": "boolean",
                        "default": False,
                        "description": "Run CLI-native fallback investigation for nonstandard existing-result layouts.",
                    },
                    "response_detail": {
                        "type": "string",
                        "enum": ["summary", "structured"],
                        "default": "summary",
                        "description": (
                            "Return summary for normal agent display. Use structured only when you need "
                            "the full structured checklist and internal detection fields."
                        ),
                    },
                    "language": {
                        "type": "string",
                        "enum": ["en", "zh", "auto"],
                        "default": "en",
                        "description": (
                            "User-facing language for compact summary rendering. Use en for English requests "
                            "and zh for Chinese requests; auto falls back to English unless CJK task context is available."
                        ),
                    },
                },
                "required": ["path"],
                "additionalProperties": False,
            },
            "annotations": {
                "toolType": "agent_helper",
                "returnsStructuredPayload": True,
                "recommendedUse": "Use first for path-driven tasks before choosing a native workflow.",
            },
        },
        {
            "name": "recommend_workflow",
            "title": "Recommend the next native workflow",
            "description": (
                "Classify an input path and task, then recommend the most appropriate native iobrpy "
                "workflow along with confirm-parameter hints."
            ),
            "inputSchema": {
                "type": "object",
                "properties": {
                    "path": {
                        "type": "string",
                        "description": "Input path to inspect.",
                    },
                    "task": {
                        "type": "string",
                        "default": "",
                        "description": "Natural-language task description.",
                    },
                },
                "anyOf": [{"required": ["path"]}, {"required": ["task"]}],
                "additionalProperties": False,
            },
            "annotations": {
                "toolType": "agent_helper",
                "returnsStructuredPayload": True,
                "recommendedUse": "Use after map_path when the agent needs a workflow recommendation.",
            },
        },
        {
            "name": "doctor_environment",
            "title": "Inspect the environment and preferred entrypoints",
            "description": (
                "Return environment diagnostics, installed entrypoints, optional external-tool version info, "
                "and the preferred workflow recommendation for the current path or task."
            ),
            "inputSchema": {
                "type": "object",
                "properties": {
                    "path": {
                        "type": "string",
                        "description": "Optional input path to inspect.",
                    },
                    "task": {
                        "type": "string",
                        "default": "",
                        "description": "Optional natural-language task description.",
                    },
                    "external": {
                        "type": "boolean",
                        "default": False,
                        "description": "When true, inspect external tools such as salmon, star, and trust4.",
                    },
                },
                "additionalProperties": False,
            },
            "annotations": {
                "toolType": "agent_helper",
                "returnsStructuredPayload": True,
                "recommendedUse": "Use only when environment diagnostics or entrypoint discovery are actually needed.",
            },
        },
        {
            "name": "analyze_path_task",
            "title": "Analyze a path and task for agent planning",
            "description": (
                "Combine path mapping and workflow recommendation into one structured payload so an LLM can "
                "reason over current stage, next choices, confirm-parameters, missing inputs, richer "
                "decision paths, contextual command hints, and a second-stage ambiguity-resolution surface "
                "for directory recognition. Use this after map_path when richer planning is still needed, "
                "not as the first scan on a large directory and not just to render a checklist. By default "
                "the returned payload is a compact summary so agents should not read client tool-result files "
                "or run JSON parser shell commands."
            ),
            "inputSchema": {
                "type": "object",
                "properties": {
                    "path": {
                        "type": "string",
                        "description": "File or directory to analyze.",
                    },
                    "task": {
                        "type": "string",
                        "default": "",
                        "description": "Natural-language task description to pair with the detected path state.",
                    },
                    "quick": {
                        "type": "boolean",
                        "default": False,
                        "description": (
                            "Use quick scan mode for the embedded path map only when the directory layout "
                            "is simple and a fast first pass is more important than completeness. Quick "
                            "scan can miss or misjudge information in complex or mixed-result directories."
                        ),
                    },
                    "max_depth": {
                        "type": "integer",
                        "default": 8,
                        "description": "Maximum directory depth to inspect during the embedded path map.",
                    },
                    "max_entries": {
                        "type": "integer",
                        "default": 8000,
                        "description": "Maximum file or directory names to scan during the embedded path map. Use 0 to disable the entry cap for a focused deep scan.",
                    },
                    "focus": {
                        "type": "array",
                        "items": {"type": "string"},
                        "description": (
                            "Optional focus roots for the embedded path map. Prefer these when a directory "
                            "is structurally complex and you want deeper inspection of likely result roots."
                        ),
                    },
                    "investigate_existing": {
                        "type": "boolean",
                        "default": False,
                        "description": "Run existing-result investigation during the embedded path map.",
                    },
                    "response_detail": {
                        "type": "string",
                        "enum": ["summary", "structured"],
                        "default": "summary",
                        "description": (
                            "Return summary for normal agent display. Use structured only when richer "
                            "planning fields are genuinely needed."
                        ),
                    },
                    "language": {
                        "type": "string",
                        "enum": ["en", "zh", "auto"],
                        "default": "auto",
                        "description": (
                            "User-facing language for compact summary rendering. Use en for English requests, "
                            "zh for Chinese requests, or auto to infer from the task text."
                        ),
                    },
                },
                "required": ["path"],
                "additionalProperties": False,
            },
            "annotations": {
                "toolType": "agent_helper",
                "returnsStructuredPayload": True,
                "recommendedUse": "Use only after map_path when the scan result still needs richer planning; do not call it just to render workflow_checklist.",
            },
        },
    ]
