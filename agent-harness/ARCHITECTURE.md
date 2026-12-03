# CLI module boundaries

Runtime Python files under `iobrpy_cli` stay below 100,000 bytes. Tests are kept
separate and are not part of this size constraint.

The original entrypoint modules remain integration facades: existing imports,
cache resets and command-registration hooks continue to use the same names.
Extracted modules call the facade only for shared runtime hooks; functions and
definitions within one extracted module use local references. No runtime source
execution or copied global namespaces are used.

| Area | Modules |
| --- | --- |
| Native parser metadata and MCP protocol | `mcp_server.py` |
| Static workflow definitions and helper schemas | `mcp_definitions.py`, `mcp_tool_specs.py` |
| MCP response projection | `mcp_transport.py` |
| Existing inputs and recovery candidates | `mcp_input_guidance.py` |
| Execution guardrails and user confirmation | `mcp_confirmation.py` |
| Workflow recommendations and next steps | `mcp_recommendation.py`, `mcp_next_steps.py` |
| Native process execution and recovery | `mcp_execution.py` |
| Path-analysis orchestration | `pipeline_map.py` |
| Stage definitions and content recognition | `pipeline_map_definitions.py`, `pipeline_map_content.py` |
| Function detection and existing-result investigation | `pipeline_map_detection.py`, `pipeline_map_investigation.py` |
| Checklists and downstream guidance | `pipeline_map_guidance.py` |
| Filesystem scanning and presentation | Existing `pipeline_map_scan.py`, `pipeline_map_render.py`, `pipeline_map_scenario.py` |
| Main CLI dispatch and modern helper commands | `iobrpy_cli.py` |
| Legacy Click namespaces | `cli_legacy.py` |

Helper re-exports are loaded after facade runtime definitions. Keep this order:
it lets legacy command decorators register against the original Click group and
keeps integrations that replace facade hooks working. New reusable logic should
go in the relevant helper module rather than growing an entrypoint again.

The `/iobrpy` source assets live in `iobrpy/agent_assets`: the fastpath skill,
Claude Code command and Codex plugin command describe the same native workflow.
SUPPA exports all-sample event PSI and optional isoform PSI; phenotype selection
and differential analysis belong to downstream user workflows.

Path recognition uses result schemas and content before filename conventions.
Names remain scan-priority and provenance hints. Delimited text previews infer
tabs, commas, or semicolons from row structure and support quoted fields and
gzip tables. Distinctive result schemas can be recognized under arbitrary names;
generic expression matrices and cluster assignments are exposed through
`unresolved_result_candidates` when units or algorithm cannot be established.
Content compatibility does not establish which native command was executed.
