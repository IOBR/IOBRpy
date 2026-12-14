"""Shared, bounded input checks for CLI and MCP workflow recommendations."""
from __future__ import annotations

import math
import re
from collections import defaultdict
from pathlib import Path
from typing import Any, Callable, Dict, List

from iobrpy_cli.iobrpy.pipeline_map_render import _logged_tpm_candidate
from iobrpy_cli.iobrpy.pipeline_map import (
    _looks_like_gene_identifier,
    _preview_table_rows,
    _read_text_preview,
)

_FASTQ = re.compile(r"\.(?:fastq|fq)(?:\.gz)?$", re.I)
_MATE = re.compile(r"(.+?)[._-]R?([12])((?:[._-]\d{3})?)$", re.I)
_TRANSCRIPT = re.compile(r"^(?:ENS[A-Z]*T\d+|[NX][MR]_\d+)", re.I)


def _summarize_reads(files: List[Path]) -> Dict[str, Any]:
    mates = defaultdict(list)
    for path in files:
        match = _MATE.fullmatch(_FASTQ.sub("", path.name))
        if match:
            mates[(match[1], match[3])].append(match[2])
    pairs = sum(sorted(tags) == ["1", "2"] for tags in mates.values())
    return {
        "kind": "fastq_directory",
        "fastq_count": len(files),
        "r1_count": sum(tags.count("1") for tags in mates.values()),
        "r2_count": sum(tags.count("2") for tags in mates.values()),
        "pair_count": pairs,
        "unmatched_file_count": len(files) - 2 * pairs,
        "paired": bool(pairs) and len(files) == 2 * pairs,
        "examples": [p.name for p in files[:5]],
    }


def _summarize_matrix_file(path: Path) -> Dict[str, Any]:
    result = {"kind": "unverified_table", "path": str(path), "size_bytes": path.stat().st_size}
    preview = _read_text_preview(path)
    if len(preview) == 64000 and not preview.endswith("\n"):
        preview = preview.rpartition("\n")[0]
    rows = _preview_table_rows(preview, limit=7)
    if len(rows) < 2 or len(rows[1]) < 2:
        return result
    header, data = rows[0], rows[1:]
    result.update(columns=header[:8], preview_rows=len(data))
    name = path.name.lower()
    if header[0].lower() in {"sample", "sample_id", "sampleid", "patient", "patient_id", "subject"}:
        return dict(result, kind="metadata_table")
    width = len(data[0])
    samples = header[1:] if len(header) == width else header
    if len(samples) != width - 1 or len(set(samples)) != len(samples) or not all(samples):
        return result
    if any(len(row) != width or not row[0] for row in data):
        return result
    try:
        values = [float(x) for row in data for x in row[1:]]
    except ValueError:
        return result
    if any(not math.isfinite(x) or x < 0 for x in values):
        return result
    ids = [row[0].split("|")[0] for row in data]
    if len(set(ids)) != len(ids):
        return result
    if _logged_tpm_candidate(str(path)) or name.startswith("log_"):
        return dict(result, kind="logged_expression_candidate")
    if re.search(r"(?:^|[._-])(?:raw_?)?counts?(?:[._-]|$)", name):
        return dict(result, kind="count_matrix_candidate")
    tpm = "tpm" in name or name.startswith("prepare_salmon.")
    if tpm and all(_TRANSCRIPT.match(x) for x in ids):
        return dict(result, kind="transcript_tpm_candidate")
    if "transcript" in name or "transcript" in header[0].lower() or len(header) != width:
        return result
    if tpm and all(_looks_like_gene_identifier(x) for x in ids):
        return dict(result, kind="expression_matrix_file", input_scale="verify_linear_TPM")
    return result


def _detect_input_summary(path: Path) -> Dict[str, Any]:
    try:
        if not path.exists():
            return {"kind": "missing", "path": str(path)}
        if path.is_dir():
            entries = sorted(path.iterdir())
            files = [p for p in entries if p.is_file()]
            reads = [p for p in files if _FASTQ.search(p.name)]
            bams = [p for p in files if p.suffix == ".bam"]
            crams = [p for p in files if p.suffix.lower() == ".cram"]
            if reads and (bams or crams):
                return {"kind": "mixed_inputs", "path": str(path)}
            if reads:
                return _summarize_reads(reads)
            if bams or crams:
                kind = "mixed_alignments" if bams and crams else ("bam_directory" if bams else "cram_directory")
                return {"kind": kind, "bam_count": len(bams), "cram_count": len(crams),
                        "examples": [p.name for p in (bams + crams)[:5]]}
            if any((p / "quant.sf").is_file() for p in entries if p.is_dir()):
                return {"kind": "salmon_root", "path": str(path)}
            return {"kind": "directory", "entry_count": len(entries), "path": str(path)}
        if re.search(r"\.(csv|tsv|txt)(\.gz)?$", path.name, re.I):
            return _summarize_matrix_file(path)
        return {"kind": "file", "path": str(path), "size_bytes": path.stat().st_size}
    except OSError as exc:
        return {"kind": "unreadable", "path": str(path), "preview_error": str(exc)}


def recommend_for_summary(
    summary: Dict[str, Any], task: str, lookup: Callable, pipeline_map: Dict[str, Any] | None = None,
) -> Dict[str, Any]:
    task_text = (task or "").lower()
    kind = summary.get("kind")
    splicing = bool(re.search(r"suppa|\bpsi\b|splicing|剪接", task_text))
    hla = "hla" in task_text
    tme = bool(re.search(r"tme|microenvironment|deconvol|微环境|去卷积|反卷积", task_text))
    command = None
    reason = "Verify the input type, sample set and analysis goal before selecting a workflow."
    known = set()
    notes = []
    review_reason = (pipeline_map or {}).get("input_review_reason")
    if review_reason:
        reason = review_reason
    elif re.search(r"\binterpret(?:ation)?\b|解读|解释已有", task_text):
        reason = "Inspect existing results with iobrpy-result before proposing a new analysis."
    elif splicing:
        if kind in {"transcript_tpm_candidate", "salmon_root"} and not hla:
            command = "suppa"
            known.add("input")
            reason = "Candidate transcript TPM or Salmon root for PSI. Verify sample and transcript coverage and matching IOE/GTF."
            notes.append("Isoform PSI requires --gtf. Confirm a fresh output directory before running.")
        else:
            reason = "SUPPA requires transcript TPM or a Salmon root containing */quant.sf. Check the requested input."
    elif hla and kind != "bam_directory":
        reason = "Batch hla_typing requires direct *.bam files. Resolve nested, mixed or CRAM inputs before selecting a workflow."
    elif kind == "bam_directory" and not tme and not re.search(r"trust4|tcr|bcr|repertoire|extract_hla_read|spechla", task_text):
        command = "hla_typing"
        known.add("bam_dir")
        reason = "Detected direct BAM files. Verify sample IDs and reference for batch HLA typing."
    elif kind == "fastq_directory":
        if summary.get("pair_count") or (re.search(r"single[- ]end|单端", task_text) and not summary.get("r2_count")):
            command = "runall"
            known.add("fastq")
            if "star" in task_text or "salmon" in task_text:
                known.add("mode")
            reason = "Detected FASTQ input. Confirm read layout, sample membership and pipeline mode."
            if summary.get("pair_count") and summary.get("unmatched_file_count"):
                notes.append("Skip unmatched or duplicate mates, report them, and retain valid pairs.")
        else:
            reason = "No unambiguous sample-matched pair. Check orphan or duplicate reads and confirm single-end mode if applicable."
    elif kind == "expression_matrix_file" and not re.search(r"bayesprism|trust4|tcr|bcr|counts?|metadata|临床", task_text):
        command = "tme_profile"
        known.add("input")
        reason = "Candidate gene TPM. Verify linear TPM from the generation record before using tme_profile."
        notes.append("Do not feed a logged matrix, counts, or transcript abundances to tme_profile.")
    elif kind in {"cram_directory", "mixed_alignments"}:
        reason = "Batch hla_typing requires direct BAM files. Confirm the supported input and reference."
    templates = {
        "runall": "runall --fastq <path> --outdir <outdir> --mode <salmon|star> --index <index> --threads <int> --batch_size <int> --project <name>",
        "tme_profile": "tme_profile --input <matrix> --output <outdir> --threads <int>",
        "hla_typing": "hla_typing -b <path> -r <reference> -o <outdir>",
        "suppa": "suppa --input <salmon_root_or_transcript_tpm> --output <outdir>",
    }
    meta = lookup(command) if command else {}
    return {
        "recommended_command": command,
        "requires_clarification": command is None and bool(
            review_reason or kind not in {"directory", "unspecified"} or hla or splicing
            or (tme and not (pipeline_map or {}).get("completed_stages"))
        ),
        "why": reason,
        "suggested_cli": "iobrpy " + templates[command] if command else None,
        "suggested_harness_cli": "iobrpy-cli " + templates[command] if command else None,
        "assumptions": [reason] if command else [],
        "missing_parameters": [name for name in meta.get("required_parameter_names", []) if name not in known],
        "confirm_parameters": meta.get("confirm_parameters", []),
        "important_optional_parameters": meta.get("important_optional_parameters", []),
        "confirmation_guidance": "Confirm input compatibility, output paths and command parameters before execution." if command else reason,
        "notes": notes,
    }
