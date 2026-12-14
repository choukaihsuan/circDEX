"""report_cache.py — L3 whole-analysis result cache (committee item 4).

Purpose
-------
When a user submits an accession for analysis, decide whether an identical
analysis has already produced a report, so the UI can offer the existing
report instead of recomputing, and warn when the same accession was analysed
with *different* parameters.

Correctness principle (read before changing the fingerprint)
-----------------------------------------------------------
A cache HIT makes the UI serve an existing report. If the fingerprint omitted
a parameter that changes results, a user who changed that parameter would be
shown a STALE, WRONG report. That must never happen. Therefore the fingerprint
is CONSERVATIVE: it includes the accession, the sample table (ids, conditions,
pairing; for local FASTQ also each file's path, size and mtime), every
result-affecting config value, and the sha256 of the pipeline program files and
of the CIRIquant config. It excludes only
  * identity / path fields (project id, dirs, study title, notification address)
    -- metadata/groups paths are dropped, but the CONTENT of those tables is in, and
  * pure resource knobs that do not change the circRNA result set (threads).
Anything uncertain stays IN the fingerprint. The design deliberately errs toward
cache MISSES: a false miss merely recomputes; a false hit is a correctness bug.

The cache is advisory. The pipeline itself is still the source of truth; this
module never decides to skip computation on its own — it only reports what it
knows so a route (or a human) can choose.

Index format ({data_root}/report_cache.json), written atomically:
  {"schema": 1,
   "entries": {"<ACCESSION>": [{"fingerprint","report_rel","report_abs",
                                "report_sha256","job_id",
                                "pipeline_version","created_at","params_summary"}]}}

Every project writes to the same results_dir/report.html, so a later run
overwrites it. An entry therefore counts only while the file on disk still has
the sha256 recorded with it.
"""
from __future__ import annotations

import copy
import csv
import hashlib
import json
import os
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List, Optional

SCHEMA = 1

# Config keys that are identity / path / resource, NOT result-defining. Stripped
# before fingerprinting. Everything else in the config is kept (conservative).
_TOP_LEVEL_EXCLUDE = {
    "project_id", "study_title",
    "study_title_source",            # where the (cosmetic) title came from, e.g.
                                     # "bioproject_desc" when auto-fetched; like
                                     # study_title it is report-heading metadata and
                                     # does not change the circRNA set. Must be
                                     # stripped too, or an auto-fetched title (which
                                     # sets this on the stored config but not on the
                                     # submit-time probe) makes "identical" never match.
    "raw_dir", "trimmed_dir", "results_dir",
    "metadata", "groups", "data_root",
    "notify",                        # who gets the e-mail
    "threads",                       # resource knob; does not change the circRNA set
}
# Nested keys to drop (dotted path from the config root).
_NESTED_EXCLUDE = {
    ("tools", "dcc", "threads"),     # resource knob
}

# Pipeline program files whose content defines the result. A change to any of
# them invalidates the cache (same policy as run_params.canonical_key). Paths are
# repo-relative; missing ones are skipped (so this list may name optional files).
_DEFAULT_PROGRAM_FILES = [
    "workflow/Snakefile",
    "workflow/rules/circrna.smk",
    "workflow/rules/de.smk",
    "workflow/rules/qc.smk",
    "workflow/rules/download.smk",
    "scripts/consensus_filter.py",
    "scripts/merge_counts.py",
    "scripts/rank_biomarkers.py",
    "scripts/predict_interactions.py",
    "scripts/assign_isoforms.py",
    "scripts/annotate_circbase.py",
    "scripts/analysis.R",
    "scripts/loo_stability.R",
    "scripts/isoform_switching.R",
    "scripts/generate_report.py",
    "scripts/utils.py",
    "scripts/agent.py",
    "scripts/prepare_metadata.py",
    "scripts/download_geo.py",
]


def _normalise(v: Any) -> Any:
    """Order-independent, float-stable normalisation so logically-equal configs
    hash identically (dict order and 1.0 vs 1.00 must not matter)."""
    if isinstance(v, bool):
        return v
    if isinstance(v, float):
        return float(f"{v:.12g}")
    if isinstance(v, dict):
        return {str(k): _normalise(v[k]) for k in sorted(v, key=str)}
    if isinstance(v, (list, tuple)):
        # lists whose order is semantically irrelevant (e.g. selected tools) are
        # sorted; order-significant lists do not occur in the result-defining config.
        try:
            return sorted((_normalise(x) for x in v), key=lambda e: json.dumps(e, sort_keys=True))
        except TypeError:
            return [_normalise(x) for x in v]
    return v


def _strip(cfg: Dict) -> Dict:
    c = copy.deepcopy(cfg)
    for k in _TOP_LEVEL_EXCLUDE:
        c.pop(k, None)
    for path in _NESTED_EXCLUDE:
        d = c
        ok = True
        for k in path[:-1]:
            if isinstance(d, dict) and k in d:
                d = d[k]
            else:
                ok = False
                break
        if ok and isinstance(d, dict):
            d.pop(path[-1], None)
    return c


def program_files_digest(repo_root: os.PathLike | str,
                         program_files: Optional[List[str]] = None) -> List[Dict[str, str]]:
    """sha256 of each existing program file, sorted by repo-relative path."""
    root = Path(repo_root)
    out = []
    for rel in (program_files or _DEFAULT_PROGRAM_FILES):
        p = root / rel
        if p.is_file():
            out.append({"path": rel.replace(os.sep, "/"),
                        "sha256": hashlib.sha256(p.read_bytes()).hexdigest()})
    return sorted(out, key=lambda d: d["path"])


def file_identity(path: os.PathLike | str) -> str:
    """Cheap identity of a local FASTQ: resolved path, size and mtime."""
    p = os.path.realpath(path)
    try:
        st = os.stat(p)
    except OSError:
        return f"{p}:missing"
    return f"{p}:{st.st_size}:{st.st_mtime_ns}"


def samples_from_project(repo_root: os.PathLike | str, cfg: Dict) -> Optional[List[Dict[str, str]]]:
    """Sample table of a project as it is on disk (groups CSV, plus the paired
    flag from library_info and the identity of any symlinked local FASTQ).
    None when it cannot be read -- the caller must then treat it as unknown."""
    def read(rel):
        with open(Path(repo_root) / rel, newline="", encoding="utf-8-sig") as f:
            return list(csv.DictReader(f))
    try:
        groups = read(cfg["groups"])
        paired = {r.get("srr_id"): r.get("paired") for r in read(cfg["metadata"])}
    except (OSError, KeyError, ValueError):
        return None
    out = []
    for r in groups:
        row = {k: str(v).strip() for k, v in r.items() if k and v not in (None, "")}
        sid = row.get("srr_id", "")
        row["paired"] = str(paired.get(sid) or "true").strip().lower()
        for n in ("1", "2"):
            link = Path(str(cfg.get("raw_dir", ""))) / f"{sid}_{n}.fastq.gz"
            if link.is_symlink():
                row[f"fastq_{n}"] = file_identity(link)
        out.append(row)
    return out or None


def _sha256_file(path: Path) -> Optional[str]:
    try:
        h = hashlib.sha256()
        with open(path, "rb") as f:
            for chunk in iter(lambda: f.read(1 << 20), b""):
                h.update(chunk)
        return h.hexdigest()
    except OSError:
        return None


def code_version(repo_root: os.PathLike | str) -> str:
    """Short label for the pipeline code in use (the server checkout's git HEAD
    does not track deployments, so hash the program files instead)."""
    blob = json.dumps(program_files_digest(repo_root), sort_keys=True)
    return "code-" + hashlib.sha256(blob.encode("utf-8")).hexdigest()[:12]


def fingerprint(cfg: Dict, accession: str, repo_root: os.PathLike | str,
                samples: List[Dict[str, str]],
                program_files: Optional[List[str]] = None) -> str:
    """Conservative result fingerprint: accession + sample table + result-defining
    config + program-file sha256. Identical analyses hash identically; any result-
    affecting change (params or pipeline code) changes the hash."""
    key = {
        "accession": str(accession).strip().upper(),
        "config": _normalise(_strip(cfg)),
        "samples": _normalise(samples),
        "ciriquant_config_sha256": _sha256_file(
            Path(repo_root) / str(cfg.get("ciriquant_config") or "config/ciriquant.yaml")),
        "program_files": program_files_digest(repo_root, program_files),
    }
    blob = json.dumps(key, sort_keys=True, separators=(",", ":"), ensure_ascii=False)
    return hashlib.sha256(blob.encode("utf-8")).hexdigest()


def params_summary(cfg: Dict) -> Dict[str, Any]:
    """Small human-readable subset for display on the 'already analysed' notice."""
    cons = cfg.get("consensus", {}) or {}
    de = cfg.get("de", {}) or {}
    return {
        "tools": cons.get("tools"),
        "min_tools": cons.get("min_tools"),
        "slop": cons.get("slop"),
        "min_bsj_reads": cons.get("min_bsj_reads"),
        "de_method": de.get("method"),
        "fdr_cutoff": de.get("fdr_cutoff"),
        "log2fc_cutoff": de.get("log2fc_cutoff"),
        "de_sig_by": de.get("de_sig_by"),
    }


# ----------------------------------------------------------------------------
# Index persistence ({data_root}/report_cache.json)
# ----------------------------------------------------------------------------

def _index_path(data_root: os.PathLike | str) -> Path:
    return Path(data_root) / "report_cache.json"


def load_index(data_root: os.PathLike | str) -> Dict:
    p = _index_path(data_root)
    if not p.exists():
        return {"schema": SCHEMA, "entries": {}}
    try:
        doc = json.loads(p.read_text(encoding="utf-8"))
        if not isinstance(doc, dict) or "entries" not in doc:
            return {"schema": SCHEMA, "entries": {}}
        return doc
    except (OSError, ValueError):
        # A corrupt index must not take the service down; treat as empty.
        return {"schema": SCHEMA, "entries": {}}


def _save_index(data_root: os.PathLike | str, doc: Dict) -> None:
    p = _index_path(data_root)
    p.parent.mkdir(parents=True, exist_ok=True)
    tmp = p.with_name(f".{p.name}.{os.getpid()}.tmp")
    tmp.write_text(json.dumps(doc, ensure_ascii=False, indent=2), encoding="utf-8")
    os.replace(tmp, p)


def _report_intact(data_root, e: Dict) -> bool:
    """True only if the recorded report file exists AND is byte-for-byte the one recorded."""
    want = e.get("report_sha256")
    if not want:
        return False
    for p in (e.get("report_abs"),
              str(Path(data_root) / e["report_rel"]) if e.get("report_rel") else None):
        if p and Path(p).is_file():
            return _sha256_file(Path(p)) == want
    return False


def lookup(data_root: os.PathLike | str, accession: str, fp: str) -> Optional[Dict]:
    """Return the cached entry for this exact (accession, fingerprint) whose
    report is still on disk unchanged, else None."""
    acc = str(accession).strip().upper()
    for e in load_index(data_root).get("entries", {}).get(acc, []):
        if e.get("fingerprint") == fp and _report_intact(data_root, e):
            return e
    return None


def list_for_accession(data_root: os.PathLike | str, accession: str) -> List[Dict]:
    """All recorded entries for an accession whose report is intact (newest first)."""
    acc = str(accession).strip().upper()
    out = [e for e in load_index(data_root).get("entries", {}).get(acc, [])
           if _report_intact(data_root, e)]
    return sorted(out, key=lambda e: e.get("created_at", ""), reverse=True)


def record(data_root: os.PathLike | str, accession: str, fp: str, report_path: os.PathLike | str,
           pipeline_version: Optional[str] = None, summary: Optional[Dict] = None,
           job_id: Optional[str] = None) -> None:
    """Record (or refresh) a completed analysis. Call AFTER report.html exists.
    Replaces prior entries with the same fingerprint or the same report file."""
    acc = str(accession).strip().upper()
    rp = Path(report_path)
    try:
        rel = str(rp.relative_to(data_root)).replace(os.sep, "/")
    except ValueError:
        rel = None
    entry = {
        "fingerprint": fp,
        "report_rel": rel,
        "report_abs": str(rp),
        "report_sha256": _sha256_file(rp),
        "job_id": job_id,
        "pipeline_version": pipeline_version,
        "created_at": datetime.now(timezone.utc).astimezone().isoformat(timespec="seconds"),
        "params_summary": summary or {},
    }
    doc = load_index(data_root)
    entries = doc.setdefault("entries", {}).setdefault(acc, [])
    entries[:] = [e for e in entries
                  if e.get("fingerprint") != fp and e.get("report_abs") != str(rp)]
    entries.append(entry)
    _save_index(data_root, doc)
