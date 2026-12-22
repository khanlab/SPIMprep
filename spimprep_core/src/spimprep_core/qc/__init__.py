"""Stitching QC: automatic pass/flag checks (WORK/qc/summary.json), image-quality
measurements (WORK/qc/imagequality.json, reported only) and a self-contained
HTML report. ``spimprep qc WORK [REPORT]``; ``spimprep run``
runs it at the end (qc.enabled, qc.report)."""

from __future__ import annotations

import logging
from pathlib import Path

from . import imagequality
from .checks import SUMMARY_JSON, evaluate, write_summary
from .data import WorkQC

log = logging.getLogger("spimprep")

DEFAULT_REPORT = "qc/report.html"

__all__ = ["run", "evaluate", "WorkQC", "SUMMARY_JSON", "DEFAULT_REPORT"]


def run(work, report=None, cfg: dict | None = None, fused=None, title=None) -> dict:
    """Checks -> WORK/qc/summary.json; report: HTML path (None: WORK/qc/report.html,
    False: no report). Returns the summary (with "report" when written)."""
    from .. import config as config_mod

    work = Path(work)
    cfg = cfg if cfg is not None else config_mod.load(work=work)
    try:
        imagequality.run(work, cfg)
    except Exception as e:  # noqa: BLE001 (must not lose the checks and report)
        log.warning("image quality could not be measured: %s", e, exc_info=True)
    q = WorkQC(work, fused=fused)
    summary = evaluate(q, cfg)
    if report is not False:
        from .report import build

        path = Path(report) if report else work / DEFAULT_REPORT
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(build(q, summary, cfg, title=title), encoding="utf-8")
        summary["report"] = str(path.resolve())
        log.info("qc report: %s", path)
    p = write_summary(summary, work)
    for c in summary["checks"]:
        if c["status"] == "flag":
            log.warning("qc flag: %s: %s", c["title"], c["message"])
    log.info("qc %s (%d flagged): %s", summary["status"], summary["n_flags"], p)
    return summary
