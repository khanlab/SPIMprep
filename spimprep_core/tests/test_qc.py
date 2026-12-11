"""Stitching QC: checks (qc/summary.json) and the HTML report."""

import json
import shutil

import pytest

from spimprep_core import cli, qc
from spimprep_core.config import load as load_config
from spimprep_core.qc.checks import evaluate
from spimprep_core.qc.data import WorkQC


def test_run_writes_summary_and_report(run_dirs):
    work, out, _ = run_dirs
    summary = json.loads((work / "qc" / "summary.json").read_text())
    by_id = {c["id"]: c for c in summary["checks"]}
    # every check has its input after a full run
    assert not [c for c in summary["checks"] if c["status"] == "skip"], summary
    assert summary["status"] == "pass", [
        (c["id"], c["message"]) for c in summary["checks"] if c["status"] != "pass"
    ]
    assert by_id["registration_pairs"]["details"]["n_pairs"] > 0
    assert (
        by_id["tiles_missing"]["details"]["rows"]
        * by_id["tiles_missing"]["details"]["cols"]
        == 6
    )
    report = out.with_name("out_qc.html")
    assert summary["report"] == str(report.resolve())
    html = report.read_text()
    for section in ("Checks", "Step timings", "Registration", "Seams"):
        assert f">{section}</h2>" in html, section
    assert "stage positions (no registration)" in html


def test_step_records(run_dirs):
    work, _, _ = run_dirs
    timings = json.loads((work / "qc" / "timings.json").read_text())
    for step in ("import", "flatfield fit", "register", "fuse"):
        assert timings[step]["seconds"] >= 0
    assert "flatfield apply" not in timings  # applied on read
    imp = json.loads((work / "qc" / "import.json").read_text())
    assert len(imp["tiles"]) == 6 and all(min(t["max"]) > 0 for t in imp["tiles"])
    reg = json.loads((work / "qc" / "registration.json").read_text())
    pairs = reg["pairs"]
    assert pairs and all({"a", "b", "quality", "kept"} <= set(p) for p in pairs)
    kept = [p for p in pairs if p["kept"]]
    assert kept and all(p["quality"] >= reg["quality_threshold"] for p in kept)
    assert any(p["residual_um"] is not None for p in kept)
    fs = json.loads((work / "qc" / "fusionstats.json").read_text())
    assert "ome_zarr" in fs["outputs"]


@pytest.fixture
def work_copy(run_dirs, tmp_path):
    """The run's work directory without the tile zarrs (checks only)."""
    work, _, _ = run_dirs
    dst = tmp_path / "work"
    shutil.copytree(work, dst, ignore=shutil.ignore_patterns("*.zarr"))
    return dst


def _status(work, **thresholds):
    cfg = load_config(work=work)
    cfg["qc"]["thresholds"].update(thresholds)
    s = evaluate(WorkQC(work), cfg)
    return {c["id"]: c["status"] for c in s["checks"]}, s


def test_checks_flag(work_copy):
    w = work_copy
    status, _ = _status(w)
    assert set(status.values()) == {"pass"}

    # gains: out of range and mismatch above the limits
    g = json.loads((w / "qc/tilegains.json").read_text())
    ch = next(iter(g["channels"].values()))
    ch["gain_range"] = [0.4, 1.1]
    ch["median_abs_log_ratio_after"] = 0.2
    (w / "qc/tilegains.json").write_text(json.dumps(g))
    # an empty tile
    imp = json.loads((w / "qc/import.json").read_text())
    imp["tiles"][2]["max"] = [0] * len(imp["tiles"][2]["max"])
    (w / "qc/import.json").write_text(json.dumps(imp))
    # a missing tile: drop one from the layout
    lay = json.loads((w / "layout.json").read_text())
    lay["tiles"] = lay["tiles"][:-1]
    (w / "layout.json").write_text(json.dumps(lay))
    # registration: most pairs rejected
    reg = json.loads((w / "qc/registration.json").read_text())
    for p in reg["pairs"]:
        p["kept"] = False
    reg["pairs"][0]["kept"] = True
    (w / "qc/registration.json").write_text(json.dumps(reg))

    status, s = _status(w)
    for k in (
        "gain_range",
        "overlap_mismatch",
        "tiles_empty",
        "tiles_missing",
        "registration_pairs",
    ):
        assert status[k] == "flag", (k, status)
    assert s["status"] == "flag" and s["n_flags"] == len(s["flags"]) >= 5

    # thresholds come from the config
    status, _ = _status(w, gain_range=[0.3, 2], max_missing_tiles=1)
    assert status["gain_range"] == "pass" and status["tiles_missing"] == "pass"


def test_checks_skip_missing_inputs(work_copy):
    w = work_copy
    for f in ("import.json", "tilegains.json", "registration.json"):
        (w / "qc" / f).unlink()
    (w / "affines.npz").unlink()
    status, s = _status(w)
    for k in ("tiles_empty", "gain_range", "registration_pairs", "tile_displacement"):
        assert status[k] == "skip", (k, status)
    assert s["status"] == "pass"


def test_cli_qc(work_copy, capsys):
    w = work_copy
    assert cli.main(["qc", str(w), "--no-report", "-q"]) == 0
    assert "pass" in capsys.readouterr().out
    rc = cli.main(
        [
            "qc",
            str(w),
            "--no-report",
            "--strict",
            "-q",
            "--set",
            "qc.thresholds.min_channel_score=2",
        ]
    )
    assert rc == 3
    s = json.loads((w / "qc/summary.json").read_text())
    assert s["flags"] == ["channel_score"]
    # report without the tile zarrs or fused image: still written
    report = w / "r.html"
    s = qc.run(w, report=report, fused=w / "nonexistent.ome.zarr")
    assert report.exists() and "No fused image found" in report.read_text()
