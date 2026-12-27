"""The controller can be exercised with a local inbox and a fake Slurm receipt."""

import json
import subprocess
import os
import shlex
from types import SimpleNamespace
from unittest.mock import Mock

import numpy as np
import pytest

from spimprep_core import cli, watch
from spimprep_core.testing import write_blaze_dataset

pytestmark = pytest.mark.skipif(os.name != "posix", reason="watch requires flock")


@pytest.fixture
def inbox(tmp_path, monkeypatch):
    src = tmp_path / "inbox" / "Mouse 01"
    positions = {("00", "00"): (0, 0), ("00", "01"): (12, 0)}
    tiles = {key: np.ones((2, 4, 16, 16), np.uint16) for key in positions}
    write_blaze_dataset(src, tiles, positions, (2, 1, 1))
    (tmp_path / "output").mkdir()
    settings = tmp_path / "watch.yaml"
    settings.write_text(
        "inbox: inbox\noutput: output\nscratch: scratch\nchannels: [Abeta, PI]\n"
        "backend: slurm\nsbatch: [--cpus-per-task=2]\nmarker: READY\n"
    )
    sbatch = Mock(return_value=SimpleNamespace(stdout="123;cluster\n"))
    shell = SimpleNamespace(run=sbatch, SubprocessError=subprocess.SubprocessError)
    monkeypatch.setattr(watch, "subprocess", shell)
    status = tmp_path / "output" / ".spimprep" / src.name / "status.json"

    def poll(*args):
        return cli.main(["watch", str(settings), "--once", *args])

    return src, poll, status, sbatch


def test_marker_still_requires_complete_stacks_and_submits_once(inbox):
    src, poll, status, sbatch = inbox
    assert poll() == 0
    sbatch.assert_not_called()
    last = sorted(src.glob("*.ome.tif"))[-1]
    data = last.read_bytes()
    last.unlink()
    (src / "READY").touch()
    assert poll() == 0
    assert json.loads(status.read_text())["missing_files"] == [last.name]
    last.write_bytes(data[: len(data) // 2])
    assert poll() == 0
    waiting = json.loads(status.read_text())
    assert waiting["status"] == "waiting" and last.name in waiting["detail"]
    sbatch.assert_not_called()

    last.write_bytes(data)
    assert poll() == 0
    sbatch.assert_called_once()
    state = json.loads(status.read_text())
    assert state["status"] == "queued" and state["job_id"] == "123"
    (command,) = sbatch.call_args.args
    assert command[0] == "sbatch" and "--cpus-per-task=2" in command
    script = sbatch.call_args.kwargs["input"]
    assert shlex.split(script)[-3:] == ["--job", src.name, state["token"]]
    sbatch.return_value = SimpleNamespace(stdout="123|PENDING\n")
    assert poll() == 0
    assert sbatch.call_args.args[0][0] == "sacct"
    assert json.loads(status.read_text()) == state


def test_stability_clock_restarts_on_equal_size_replacement(inbox, monkeypatch):
    src, poll, _, sbatch = inbox
    settings = src.parent.parent / "watch.yaml"
    settings.write_text(settings.read_text().replace("marker: READY", "stable_seconds: 10"))
    clock = Mock(return_value=100)
    monkeypatch.setattr(watch, "time", SimpleNamespace(time=clock))
    assert poll() == 0
    clock.return_value = 109
    tile = next(src.glob("*.ome.tif"))
    os.utime(tile, (109, 109))
    assert poll() == 0
    clock.return_value = 111
    assert poll() == 0
    sbatch.assert_not_called()
    clock.return_value = 120
    assert poll() == 0
    sbatch.assert_called_once()


def test_changed_input_after_submission_reports_failure(inbox):
    src, poll, status, sbatch = inbox
    (src / "READY").touch()
    assert poll() == 0
    token = json.loads(status.read_text())["token"]
    next(src.glob("*.ome.tif")).unlink()
    assert poll("--job", src.name, token) == 1
    assert json.loads(status.read_text())["status"] == "failed"
    assert "failed" in json.loads((status.parent / "notification.json").read_text())["text"]
    assert poll() == 0
    sbatch.assert_called_once()


def test_retry_checks_slurm_before_replacing_job(inbox):
    src, poll, status, sbatch = inbox
    (src / "READY").touch()
    assert poll() == 0
    pending = json.loads(status.read_text())
    sbatch.side_effect = [
        SimpleNamespace(stdout="123|PENDING\n"),
        SimpleNamespace(stdout="123|CANCELLED by 42\n"),
        SimpleNamespace(stdout="456\n"),
    ]
    assert poll("--retry", src.name) == 0
    assert json.loads(status.read_text()) == pending
    assert poll() == 0
    assert json.loads(status.read_text())["status"] == "failed"
    assert poll("--retry", src.name) == 0
    assert [call.args[0][0] for call in sbatch.call_args_list] == [
        "sbatch", "sacct", "sacct", "sbatch"
    ]
    assert poll("--job", src.name, pending["token"]) == 1
    assert json.loads(status.read_text())["job_id"] == "456"


def test_missing_whole_channel(inbox):
    src, poll, status, sbatch = inbox
    (src / "READY").touch()
    missing = sorted(src.glob("*C01.ome.tif"))
    for p in missing:
        p.unlink()
    assert poll() == 0
    assert len(missing) == 2
    assert json.loads(status.read_text())["missing_files"] == [p.name for p in missing]
    sbatch.assert_not_called()


def test_worker_checks_disk_before_stitching(inbox, monkeypatch):
    from spimprep_core import pipeline

    src, poll, status, _ = inbox
    (src / "READY").touch()
    assert poll() == 0
    token = json.loads(status.read_text())["token"]
    run = Mock()
    monkeypatch.setattr(pipeline, "run_all", run)
    monkeypatch.setattr(watch.shutil, "disk_usage", lambda _: SimpleNamespace(free=0))
    assert poll("--job", src.name, token) == 1
    state = json.loads(status.read_text())
    assert state["status"] == "failed" and "free" in state["detail"]
    run.assert_not_called()


@pytest.mark.parametrize("succeeds", [True, False])
def test_interrupted_copy_is_private_and_retries_are_bounded(tmp_path, monkeypatch, succeeds):
    src, product, folder, dest = (tmp_path / x for x in ("in", "result", "state", "out"))
    for p in (src, product, folder):
        p.mkdir()
    state = {"input": watch.snapshot(src)[0], "qc": "pass"}
    stage = folder / "publishing"
    attempts = []

    def copy(command, check):
        assert not dest.exists() and not (stage / "COMPLETE").exists()
        attempts.append(command)
        (stage / "QC.html").write_text("report")
        if len(attempts) == 1 or not succeeds:
            raise subprocess.CalledProcessError(23, command)
        (stage / "image.ims").write_text("image")

    monkeypatch.setattr(watch, "COPY_DELAYS", (0,))
    monkeypatch.setattr(subprocess, "run", copy)
    if succeeds:
        watch.publish(product, folder, dest, state, src)
        assert json.loads((dest / "COMPLETE").read_text())["copy_attempts"] == 2
        assert (dest / "image.ims").is_file() and (dest / "QC.html").is_file()
        with pytest.raises(FileExistsError):
            watch.publish(product, folder, dest, state, src)
    else:
        with pytest.raises(subprocess.CalledProcessError):
            watch.publish(product, folder, dest, state, src)
        assert not dest.exists() and not (stage / "COMPLETE").exists()
    assert len(attempts) == 2


def test_accounting_outage_never_submits_twice(inbox):
    src, poll, status, shell = inbox
    (src / "READY").touch()
    assert poll() == 0
    queued = status.read_bytes()
    shell.side_effect = FileNotFoundError("sacct")
    assert poll("--retry", src.name) == 0
    assert status.read_bytes() == queued
    assert [c.args[0][0] for c in shell.call_args_list] == ["sbatch", "sacct"]


def test_recover_after_rename_before_status_update(inbox):
    src, poll, status, sbatch = inbox
    out = status.parents[2] / src.name
    out.mkdir()
    (out / "COMPLETE").write_text(json.dumps({"job_id": "123", "qc": "pass"}))
    assert poll() == 0
    assert json.loads(status.read_text())["status"] == "done"
    notification = status.parent / "notification.json"
    assert "QC.html" in notification.read_text()
    notification.unlink()
    assert poll() == 0
    assert not notification.exists()
    sbatch.assert_not_called()


def test_resume_keeps_earlier_files_without_in_memory_registration(inbox, tmp_path, make_cfg, monkeypatch):
    """A restarted worker has the import on disk but no precomputed pairs."""
    from spimprep_core import pipeline

    src, _, _, _ = inbox
    cfg = make_cfg(**{"import.overlap": True})
    work = tmp_path / "work"
    work.mkdir()
    watch.validate(src, cfg["import"]["channels"]).save(work)
    os.utime(work / "layout.json", (1, 1))
    completed = {"import": 9.5, "flatfield": 1.5}
    register = Mock()
    monkeypatch.setattr(pipeline, "run_import_overlapped", Mock(side_effect=AssertionError))
    monkeypatch.setattr(pipeline, "run_flatfield", Mock(side_effect=AssertionError))
    monkeypatch.setattr(pipeline, "run_register", register)
    monkeypatch.setattr(pipeline, "run_fuse", Mock())
    monkeypatch.setattr(pipeline, "run_qc", Mock())
    times = pipeline.run_all(src, tmp_path / "image", cfg, work=work, completed=completed)
    register.assert_called_once_with(work, cfg, pre=None)
    assert times["import"] == 9.5
    assert (tmp_path / "image_spimprep/layout.json").read_bytes() == (work / "layout.json").read_bytes()
