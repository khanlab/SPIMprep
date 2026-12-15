"""spimprep update: version comparison, install detection, commands, daily notice."""

import io
import json
import logging
import time

import pytest

from spimprep_core import update
from spimprep_core.update import Install, detect_install, is_newer, update_command


@pytest.mark.parametrize(
    "a,b,newer",
    [
        ("0.2.0", "0.1.0", True),
        ("0.1.0", "0.1.0", False),
        ("0.1", "0.1.0", False),
        ("0.1.10", "0.1.9", True),
        ("0.1.0", "0.1.0rc1", True),
        ("0.1.0", "0.1.1.dev3+g1234", False),
        ("0.1.1", "0.1.1.dev3+g1234", True),
        ("0.1.0.post1", "0.1.0", True),
    ],
)
def test_is_newer(a, b, newer):
    assert is_newer(a, b) is newer


RECEIPT = """[tool]
requirements = [
    {{ name = "spimprep-core", {spec}}},
    {{ name = "numpy", specifier = "==1.26.4" }},
]
python = "3.12"

[tool.options]
index = [{{ url = "https://download.pytorch.org/whl/{variant}", explicit = false }}]
"""


def test_detect_uv_tool(tmp_path, monkeypatch):
    monkeypatch.delenv("APPTAINER_CONTAINER", raising=False)
    monkeypatch.delenv("SINGULARITY_CONTAINER", raising=False)
    monkeypatch.setattr(update, "_gpu_installed", lambda: False)
    r = tmp_path / "uv-receipt.toml"
    r.write_text(RECEIPT.format(spec='specifier = "==0.1.0" ', variant="cpu"))
    inst = detect_install(tmp_path)
    assert (inst.kind, inst.pinned, inst.gpu, inst.python) == (
        "uv-tool",
        True,
        False,
        "3.12",
    )
    r.write_text(RECEIPT.format(spec="", variant="cu124"))
    inst = detect_install(tmp_path)
    assert (inst.kind, inst.pinned, inst.gpu) == ("uv-tool", False, True)


def test_detect_container(tmp_path, monkeypatch):
    monkeypatch.setenv("APPTAINER_CONTAINER", "/x.sif")
    assert detect_install(tmp_path).kind == "container"


def test_update_commands():
    assert update_command(Install("uv-tool"), "0.2.0") == [
        "uv",
        "tool",
        "upgrade",
        "spimprep-core",
    ]
    cmd = update_command(Install("uv-tool", pinned=True), "0.2.0")
    assert cmd[-1] == "spimprep-core==0.2.0"
    assert "https://download.pytorch.org/whl/cpu" in cmd
    assert any(
        "spimprep-core-v0.2.0/spimprep_core/deploy/requirements-cpu.txt" in c
        for c in cmd
    )
    gpu = update_command(
        Install("uv-tool", pinned=True, gpu=True), "0.2.0", platform="linux"
    )
    assert gpu[-1] == "spimprep-core[gpu]==0.2.0"
    assert any(c.endswith("requirements-gpu-linux.txt") for c in gpu)
    # Windows GPU: no Linux lock file; keep the CUDA torch build
    win = update_command(
        Install("uv-tool", pinned=True, gpu=True), "0.2.0", platform="win32"
    )
    assert win[-1] == "spimprep-core[gpu]==0.2.0"
    assert "https://download.pytorch.org/whl/cu124" in win
    assert win[win.index("--with") + 1] == "torch==2.6.0+cu124"
    assert not any("requirements-" in c for c in win)
    assert update_command(Install("pip"), "0.2.0")[-2:] == [
        "--upgrade",
        "spimprep-core",
    ]
    assert update_command(Install("container"), "0.2.0") is None


def _fake_pypi(monkeypatch, version):
    def urlopen(url, timeout):
        assert url == update.PYPI_URL
        return io.BytesIO(json.dumps({"info": {"version": version}}).encode())

    monkeypatch.setattr(update.urllib.request, "urlopen", urlopen)


def test_run_update(monkeypatch, tmp_path, capsys):
    monkeypatch.setenv("XDG_CACHE_HOME", str(tmp_path))
    monkeypatch.setenv("LOCALAPPDATA", str(tmp_path))
    monkeypatch.setattr(update, "__version__", "0.1.0")
    _fake_pypi(monkeypatch, "0.1.0")
    assert update.run_update() == 0
    assert "up to date" in capsys.readouterr().out
    _fake_pypi(monkeypatch, "0.2.0")
    monkeypatch.setattr(
        update, "detect_install", lambda: Install("uv-tool", pinned=True)
    )
    assert update.run_update(dry_run=True) == 0
    out = capsys.readouterr().out
    assert "0.2.0 is available" in out and "spimprep-core==0.2.0" in out
    assert update.run_update(check_only=True) == 0
    assert "Running" not in capsys.readouterr().out


def test_notice(monkeypatch, tmp_path, caplog):
    monkeypatch.setenv("XDG_CACHE_HOME", str(tmp_path))
    monkeypatch.setenv("LOCALAPPDATA", str(tmp_path))
    monkeypatch.delenv(update.NO_CHECK_ENV, raising=False)
    monkeypatch.setattr(update, "__version__", "0.1.0")
    _fake_pypi(monkeypatch, "0.3.0")
    caplog.set_level(logging.INFO, logger="spimprep")
    # no cache yet: nothing to say, but a check starts in the background
    t = update.notice()
    assert t is not None
    t.join(5)
    assert not caplog.records
    assert json.loads(update.cache_path().read_text())["latest"] == "0.3.0"
    # next time: the notice, and no new check within a day
    assert update.notice() is None
    assert "0.3.0 is available" in caplog.text
    # stale cache: checks again
    update.cache_path().write_text(
        json.dumps({"checked": time.time() - 2 * 86400, "latest": "0.3.0"})
    )
    t = update.notice()
    assert t is not None
    t.join(5)
    monkeypatch.setenv(update.NO_CHECK_ENV, "1")
    assert update.notice() is None
