"""The small files of a run, kept next to its output (<output>_spimprep/), and
re-fusing from them (``spimprep run RAW OUT --reuse FOLDER``).

The folder has the same layout as WORK, without the images:

  config.yaml, layout.json, affines.npz, tilegains.npz, flatfield/channel-NN/,
  measurementInfo.txt (if the source has one), qc/*.json

``spimprep run`` updates it after every step under the name
<output>_spimprep_incomplete, and renames it to <output>_spimprep once the run
has finished. So a run that fails or is killed leaves what it had, and never
replaces the files of an earlier finished run. ``save_run_files: false`` turns
it off.
"""

from __future__ import annotations

import json
import logging
import os
import shutil
from pathlib import Path

import numpy as np
import yaml

from . import config as config_mod
from . import provenance
from .io.blaze import read_configured_layout
from .io.measurement_info import MEASUREMENT_INFO, OME_TOLERANCE_UM
from .layout import LAYOUT_JSON, TileLayout
from .steps.flatfield import FLATFIELD_DIR, model_dir
from .steps.gains import GAINS_NPZ, GAINS_QC_JSON
from .steps.import_tiles import IMPORT_QC_JSON
from .steps.channels import CHANNEL_JSON
from .steps.register import AFFINES_NPZ

log = logging.getLogger("spimprep")

REGISTRATION_JSON = "qc/registration.json"
# everything else in WORK (tile zarrs, fused image, BaSiC samples) is left out
_PATTERNS = (
    config_mod.WORK_CONFIG,
    LAYOUT_JSON,
    AFFINES_NPZ,
    GAINS_NPZ,
    MEASUREMENT_INFO,
    f"{FLATFIELD_DIR}/channel-*/*.npz",
    f"{FLATFIELD_DIR}/channel-*/*.json",
    "qc/*.json",
)


def run_files(work) -> list:
    """The files to keep of a work directory, relative to it."""
    work = Path(work)
    return sorted(
        p.relative_to(work) for pat in _PATTERNS for p in work.glob(pat) if p.is_file()
    )


class RunFiles:
    """Saves WORK's small files next to the output during a run. Only files
    written since this object was made are saved: a work directory used before
    may hold files of another run. folder None: nothing is saved."""

    def __init__(self, work, folder, cfg: dict, *, resume=False):
        self.work = Path(work)
        self.enabled = folder is not None and bool(cfg.get("save_run_files", True))
        if folder is not None:
            self.folder = Path(folder)
            self.partial = self.folder.with_name(self.folder.name + "_incomplete")
        self._first = True
        config_mod.save(cfg, work)
        # the file system's own clock (it can differ from this computer's)
        # A resumed watch job owns a unique work directory. Keep the files
        # of the steps that finished before this process started as well.
        self._since = 0 if resume else (self.work / config_mod.WORK_CONFIG).stat().st_mtime_ns

    def _copy(self) -> None:
        if self._first and self.partial.exists():
            shutil.rmtree(self.partial)
        self._first = False
        self.partial.mkdir(parents=True, exist_ok=True)
        for rel in run_files(self.work):
            src, dst = self.work / rel, self.partial / rel
            if src.stat().st_mtime_ns < self._since:
                continue
            dst.parent.mkdir(parents=True, exist_ok=True)
            tmp = dst.with_name(dst.name + ".tmp")
            shutil.copyfile(src, tmp)
            os.replace(tmp, dst)

    def save(self) -> bool:
        """Update <output>_spimprep_incomplete. A failure to write it is
        logged, and does not stop the run."""
        if not self.enabled:
            return False
        try:
            self._copy()
        except OSError as e:
            log.warning("could not save the run's files to %s: %s", self.partial, e)
            return False
        return True

    def failed(self) -> None:
        if self.save():
            log.info("files of the failed run: %s", self.partial)

    def finish(self) -> None:
        """Save, and put the folder in place of an earlier run's."""
        if not self.save():
            return
        old = self.folder.with_name(self.folder.name + "_old")
        try:
            if self.folder.exists():
                shutil.rmtree(old, ignore_errors=True)
                os.replace(self.folder, old)
            os.replace(self.partial, self.folder)
        except OSError as e:
            log.warning("the run's files stay in %s: %s", self.partial, e)
            if old.exists() and not self.folder.exists():
                os.replace(old, self.folder)
            return
        shutil.rmtree(old, ignore_errors=True)
        log.info("run files (transforms, flatfield, gains, QC): %s", self.folder)


# ----------------------------------------------------------------------
# reuse
# ----------------------------------------------------------------------

# settings of the computer the run was made on: not taken over
_MACHINE_KEYS = (
    "workers",
    "start_method",
    "import.mode",
    "import.overlap",
    "flatfield.device",
    "fusion.n_workers",
    "imaris.n_workers",
    "imaris.n_threads",
    "imaris.staging_dir",
)
# settings of the steps that --reuse skips
_FIT_KEYS = (
    "flatfield.max_n_images",
    "flatfield.downsample",
    "flatfield.fitting_opts",
    "registration_channel",
    "overlap_scoring",
    "registration",
    "intensity_normalization",
)


def _get(cfg: dict, dotted: str):
    for k in dotted.split("."):
        cfg = cfg.get(k) if isinstance(cfg, dict) else None
    return cfg


def saved_config(folder) -> dict:
    """The settings in a saved folder, without those of the computer it was made
    on ({} if it has none)."""
    path = Path(folder) / config_mod.WORK_CONFIG
    if not path.exists():
        return {}
    cfg = yaml.safe_load(path.read_text()) or {}
    for key in _MACHINE_KEYS:
        *parents, last = key.split(".")
        d = _get(cfg, ".".join(parents)) if parents else cfg
        if isinstance(d, dict):
            d.pop(last, None)
    return cfg


class Reuse:
    """The saved files of an earlier run, checked against the raw tiles: the
    fits are reused, and only the import and fusion run again."""

    def __init__(self, folder, src_dir, cfg: dict):
        self.folder = Path(folder)
        self.cfg = cfg
        if not (self.folder / LAYOUT_JSON).exists():
            raise FileNotFoundError(
                f"{self.folder}: no {LAYOUT_JSON}; give a <output>_spimprep folder"
            )
        self.saved = TileLayout.load(self.folder)
        self._check_files()
        # tiles copied without measurementInfo.txt: use the saved copy
        self.info_dir = None
        if not (Path(src_dir) / MEASUREMENT_INFO).exists():
            if (self.folder / MEASUREMENT_INFO).exists():
                self.info_dir = self.folder
        layout = read_configured_layout(src_dir, cfg, self.info_dir)
        self._check_layout(layout)
        self._check_sizes(layout)
        self._warn_ignored()

    def _use_gains(self) -> bool:
        return bool(self.cfg["intensity_normalization"].get("enabled", True))

    def _use_flatfield(self) -> bool:
        return bool(self.cfg["flatfield"].get("enabled", True))

    def _check_files(self) -> None:
        need = [self.folder / AFFINES_NPZ]
        if self._use_gains():
            need.append(self.folder / GAINS_NPZ)
        if self._use_flatfield():
            need += [
                model_dir(self.folder, c) / "profiles.npz"
                for c in range(self.saved.n_channels)
            ]
        missing = [str(p.relative_to(self.folder)) for p in need if not p.exists()]
        if missing:
            raise FileNotFoundError(
                f"{self.folder} can't be reused, it has no {', '.join(missing)} "
                "(did that run fail, or run without this step?); run without "
                "--reuse, or turn the step off (--no-flatfield, --no-gains)"
            )

    def _check_layout(self, layout: TileLayout) -> None:
        a = [list(t.files) for t in self.saved.tiles]
        b = [list(t.files) for t in layout.tiles]
        if a != b:
            fa, fb = {f for t in a for f in t}, {f for t in b for f in t}
            diff = sorted(fa ^ fb)
            raise ValueError(
                f"{layout.source_dir} does not have the tiles {self.folder} was "
                f"made from ({len(fa)} files then, {len(fb)} now"
                + (f"; e.g. {diff[0]} is only in one of them)" if diff else ")")
            )
        if list(self.saved.shape_zyx) != list(layout.shape_zyx):
            raise ValueError(
                f"tile shape {layout.shape_zyx} in {layout.source_dir}, but "
                f"{self.saved.shape_zyx} in {self.folder}"
            )
        if not (
            np.allclose(self.saved.origins(), layout.origins())
            and np.allclose(self.saved.spacing(), layout.spacing())
        ):
            log.warning(
                "tile positions or spacing read from %s differ from the saved "
                "ones; using the saved ones, which the transforms belong to",
                layout.source_dir,
            )

    def _check_sizes(self, layout: TileLayout) -> None:
        inputs = provenance.load(self.folder).get("inputs") or {}
        then = {f["name"]: f["size"] for f in inputs.get("files") or []}
        now = provenance.input_listing(
            layout.source_dir, [f for t in layout.tiles for f in t.files]
        )
        diff = [
            f["name"]
            for f in now["files"]
            if then.get(f["name"]) not in (None, f["size"])
        ]
        if diff:
            log.warning(
                "%d source files have another size than in the saved run, e.g. %s",
                len(diff),
                diff[0],
            )

    def _warn_ignored(self) -> None:
        saved = config_mod.deep_merge(config_mod.defaults(), saved_config(self.folder))

        def fit_part(cfg, key):
            v = _get(cfg, key)
            if isinstance(v, dict):  # "enabled" also applies to the fusion
                v = {k: x for k, x in v.items() if k != "enabled"}
            return v

        changed = [k for k in _FIT_KEYS if fit_part(self.cfg, k) != fit_part(saved, k)]
        if changed:
            log.warning(
                "--reuse: the saved flatfield, transforms and gains are used, so "
                "changes to these settings have no effect: %s",
                ", ".join(changed),
            )

    # ------------------------------------------------------------------
    def load_into(self, work) -> None:
        """Put the saved fits into WORK. Call before the import."""
        work = Path(work)
        if work.exists() and work.resolve() == self.folder.resolve():
            raise ValueError(
                f"--reuse and the work directory are the same folder ({work}); "
                "use `spimprep fuse` to fuse a work directory again"
            )
        (work / "qc").mkdir(parents=True, exist_ok=True)
        shutil.rmtree(work / FLATFIELD_DIR, ignore_errors=True)
        rels = [AFFINES_NPZ, GAINS_NPZ, GAINS_QC_JSON, CHANNEL_JSON]
        rels += [REGISTRATION_JSON, MEASUREMENT_INFO]
        for rel in rels:
            (work / rel).unlink(missing_ok=True)
        rels += [r for r in run_files(self.folder) if r.parts[0] == FLATFIELD_DIR]
        skip = set() if self._use_gains() else {GAINS_NPZ, GAINS_QC_JSON}
        for rel in rels:
            if rel in skip or not (self.folder / rel).exists():
                continue
            (work / rel).parent.mkdir(parents=True, exist_ok=True)
            # not copy2: these count as written by this run (see RunFiles)
            shutil.copyfile(self.folder / rel, work / rel)
        # read now: the folder may be the one this run replaces
        doc = provenance.load(self.folder)
        doc["inputs"] = {
            k: v for k, v in (doc.get("inputs") or {}).items() if k != "files"
        }
        self._provenance = {"folder": str(self.folder.resolve()), "record": doc}

    def after_import(self, work) -> None:
        """The tile positions the saved transforms belong to, and where the
        fits came from, into WORK's layout and provenance."""
        work = Path(work)
        new = TileLayout.load(work)
        self.saved.source_dir = new.source_dir
        if self.cfg["import"].get("channels"):
            self.saved.channels = new.channels
        # where the positions used came from; runs before #137 didn't record it
        # (they used the OME ones)
        pos = dict(self.saved.extra.get("positions") or {"source": "unknown"})
        diff = float(np.abs(self.saved.origins() - new.origins()).max())
        pos["reused"] = True
        pos["max_difference_to_source_um"] = round(diff, 2)
        self.saved.extra["positions"] = pos
        if diff > OME_TOLERANCE_UM:
            log.warning(
                "the reused tile positions differ from those of the source by up to "
                "%.0f um; run without --reuse to use the source's",
                diff,
            )
        self.saved.save(work)
        qc_json = work / IMPORT_QC_JSON
        if qc_json.exists():
            doc = json.loads(qc_json.read_text())
            qc_json.write_text(json.dumps(dict(doc, positions=pos), indent=1))
        provenance.update(
            work,
            reused=json.loads(json.dumps(self._provenance)),
            tile_positions=pos,
        )
