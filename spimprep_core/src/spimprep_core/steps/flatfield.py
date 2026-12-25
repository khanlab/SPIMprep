"""BaSiC flatfield correction (BaSiCPy >= 2, PyTorch backend).

fit:   one model per channel, from a random sample of z-planes over all tiles,
       block-averaged before fitting (NaN padding, so tile widths that are not a
       multiple of the factor do not get a dark edge).
apply: corrected = (raw - darkfield) / flatfield, clipped to uint16. By default
       applied on read by every later step (see spimprep_core.tiles); with
       flatfield.write_corrected, written to flatcorr.zarr in 3D chunks instead.
"""

from __future__ import annotations

import contextlib
import json
import logging
import os
import tempfile
import time
from pathlib import Path

import numpy as np
import zarr

from .. import events
from .. import parallel
from ..config import n_workers
from ..tiles import open_raw, raw_path
from ..zarr_utils import create_array

log = logging.getLogger("spimprep")

FLATFIELD_DIR = "flatfield"
FLATCORR_ZARR = "flatcorr.zarr"


def model_dir(work, channel: int) -> Path:
    return Path(work) / FLATFIELD_DIR / f"channel-{channel:02d}"


def resolve_device(device: str = "auto") -> str:
    import torch

    if device in (None, "auto"):
        if torch.cuda.is_available():
            return "cuda"
        return "cpu"
    if device == "cuda" and not torch.cuda.is_available():
        log.warning("CUDA requested but not available, fitting BaSiC on cpu")
        return "cpu"
    return device


# ---------------------------------------------------------------------------
# fit
# ---------------------------------------------------------------------------

_W: dict = {}


def _init_load(zarr_path, channel, prefactor):
    _W.update(path=zarr_path, channel=channel, prefactor=prefactor, arr=None)


def reduce_plane(plane, prefactor: int) -> np.ndarray:
    """A sampled plane as fitted: float32, block-averaged by prefactor (NaN
    padding at the edges)."""
    from skimage.measure import block_reduce

    im = np.asarray(plane).astype(np.float32)
    return block_reduce(im, (prefactor, prefactor), np.nanmean, cval=np.nan)


def _load_plane(t: int, z: int) -> np.ndarray:
    if _W["arr"] is None:
        _W["arr"] = open_raw(_W["path"])
    return reduce_plane(_W["arr"][t, _W["channel"], z], _W["prefactor"])


@contextlib.contextmanager
def _gpu_lock(active: bool):
    """Machine-local lock so concurrent BaSiC fits on one GPU take turns (each
    needs ~20 GB at tile working size). No-op on CPU and where fcntl is missing
    (Windows)."""
    try:
        import fcntl
    except ImportError:
        active = False
    if not active:
        yield
        return
    dev = os.environ.get("CUDA_VISIBLE_DEVICES", "0").split(",")[0]
    path = os.path.join(tempfile.gettempdir(), f"spimprep_basic_gpu{dev}.lock")
    with open(path, "w") as fp:
        fcntl.flock(fp, fcntl.LOCK_EX)
        try:
            yield
        finally:
            fcntl.flock(fp, fcntl.LOCK_UN)


def sample_index(n_tiles: int, n_z: int, max_n: int) -> list:
    """The (tile, z) planes sampled for the fit (the same for every channel):
    all of them, or max_n chosen at random (seed 0), in (tile, z) order."""
    rng = np.random.default_rng(0)
    idx = [(t, z) for t in range(n_tiles) for z in range(n_z)]
    if len(idx) > max_n:
        sel = rng.choice(len(idx), size=max_n, replace=False)
        idx = [idx[i] for i in sorted(sel)]
    return idx


def sample_channel(zarr_path, channel: int, cfg: dict) -> np.ndarray:
    """Random sample of block-averaged z-planes of one channel (over all tiles)."""
    fcfg = cfg["flatfield"]
    arr = open_raw(zarr_path)
    n_tiles, _, n_z, _, _ = arr.shape
    max_n = int(fcfg.get("max_n_images", 5000))
    prefactor = int(fcfg.get("downsample", 4))
    idx = sample_index(n_tiles, n_z, max_n)
    t0 = time.time()
    images = np.stack(
        parallel.run_tasks(
            _load_plane,
            idx,
            n_workers(cfg),
            initializer=_init_load,
            initargs=(str(zarr_path), channel, prefactor),
            label=f"flatfield sample c{channel}",
            n_reports=4,
        )
    )
    log.info("loaded %s sample in %.1fs", images.shape, time.time() - t0)
    return images


def fit_options(fcfg: dict, sample_shape) -> dict:
    opts = dict(fcfg.get("fitting_opts") or {})
    if opts.get("working_size") == "tile":
        opts["working_size"] = list(sample_shape[1:])
    if (
        opts.get("get_darkfield")
        and opts.get("fitting_mode", "approximate") == "approximate"
    ):
        # BaSiCPy 2.0 #175: otherwise the fit stops early with a NaN flatfield
        opts["max_iterations"] = max(
            int(opts.get("max_iterations", 500)), sample_shape[0] + 1000
        )
    return opts


def fit_basic(sample_path, out_dir, device: str, opts: dict) -> dict:
    """Fit BaSiC on a saved sample (.npy) and save the model to out_dir.

    Module-level so it can run in a spawned process: initialising CUDA (even
    torch.cuda.is_available()) in the main process would break the fork-based
    pools that come later, e.g. cupy fusion workers in `spimprep run`.
    """
    from basicpy import BaSiC

    images = np.load(sample_path)
    device = resolve_device(device)
    opts = dict(opts)
    t0 = time.time()
    with _gpu_lock(device == "cuda"):
        basic = BaSiC(device=device, **opts)
        basic.fit(images)
        refit = False
        if not np.all(np.isfinite(basic.flatfield)) and opts.get("get_darkfield"):
            refit = True
            opts["get_darkfield"] = False
            basic = BaSiC(device=device, **opts)
            basic.fit(images)
        if device == "cuda":
            import torch

            torch.cuda.empty_cache()
    if not np.all(np.isfinite(basic.flatfield)):
        raise RuntimeError("BaSiC fit produced a non-finite flatfield")
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    basic.save_model(str(out_dir), overwrite=True)
    return {
        "device": device,
        "fit_time_s": time.time() - t0,
        "basic_options": opts,
        "darkfield_fitted": bool(opts.get("get_darkfield")),
        "refit_without_darkfield": refit,
    }


def fit(work, cfg: dict, samples=None) -> list:
    """Fit one BaSiC model per channel; returns the fit infos.

    Planes are sampled here (process pool), or come from samples(channel) (the
    planes of sample_index, reduced with reduce_plane, e.g. read during the
    import); the fits run one after another in a separate spawned process when
    they might use CUDA, so this process never initialises it.
    """
    work = Path(work)
    fcfg = cfg["flatfield"]
    raw = raw_path(work)
    arr = open_raw(raw)
    n_y, n_x = arr.shape[-2:]
    prefactor = int(fcfg.get("downsample", 4))
    device = fcfg.get("device", "auto") or "auto"
    jobs, metas = [], []
    n_chans = int(arr.shape[1])
    events.progress(0, n_chans, "channels", stage="sample")
    for c in range(n_chans):
        images = sample_channel(raw, c, cfg) if samples is None else samples(c)
        out_dir = model_dir(work, c)
        out_dir.mkdir(parents=True, exist_ok=True)
        sample_path = out_dir / "_sample.npy"
        np.save(sample_path, images)
        opts = fit_options(fcfg, images.shape)
        jobs.append((str(sample_path), str(out_dir), device, opts))
        metas.append((images.shape, out_dir, sample_path))
        del images
        events.progress(c + 1, n_chans, "channels", stage="sample")

    t0 = time.time()
    results = []
    events.progress(0, len(jobs), "channels", stage="fit")
    if device in ("auto", "cuda"):
        log.info("fitting BaSiC (%d channels) in a separate process", len(jobs))
        with parallel.pool(1, start_method="spawn") as ex:
            for res in ex.map(fit_basic, *zip(*jobs)):
                results.append(res)
                events.progress(len(results), len(jobs), "channels", stage="fit")
    else:
        for j in jobs:
            results.append(fit_basic(*j))
            events.progress(len(results), len(jobs), "channels", stage="fit")

    infos = []
    for c, (res, (shape, out_dir, sample_path)) in enumerate(zip(results, metas)):
        sample_path.unlink(missing_ok=True)
        if res["refit_without_darkfield"]:
            log.warning("channel %d: non-finite flatfield, refit without darkfield", c)
        log.info(
            "BaSiC channel %d on %s in %.1fs, options %s",
            c,
            res["device"],
            res["fit_time_s"],
            res["basic_options"],
        )
        info = {
            "channel": c,
            "device": res["device"],
            "fit_time_s": res["fit_time_s"],
            "n_images": int(shape[0]),
            "fit_image_shape": list(shape[1:]),
            "full_image_shape": [int(n_y), int(n_x)],
            "prefactor": prefactor,
            "basic_options": res["basic_options"],
            "darkfield_fitted": res["darkfield_fitted"],
        }
        (out_dir / "fit_info.json").write_text(json.dumps(info, indent=2))
        infos.append(info)
    log.info("BaSiC fits done in %.1fs", time.time() - t0)
    return infos


# ---------------------------------------------------------------------------
# apply
# ---------------------------------------------------------------------------


def load_profiles(model_dirs, shape_yx) -> tuple[list, list]:
    from skimage.transform import resize

    flats, darks = [], []
    for d in model_dirs:
        profiles = np.load(Path(d) / "profiles.npz")
        flat = profiles["flatfield"].astype(np.float32)
        dark = profiles["darkfield"].astype(np.float32)
        if flat.shape != tuple(shape_yx):
            flat = resize(flat, shape_yx, order=1, preserve_range=True)
            dark = resize(dark, shape_yx, order=1, preserve_range=True)
        flats.append(flat.astype(np.float32))
        darks.append(dark.astype(np.float32))
    return flats, darks


def _init_apply(src, dst, flats, darks, z_slab):
    _W.update(src=src, dst=dst, flats=flats, darks=darks, z_slab=z_slab, arrs=None)


def _apply_slab(t: int, c: int, z0: int) -> int:
    if _W["arrs"] is None:
        _W["arrs"] = (
            open_raw(_W["src"]),
            zarr.open_array(_W["dst"], mode="r+"),
        )
    src, out = _W["arrs"]
    z1 = min(z0 + _W["z_slab"], src.shape[2])
    im = src[t, c, z0:z1].astype(np.float32)
    im -= _W["darks"][c]
    im /= _W["flats"][c]
    np.clip(im, 0, 65535, out=im)
    out[t, c, z0:z1] = im.astype(np.uint16)
    return im.size * 2


def apply(work, cfg: dict) -> str | None:
    """Write flatcorr.zarr (flatfield.write_corrected); otherwise nothing to do:
    the correction is applied on read."""
    work = Path(work)
    if not write_corrected(cfg):
        if (work / FLATCORR_ZARR).exists():
            log.warning(
                "%s is not used (flatfield.write_corrected is off); "
                "the correction is applied on read",
                work / FLATCORR_ZARR,
            )
        log.info("flatfield correction is applied on read (no corrected copy)")
        return None
    src_path = str(raw_path(work))
    dst_path = str(work / FLATCORR_ZARR)
    src = open_raw(src_path)
    n_tiles, n_chans, n_z, n_y, n_x = src.shape
    out_chunks = [int(v) for v in cfg["flatfield"].get("out_chunks", [256, 256, 256])]
    flats, darks = load_profiles(
        [model_dir(work, c) for c in range(n_chans)], (n_y, n_x)
    )
    create_array(
        dst_path,
        src.shape,
        [1, 1] + out_chunks,
        compressor_spec=cfg["flatfield"].get("compressor"),
    )
    z_slab = out_chunks[0]
    tasks = [
        (t, c, z0)
        for z0 in range(0, n_z, z_slab)
        for t in range(n_tiles)
        for c in range(n_chans)
    ]
    t0 = time.time()
    nbytes = parallel.run_tasks(
        _apply_slab,
        tasks,
        n_workers(cfg),
        initializer=_init_apply,
        initargs=(src_path, dst_path, flats, darks, z_slab),
        label="flatfield apply",
        unit="tile slabs",
        stage="apply",
    )
    dt = time.time() - t0
    log.info("corrected %.2f GB in %.1fs", sum(nbytes) / 1e9, dt)
    return dst_path


def write_corrected(cfg: dict) -> bool:
    return bool(cfg["flatfield"].get("write_corrected", False))


_CHECKED: set = set()


def check_raw_sources(raw) -> None:
    """With import.mode direct (raw is WORK/raw_tiff.json), fail if a source
    TIFF is missing or changed since the import (checked once per process)."""
    from ..io.tiff_tiles import is_descriptor

    if not is_descriptor(raw) or not Path(raw).exists():
        return
    key = (str(raw), Path(raw).stat().st_mtime_ns)
    if key in _CHECKED:
        return
    bad = open_raw(raw).check_sources()
    if bad:
        more = f" (and {len(bad) - 5} more)" if len(bad) > 5 else ""
        raise RuntimeError(
            "import.mode direct reads the source TIFFs in place, but some are "
            "missing or changed since the import; import again: "
            + "; ".join(bad[:5])
            + more
        )
    _CHECKED.add(key)


def tile_source(work, cfg: dict, raw=None):
    """The tiles read by registration, gains, fusion and the QC: raw.zarr with
    the flatfield profiles applied on read, or the written flatcorr.zarr with
    flatfield.write_corrected (raw.zarr as is when flatfield correction is off
    or has not been fitted). raw: raw tiles to read instead of the imported ones."""
    from ..tiles import Correction, TileSource

    work = Path(work)
    raw = raw_path(work) if raw is None else Path(raw)
    check_raw_sources(raw)
    if not cfg["flatfield"].get("enabled", True):
        return TileSource(str(raw))
    if write_corrected(cfg):
        if (work / FLATCORR_ZARR).exists():
            return TileSource(str(work / FLATCORR_ZARR))
        log.warning("no %s in %s: reading uncorrected tiles", FLATCORR_ZARR, work)
        return TileSource(str(raw))
    arr = open_raw(raw)
    n_chans, n_y, n_x = arr.shape[1], arr.shape[3], arr.shape[4]
    dirs = [model_dir(work, c) for c in range(n_chans)]
    if not all((d / "profiles.npz").exists() for d in dirs):
        log.warning("no flatfield profiles in %s: reading uncorrected tiles", work)
        return TileSource(str(raw))
    return TileSource(str(raw), Correction.from_model_dirs(dirs, (n_y, n_x)))
