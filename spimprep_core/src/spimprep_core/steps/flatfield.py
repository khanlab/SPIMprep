"""BaSiC flatfield correction (BaSiCPy >= 2, PyTorch backend).

fit:   one model per channel, from a random sample of z-planes over all tiles,
       block-averaged before fitting (NaN padding, so tile widths that are not a
       multiple of the factor do not get a dark edge).
apply: corrected = (raw - darkfield) / flatfield, clipped to uint16, written in
       3D chunks (the fusion input).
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

from .. import parallel
from ..config import n_workers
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


def _load_plane(t: int, z: int) -> np.ndarray:
    from skimage.measure import block_reduce

    if _W["arr"] is None:
        _W["arr"] = zarr.open_array(_W["path"], mode="r")
    im = _W["arr"][t, _W["channel"], z].astype(np.float32)
    f = _W["prefactor"]
    return block_reduce(im, (f, f), np.nanmean, cval=np.nan)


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


def fit_channel(zarr_path, channel: int, out_dir, cfg: dict) -> dict:
    """Fit a BaSiC model for one channel; saves it to out_dir. Returns fit info."""
    from basicpy import BaSiC

    fcfg = cfg["flatfield"]
    arr = zarr.open_array(str(zarr_path), mode="r")
    n_tiles, _, n_z, n_y, n_x = arr.shape
    max_n = int(fcfg.get("max_n_images", 5000))
    prefactor = int(fcfg.get("downsample", 4))
    device = resolve_device(fcfg.get("device", "auto"))

    rng = np.random.default_rng(0)
    idx = [(t, z) for t in range(n_tiles) for z in range(n_z)]
    if len(idx) > max_n:
        sel = rng.choice(len(idx), size=max_n, replace=False)
        idx = [idx[i] for i in sorted(sel)]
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

    opts = dict(fcfg.get("fitting_opts") or {})
    if opts.get("working_size") == "tile":
        opts["working_size"] = list(images.shape[1:])
    if (
        opts.get("get_darkfield")
        and opts.get("fitting_mode", "approximate") == "approximate"
    ):
        # BaSiCPy 2.0 #175: otherwise the fit stops early with a NaN flatfield
        opts["max_iterations"] = max(
            int(opts.get("max_iterations", 500)), images.shape[0] + 1000
        )
    log.info("fitting BaSiC (channel %d) on %s, options %s", channel, device, opts)
    t0 = time.time()
    with _gpu_lock(device == "cuda"):
        basic = BaSiC(device=device, **opts)
        basic.fit(images)
        if not np.all(np.isfinite(basic.flatfield)) and opts.get("get_darkfield"):
            log.warning("non-finite flatfield, refitting without darkfield")
            opts["get_darkfield"] = False
            basic = BaSiC(device=device, **opts)
            basic.fit(images)
        if device == "cuda":
            import torch

            torch.cuda.empty_cache()
    if not np.all(np.isfinite(basic.flatfield)):
        raise RuntimeError("BaSiC fit produced a non-finite flatfield")
    fit_time = time.time() - t0
    log.info("BaSiC fit done in %.1fs", fit_time)

    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    basic.save_model(str(out_dir), overwrite=True)
    info = {
        "channel": channel,
        "device": device,
        "fit_time_s": fit_time,
        "n_images": int(images.shape[0]),
        "fit_image_shape": list(images.shape[1:]),
        "full_image_shape": [int(n_y), int(n_x)],
        "prefactor": prefactor,
        "basic_options": opts,
        "darkfield_fitted": bool(opts.get("get_darkfield")),
    }
    (out_dir / "fit_info.json").write_text(json.dumps(info, indent=2))
    return info


def fit(work, cfg: dict) -> list:
    work = Path(work)
    arr = zarr.open_array(str(work / "raw.zarr"), mode="r")
    return [
        fit_channel(work / "raw.zarr", c, model_dir(work, c), cfg)
        for c in range(arr.shape[1])
    ]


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
            zarr.open_array(_W["src"], mode="r"),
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


def apply(work, cfg: dict) -> str:
    work = Path(work)
    src_path = str(work / "raw.zarr")
    dst_path = str(work / FLATCORR_ZARR)
    src = zarr.open_array(src_path, mode="r")
    n_tiles, n_chans, n_z, n_y, n_x = src.shape
    out_chunks = [int(v) for v in cfg["flatfield"].get("out_chunks", [256, 256, 256])]
    flats, darks = load_profiles(
        [model_dir(work, c) for c in range(n_chans)], (n_y, n_x)
    )
    create_array(dst_path, src.shape, [1, 1] + out_chunks)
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
    )
    dt = time.time() - t0
    log.info("corrected %.2f GB in %.1fs", sum(nbytes) / 1e9, dt)
    return dst_path


def fusion_input(work, cfg: dict) -> str:
    """Path of the tile zarr used for registration and fusion."""
    work = Path(work)
    if cfg["flatfield"].get("enabled", True) and (work / FLATCORR_ZARR).exists():
        return str(work / FLATCORR_ZARR)
    return str(work / "raw.zarr")
