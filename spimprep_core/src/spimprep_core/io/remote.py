"""Cloud storage (gs://, s3://, ... through fsspec) for the source tiles and the
fused output.

The steps themselves read and write local files. A remote Blaze source is
downloaded into the work folder first (WORK/source; only the files of the
selected tiles) and imported from there; a remote (or zipped) OME-Zarr output is
fused to WORK/fused.ome.zarr and then uploaded (or zipped). The protocol's
fsspec package must be installed (gcsfs for gs://, s3fs for s3://); credentials
come from the usual places (e.g. GOOGLE_APPLICATION_CREDENTIALS, AWS_PROFILE).
"""

from __future__ import annotations

import logging
import os
import re
import zipfile
from pathlib import Path

log = logging.getLogger("spimprep")

LOCAL_PROTOCOLS = ("file", "local")
STAGED_SOURCE = "source"
TRANSFER_THREADS = 16  # files downloaded / uploaded at the same time
_URL_RE = re.compile(r"^(?P<protocol>[a-zA-Z][a-zA-Z0-9+.-]*)://")


def protocol(path) -> str | None:
    m = _URL_RE.match(str(path))
    return m.group("protocol").lower() if m else None


def is_remote(path) -> bool:
    """True for URLs other than file:// and local:// (e.g. gs://, s3://)."""
    p = protocol(path)
    return p is not None and p not in LOCAL_PROTOCOLS


def local_path(path) -> str:
    """'local://a/b' or 'file:///a/b' -> the plain local path."""
    p = protocol(path)
    return str(path)[len(p) + 3 :] if p in LOCAL_PROTOCOLS else str(path)


def is_zip(path) -> bool:
    return str(path).lower().endswith(".zip")


def _fs(url: str):
    import fsspec

    fs, root = fsspec.core.url_to_fs(url)
    return fs, root


def stage_source(url: str, work, cfg: dict) -> Path:
    """Download the Blaze z-stacks of a remote acquisition (only the selected
    tiles), and its measurementInfo.txt if any, to WORK/source; returns that
    folder. Files already there with the same size are kept, so an interrupted
    download resumes."""
    from .blaze import MEASUREMENT_INFO, PER_PLANE_RE, ZSTACK_RE

    fs, root = _fs(url)
    listing = {
        os.path.basename(d["name"].rstrip("/")): d for d in fs.ls(root, detail=True)
    }
    names = sorted(n for n in listing if n.endswith(".ome.tif"))
    if not names:
        raise FileNotFoundError(f"no .ome.tif files in {url}")
    if any(PER_PLANE_RE.search(n) for n in names):
        raise NotImplementedError(
            "Blaze per-plane files (..._xyz-Table Z####.ome.tif) are not supported"
        )
    icfg = cfg.get("import") or {}
    want_x = {f"{int(v):02d}" for v in icfg.get("subset_tiles_x") or []}
    want_y = {f"{int(v):02d}" for v in icfg.get("subset_tiles_y") or []}
    keep = []
    for n in names:
        m = ZSTACK_RE.match(n)
        if not m:
            continue
        if want_x and m["tilex"] not in want_x or want_y and m["tiley"] not in want_y:
            continue
        keep.append(n)
    if not keep:
        raise ValueError(f"no Blaze z-stacks (selected tiles) in {url}")
    if MEASUREMENT_INFO in listing:
        keep.append(MEASUREMENT_INFO)
    dest = Path(work) / STAGED_SOURCE
    dest.mkdir(parents=True, exist_ok=True)
    sizes = {n: listing[n].get("size") for n in keep}
    todo = [
        n
        for n in keep
        if not (dest / n).exists() or (dest / n).stat().st_size != sizes.get(n)
    ]
    total = sum(sizes.get(n, 0) for n in todo)
    log.info(
        "downloading %d of %d files (%.1f GB) from %s to %s",
        len(todo),
        len(keep),
        total / 1e9,
        url,
        dest,
    )
    root = root.rstrip("/")
    _transfer(fs.get_file, [(f"{root}/{n}", str(dest / n) + ".partial") for n in todo])
    for n in todo:
        os.replace(str(dest / n) + ".partial", dest / n)
    return dest


def _transfer(fn, pairs, threads: int = TRANSFER_THREADS) -> None:
    """fn(a, b) for each pair, in threads. get_file / put_file, not get / put:
    those expand glob patterns, and Blaze names contain [ ]."""
    from concurrent.futures import ThreadPoolExecutor

    if not pairs:
        return
    with ThreadPoolExecutor(min(threads, len(pairs))) as pool:
        for f in [pool.submit(fn, a, b) for a, b in pairs]:
            f.result()


def export_ome_zarr(src, dst: str) -> None:
    """Copy a local OME-Zarr folder to dst: a .zip (stored, not compressed: the
    chunks already are; local or remote) or a remote folder (upload)."""
    src = Path(src)
    if is_zip(dst):
        if is_remote(dst):
            import fsspec

            with fsspec.open(dst, "wb") as fp:
                _zip_dir(src, fp)
        else:
            dst = local_path(dst)
            tmp = dst + ".partial"
            Path(dst).parent.mkdir(parents=True, exist_ok=True)
            with open(tmp, "wb") as fp:
                _zip_dir(src, fp)
            os.replace(tmp, dst)
        log.info("zipped %s -> %s", src, dst)
        return
    if not is_remote(dst):
        raise ValueError(f"{dst}: not a .zip or a remote URL")
    fs, root = _fs(dst)
    root = root.rstrip("/")
    files = sorted(p for p in src.rglob("*") if p.is_file())
    log.info("uploading %d files of %s to %s", len(files), src, dst)
    _transfer(
        fs.put_file,
        [(str(p), f"{root}/{p.relative_to(src).as_posix()}") for p in files],
    )


def _zip_dir(src: Path, fp) -> None:
    with zipfile.ZipFile(
        fp, "w", compression=zipfile.ZIP_STORED, allowZip64=True
    ) as zf:
        for dirpath, dirs, files in os.walk(src):
            dirs.sort()
            for fn in sorted(files):
                path = os.path.join(dirpath, fn)
                zf.write(path, os.path.relpath(path, src))


__all__ = [
    "export_ome_zarr",
    "is_remote",
    "is_zip",
    "local_path",
    "protocol",
    "stage_source",
]
