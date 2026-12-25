"""Fusion for translation-only tile transforms (issue #81).

When every registered affine is a pure translation and the output grid has
the tile spacing, each output block is a weighted sum of shifted tile regions:
a tile region is read with plain slicing and shifted by its sub-voxel offset
with separable linear interpolation, and its blending weight is a separable
interpolation of a 5^3 support grid. No general resampling is needed.

The arithmetic follows multiview-stitcher's weighted-average fusion (0.1.64,
``fuse_np`` with ``interpolation_order=1`` and its default cosine blending), so
the output matches it up to floating-point rounding:

- views: order-1 interpolation in float64, cast to float32; a tile covers an
  output voxel iff its tile coordinate lies in [0, n - 1] on every axis
  (scipy ``mode="constant"``, ``cval=nan``);
- blending weights: the distance-transform support of
  ``weights.get_blending_weights`` interpolated (order 1, float64 -> float32),
  then the cosine ramp in float32;
- weights zeroed where a view has no data, normalised by their sum (a zero sum
  counts as 1), multiplied with the views and summed in tile order (float32);
  the result is cast to the input dtype (truncation, NaN -> 0).

Geometry: voxel p of tile i is at origin_i + spacing * p + t_i in world
coordinates (t_i the translation of its affine), so output voxel J (origin O,
same spacing) samples tile i at p = J + (O - t_i - origin_i) / spacing.
"""

from __future__ import annotations

import itertools

import numpy as np

# multiview-stitcher's default blending widths (um) and support grid size
BLENDING_WIDTHS = {"z": 3.0, "y": 10.0, "x": 10.0}
_N_SUPPORT = 5
_DECIMALS = 10  # transform_sim rounds matrix and offset to 10 decimals


def linear_deviation_vox(affines, tile_shape_zyx, spacing) -> float:
    """Largest displacement (in voxels) across a tile caused by the non-
    translation part of any affine, relative to the tile centre."""
    spacing = np.asarray(spacing, float)
    ext = (np.asarray(tile_shape_zyx, float) - 1) * spacing
    corners = np.array(list(itertools.product(*[(-e / 2, e / 2) for e in ext])))
    worst = 0.0
    for A in np.asarray(affines, float):
        d = corners @ (A[:3, :3] - np.eye(3)).T
        worst = max(worst, float(np.max(np.abs(d) / spacing)))
    return worst


def eligibility(affines, tile_shape_zyx, spacing, out_spacing, tol_vox=0.01):
    """(eligible, reason) for translation-only fusion."""
    if not np.allclose(np.asarray(out_spacing, float), spacing, rtol=0, atol=1e-9):
        return False, "output spacing differs from the tile spacing"
    if affines is None:
        return True, "stage positions (identity affines)"
    dev = linear_deviation_vox(affines, tile_shape_zyx, spacing)
    if dev > tol_vox:
        return False, (
            f"affines have rotation/scale/shear: up to {dev:.3g} voxels across "
            f"a tile (tolerance {tol_vox})"
        )
    return True, f"translation-only affines (max deviation {dev:.2g} voxels)"


def effective_translations(affines, origins, tile_shape_zyx, spacing):
    """(n, 3) translations; for affines with a (tolerated) linear part, the
    displacement of the tile centre."""
    n = len(origins)
    if affines is None:
        return np.zeros((n, 3))
    out = []
    for A, o in zip(np.asarray(affines, float), np.asarray(origins, float)):
        c = o + (np.asarray(tile_shape_zyx) - 1) / 2 * np.asarray(spacing)
        out.append(A[:3, :3] @ c + A[:3, 3] - c)
    return np.asarray(out)


def support_grid(tile_shape_zyx, spacing, blending_widths=None):
    """multiview-stitcher's blending support: (5, 5, 5) float32 distance
    transform, its spacing (3,) and its origin relative to the tile origin
    (3,), zyx."""
    from scipy.ndimage import distance_transform_edt

    bw = dict(BLENDING_WIDTHS if blending_widths is None else blending_widths)
    n = np.asarray(tile_shape_zyx, float)
    s = np.asarray(spacing, float)
    support_spacing = (n - 1) / 4 * s
    edt_spacing = support_spacing * (n - 1 + 2) / (n - 1)
    mask = np.zeros([_N_SUPPORT] * 3)
    mask[(slice(1, -1),) * 3] = 1
    g = distance_transform_edt(
        mask, sampling=[edt_spacing[k] / bw[d] for k, d in enumerate("zyx")]
    )
    return g.astype(np.float32), edt_spacing, -s


def _snap(x):
    x = np.around(np.asarray(x, float), decimals=_DECIMALS)
    r = np.round(x)
    near = np.isclose(x, r, rtol=0, atol=1e-6)
    return np.where(near, r, x)


def _hat_matrix(u, n_grid, xp):
    """(len(u), n_grid) order-1 interpolation weights of coordinates u on a
    grid 0..n_grid-1; rows of coordinates outside [0, n_grid-1] are zero
    (constant mode, cval 0)."""
    u = np.asarray(u, float)
    H = np.zeros((len(u), n_grid))
    ok = (u >= 0) & (u <= n_grid - 1)
    i0 = np.floor(u[ok]).astype(int)
    f = u[ok] - i0
    rows = np.flatnonzero(ok)
    H[rows, i0] = 1 - f
    hi = i0 + 1 < n_grid
    H[rows[hi], i0[hi] + 1] = f[hi]
    return xp.asarray(H)


def _lerp(a, f, axis, xp):
    """Linear interpolation along axis between neighbours (offset f in [0, 1))."""
    if f == 0:
        return a
    n = a.shape[axis]
    lo = [slice(None)] * a.ndim
    hi = [slice(None)] * a.ndim
    lo[axis] = slice(0, n - 1)
    hi[axis] = slice(1, n)
    out = a[tuple(lo)] * (1.0 - f)
    out += a[tuple(hi)] * f
    return out


# flatfield correction and tile gains on the device (issue #97): the same float32
# operations, in the same order, as spimprep_core.tiles.correct (and, without a
# flatfield, stitching.base._scale_block), so the values are identical; written
# straight to float64 for the interpolation. Without a darkfield d is 0 and
# without gains g is 1, which give the same values as skipping those steps.
_CORRECT_SRC = """
float y = (float)x;
y = y - d;
y = y / f;
y = fminf(fmaxf(y, lo), hi);
y = truncf(y);
y = y * g;
y = rintf(y);
y = fminf(fmaxf(y, lo), hi);
out = (double)y;
"""
_DEVICE = {}  # per process: kernel and device-resident profiles


def _correct_kernel():
    k = _DEVICE.get("kernel")
    if k is None:
        import cupy

        k = _DEVICE["kernel"] = cupy.ElementwiseKernel(
            "T x, float32 f, float32 d, float32 g, float32 lo, float32 hi",
            "float64 out",
            _CORRECT_SRC,
            "spimprep_flatfield_gains",
        )
    return k


def _device_profiles(correction, xp):
    """(flats, darks) of a tiles.Correction as (c, y, x) float32 device arrays,
    uploaded once per process (darks None when all zero)."""
    key = ("profiles", correction.key, int(xp.cuda.Device().id))
    p = _DEVICE.get(key)
    if p is None:
        flats, darks = correction.profiles()
        p = _DEVICE[key] = (
            xp.asarray(flats),
            None if darks is None else xp.asarray(darks),
        )
    return p


def device_correct(x, xp, correction=None, factors=None, c=0, lo=(0, 0, 0)):
    """Raw tile region x (z, y, x; integer dtype, host or device) of channel c
    starting at tile voxel lo -> flatfield-corrected (correction), gain-scaled
    (factors: (c, z|1, 1, 1) float32) float64 device array with the values of
    the CPU path (CachedTileReader with the same correction and factors)."""
    x = xp.asarray(x)
    info = np.iinfo(x.dtype)
    z0, y0, x0 = (int(v) for v in lo)
    nz, ny, nx = x.shape
    if correction is not None:
        flats, darks = _device_profiles(correction, xp)
        f = flats[c, y0 : y0 + ny, x0 : x0 + nx]
        d = 0.0 if darks is None else darks[c, y0 : y0 + ny, x0 : x0 + nx]
    else:
        f, d = 1.0, 0.0
    if factors is None:
        g = 1.0
    else:
        fc = factors[c]  # (z|1, 1, 1)
        if fc.shape[0] > 1:
            fc = fc[z0 : z0 + nz]
        g = xp.asarray(np.ascontiguousarray(fc, np.float32))
    k = _correct_kernel()
    f32 = np.float32
    return k(x, f, d, g, f32(info.min), f32(info.max))


def _cosine(x, xp):
    """multiview-stitcher's cosine ramp (float32, in place)."""
    mask = x < 1
    x[mask] = (xp.cos((1 - x[mask]) * np.pi) + 1) / 2
    return xp.clip(x, 0, 1)


def cache_unit_shape(source, tile_chunks, cache_unit="chunk"):
    """(c, z, y, x) shape of the chunk cache units of a (tile, c, z, y, x) zarr
    source: its stored chunks ("chunk", inside shards) or tile_chunks
    ("shard": the dask chunks, i.e. the shards)."""
    if cache_unit == "shard" or source is None:
        return tuple(tile_chunks)
    if cache_unit != "chunk":
        raise ValueError(
            f"fusion.cache_unit must be chunk or shard, not {cache_unit!r}"
        )
    from ..tiles import open_raw

    return tuple(int(c) for c in open_raw(source).chunks[1:])


class TranslationFuser:
    """Fuses one output block (a multiview-stitcher block id: non-spatial
    indices, then z, y, x block indices) and writes it to the level-0 zarr
    array. Picklable; tile chunks are read through the per-process chunk cache
    (base.set_chunk_cache) when it is on.

    For the level-1 pyramid written by the workers (_fusion_pool.run_group),
    the written block is left in _fusion_pool._LAST like the captured
    multiview-stitcher writes."""

    def __init__(
        self,
        tiles,
        affines,
        out_url,
        out_origin,
        out_shape,
        chunk,
        nsdims,
        backend="numpy",
        blending_widths=None,
        device_correction=True,
        cache_unit="chunk",
        x_weights=None,
    ):
        self.source = tiles.source
        self.correction = getattr(tiles, "correction", None)
        self.data = None if tiles.source is not None else tiles.data
        self.n_tiles = tiles.n_tiles
        self.tile_shape = tuple(int(n) for n in tiles.data.shape[1:])  # c z y x
        self.tile_chunks = tuple(int(c) for c in tiles.data.chunksize[1:])
        # chunk cache unit (c, z, y, x): the stored chunk (what zarr decodes;
        # a tile region decodes little more than it needs) or the shard / dask
        # chunk (whole shards per miss; issue #116)
        self.cache_unit = cache_unit_shape(tiles.source, self.tile_chunks, cache_unit)
        self.dtype = np.dtype(tiles.data.dtype)
        self.factors = [
            None if tiles.tile_scale is None else np.asarray(tiles.tile_scale(i))
            for i in range(tiles.n_tiles)
        ]
        self.spacing = np.asarray(tiles.spacing, float)
        self.origins = np.asarray(tiles.origins, float)
        self.t = effective_translations(
            affines, self.origins, self.tile_shape[1:], self.spacing
        )
        self.out_url = str(out_url)
        self.out_origin = np.asarray(out_origin, float)
        self.out_shape = np.asarray(out_shape, int)
        self.chunk = np.asarray(chunk, int)
        self.nsdims = list(nsdims)
        self.backend = backend
        # with cupy: read raw chunks and apply flatfield + gains on the GPU
        self.device_correction = bool(
            device_correction
            and backend == "cupy"
            and self.source is not None
            and (self.correction is not None or tiles.tile_scale is not None)
        )
        g, self.edt_spacing, self.edt_rel_origin = support_grid(
            self.tile_shape[1:], self.spacing, blending_widths
        )
        self.grid = g
        # (channels, tiles, x) extra blending weights by tile column, or None
        self.x_weights = None
        if x_weights is not None:
            if not isinstance(x_weights, np.ndarray):
                x_weights = np.load(x_weights)
            w = np.asarray(x_weights, np.float32)
            want = (self.tile_shape[0], self.n_tiles, self.tile_shape[3])
            if w.shape not in (want, want[1:]):
                raise ValueError(
                    f"x_weights has shape {w.shape}, not {want} or {want[1:]}"
                )
            self.x_weights = np.broadcast_to(w, want)
        # tile bounding boxes in output voxels (for the block -> tiles lookup)
        d = (self.out_origin - self.t - self.origins) / self.spacing  # p = J + d
        n = np.asarray(self.tile_shape[1:])
        self.bbox = np.stack([-d, n - 1 - d], axis=1)  # (tiles, 2, 3) J range
        self.n_blocks = 0
        self.n_tile_blocks = 0
        self._readers = {}
        self._raw_readers = {}

    # --------------------------------------------------------------
    def tiles_for_block(self, J0, J1):
        lo, hi = self.bbox[:, 0], self.bbox[:, 1]
        hit = np.all((hi >= J0 - 1e-6) & (lo <= J1 - 1 + 1e-6), axis=1)
        return np.flatnonzero(hit)

    def _reader(self, i):
        r = self._readers.get(i)
        if r is None:
            from .base import CachedTileReader

            r = self._readers[i] = CachedTileReader(
                self.source,
                i,
                self.tile_shape,
                self.dtype,
                self.factors[i],
                chunks=self.cache_unit,
                correction=self.correction,
            )
        return r

    def _raw_reader(self, i):
        r = self._raw_readers.get(i)
        if r is None:
            from .base import CachedTileReader

            r = self._raw_readers[i] = CachedTileReader(
                self.source, i, self.tile_shape, self.dtype, chunks=self.cache_unit
            )
        return r

    def read(self, i, c, lo, hi, raw=False):
        """Gain-scaled tile i, channel c, voxels lo:hi (zyx) as a numpy array;
        through the chunk cache (whole cache units) when it is on. raw: as stored
        (no flatfield, no gains; for device_correct)."""
        from .base import _CACHE

        if self.source is None:
            sl = (i, c) + tuple(slice(a, b) for a, b in zip(lo, hi))
            x = np.asarray(self.data[sl])
            f = self.factors[i]
            if f is not None:
                from .base import _scale_block

                fz = f[c : c + 1, lo[0] : hi[0]] if f.shape[1] > 1 else f[c : c + 1]
                x = _scale_block(x[None], fz)[0]
            return x
        r = self._raw_reader(i) if raw else self._reader(i)
        if not _CACHE["max_bytes"]:
            return r._read(
                (slice(c, c + 1),) + tuple(slice(a, b) for a, b in zip(lo, hi))
            )[0]
        return r[(c,) + tuple(slice(int(a), int(b)) for a, b in zip(lo, hi))]

    # --------------------------------------------------------------
    def fuse_block(self, c, J0, J1):
        """Fused output voxels J0:J1 (zyx) of channel c, (z, y, x) in the input
        dtype, or None if no tile overlaps."""
        if self.backend != "cupy":
            return self._fuse_block(np, c, J0, J1)
        import cupy

        try:
            out = self._fuse_block(cupy, c, J0, J1)
            return None if out is None else cupy.asnumpy(out)
        finally:
            # 32 workers share one GPU: return each block's buffers (several
            # 64-128 MB arrays per tile) instead of keeping them in this
            # process's pool (multiview-stitcher does the same per block)
            cupy.get_default_memory_pool().free_all_blocks()

    def tile_regions(self, J0, J1):
        """(tile, jlo, jhi, lo, hi, frac) for output voxels J0:J1 (zyx): the
        block-local output range jlo..jhi (inclusive) each overlapping tile
        covers, the tile voxels lo:hi it reads and the sub-voxel offset."""
        L = J1 - J0
        Ox = self.out_origin + J0 * self.spacing  # block origin (um)
        n = np.asarray(self.tile_shape[1:])
        out = []
        for i in self.tiles_for_block(J0, J1):
            # tile coordinate of local output voxel j: j + off (as transform_sim)
            off = _snap((-self.t[i] - (self.origins[i] - Ox)) / self.spacing)
            jlo = np.maximum(0, np.ceil(-off)).astype(int)
            jhi = np.minimum(L - 1, np.floor(n - 1 - off)).astype(int)
            if np.any(jlo > jhi):
                continue
            base = np.floor(jlo + off).astype(int)
            frac = (jlo + off) - base  # the same for every voxel of the axis
            cnt = jhi - jlo + 1
            out.append((i, jlo, jhi, base, base + cnt + (frac > 0), frac))
        return out

    def _block_region(self, block_id):
        n_ns = len(self.nsdims)
        ns, b = tuple(block_id[:n_ns]), np.asarray(block_id[n_ns:], int)
        J0 = b * self.chunk
        J1 = np.minimum(J0 + self.chunk, self.out_shape)
        c = int(ns[self.nsdims.index("c")]) if "c" in self.nsdims else 0
        return ns, c, J0, J1

    def cache_keys(self, block_id):
        """Chunk-cache keys of the units block_id's reads touch (empty when
        the cache is off or the tiles are not read from a zarr source)."""
        from .base import _CACHE

        if self.source is None or not _CACHE["max_bytes"]:
            return []
        _, c, J0, J1 = self._block_region(block_id)
        raw = self.device_correction and self.backend == "cupy"
        keys = []
        for i, _, _, lo, hi, _ in self.tile_regions(J0, J1):
            r = self._raw_reader(i) if raw else self._reader(i)
            keys += r.cache_keys((c,) + tuple(lo), (c + 1,) + tuple(hi))
        return keys

    def _fuse_block(self, xp, c, J0, J1):
        L = J1 - J0
        Ox = self.out_origin + J0 * self.spacing  # block origin (um)
        parts = []
        for i, jlo, jhi, lo, hi, frac in self.tile_regions(J0, J1):
            if self.device_correction and xp is not np:
                x = self.read(i, c, lo, hi, raw=True)
                v = device_correct(x, xp, self.correction, self.factors[i], c, lo)
            else:
                x = self.read(i, c, lo, hi)
                v = xp.asarray(x).astype(xp.float64)
            for ax in range(3):
                v = _lerp(v, float(frac[ax]), ax, xp)
            v = v.astype(xp.float32)
            # blending weight: support grid coordinate of local voxel j
            m = _snap(self.spacing / self.edt_spacing)
            ow = _snap(
                (-self.t[i] - ((self.origins[i] + self.edt_rel_origin) - Ox))
                / self.edt_spacing
            )
            Hs = [
                _hat_matrix(
                    m[ax] * np.arange(jlo[ax], jhi[ax] + 1) + ow[ax], _N_SUPPORT, xp
                )
                for ax in range(3)
            ]
            G = xp.asarray(self.grid, dtype=xp.float64)
            # W[z, y, x] = sum_ijk G[i, j, k] Hz[z, i] Hy[y, j] Hx[x, k]
            A = xp.tensordot(G, Hs[2], axes=([2], [1]))  # (i, j, x)
            B = xp.tensordot(A, Hs[1], axes=([1], [1]))  # (i, x, y)
            B = xp.ascontiguousarray(xp.swapaxes(B, 1, 2))  # (i, y, x)
            W = (Hs[0] @ B.reshape(_N_SUPPORT, -1)).reshape(v.shape)
            w = _cosine(W.astype(xp.float32), xp)
            if self.x_weights is not None:
                wx = self.x_weights[c, i, lo[2] : hi[2]]
                w *= xp.asarray(_lerp(wx, np.float32(frac[2]), 0, np))
            box = tuple(slice(a, b + 1) for a, b in zip(jlo, jhi))
            parts.append((box, v, w))
        if not parts:
            return None
        self.n_tile_blocks += len(parts)
        wsum = xp.zeros(tuple(L), xp.float32)
        for box, _, w in parts:
            wsum[box] += w
        wsum[wsum == 0] = 1
        acc = xp.zeros(tuple(L), xp.float32)
        for k, (box, v, w) in enumerate(parts):
            acc[box] += v * (w / wsum[box])
            parts[k] = None  # free the tile's buffers as soon as it is added
        del parts, wsum
        return xp.nan_to_num(acc).astype(self.dtype)

    def __call__(self, block_id):
        from . import _fusion_pool

        ns, c, J0, J1 = self._block_region(block_id)
        self.n_blocks += 1
        data = self.fuse_block(c, J0, J1)
        _fusion_pool._LAST["block"] = None
        if data is None:
            return None  # chunk stays unwritten (fill value 0)
        region = tuple(slice(k, k + 1) for k in ns) + tuple(
            slice(int(a), int(z)) for a, z in zip(J0, J1)
        )
        data = data.reshape((1,) * len(ns) + data.shape)
        _fusion_pool._open(self.out_url)[region] = data
        _fusion_pool._LAST["block"] = (region, data)
        return None
