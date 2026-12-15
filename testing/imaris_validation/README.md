# Imaris (.ims) output validation

Scripts for checking the `.ims` writer (`spimprep_core/src/spimprep_core/io/imaris.py`, `spimprep convert`) and the stitched output against
reference (ImarisConvert) `.ims` files.

## 1. Writer vs ImarisConvert (bit-exact, small)

Take level 3 of an ImarisConvert file, write it as an OME-Zarr, convert it with
`spimprep convert`, and compare our levels 0-4 with the reference levels 3-7:

```bash
python -I make_ref_zarr.py REF.ims /tmp/ref_l3.ome.zarr
spimprep convert /tmp/ref_l3.ome.zarr /tmp/ours_l3.ims
python -I compare_ims.py /tmp/ours_l3.ims REF.ims 3   # -> ALL OK
```

Checks data (including the zero padding), dataset shape, chunks, gzip level,
shuffle, `Histogram`/`Histogram1024`, and all channel-group attributes.
Result with `mouse_app_lecanemab_fibrinogen/raw/ims_4x_stitched/1c_AS70F5`
(ImarisConvert 11.0.0): **ALL OK** for all 5 levels x 3 channels, with the
default settings and also with `slab_z=64` + `start_method="spawn"` + staging.

Rules recovered from that file (and implemented in the writer):
- chunks (32, 128, 128) at every level, gzip 2, no shuffle, zero-padded to whole chunks
- level r+1 = floor(mean of 2x2x2 of level r), size floor(n/2); levels stop when a level fits in one chunk
- histograms over [0, max] of the unpadded voxels, bin = v * nbins // (max + 1)
- thumbnail: RGBA, 256 px on the long side, stored as (H, W*4) uint8

## 2. Full-size .ims vs its source OME-Zarr

```bash
python -I verify_ims.py fused.ome.zarr out.ims 50
```

Random level-0 chunks must be bit-identical to the zarr; random pyramid blocks must
equal the truncated 2x2x2 mean of the level above; histograms sum to the voxel count.

## 3. Our stitching vs a reference stitched `.ims` (same brain)

```bash
python -I compare_stitching.py ours.ims reference.ims out/AS70F5_CD31 --channel-ours 1 --channel-ref 1 --level 3
```

Finds axis flips + translation (phase correlation one level coarser, refined by NCC),
then reports global and per-block NCC, the linear intensity relation, and saves
aligned slices (ours / reference / overlay / checkerboard) and a block-NCC map.

Note: the reference `.ims` files in `mouse_app_lecanemab_batch4/raw/ims_4x/` are not
HDF5 (header `9b7a3800...`; incomplete copies with zero-filled tails); `mouse_app_lecanemab_fibrinogen`,
`ki3_batch3`, `ki3_batch4` are readable. Fibrinogen AS70F5 has both raw 4x tiles
and a readable `.ims`.
