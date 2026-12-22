import json
import logging
import os
from pathlib import Path

import gcsfs
import tifffile
import xmltodict
from lib.blaze_offsets import allow_ome_positions, tile_offsets
from lib.cloud_io import get_fsspec
from lib.measurement_info import read_measurement_info
from snakemake.io import glob_wildcards

logging.basicConfig(level=logging.INFO)

sample_uri = snakemake.params.sample_path

gcsfs_opts = {
    "project": snakemake.params.storage_provider_settings["gcs"].get_settings().project,
    "token": snakemake.input.creds,
}
fs = gcsfs.GCSFileSystem(**gcsfs_opts)

tifs = fs.glob(f"{sample_uri}/*.tif")

# check first tif file to see if it is zstack or not:
if "xyz-Table Z" in Path(tifs[0]).name:
    is_zstack = False
else:
    is_zstack = True

# now check to see if there is just single tile
if " x " in Path(tifs[0]).name:
    is_tiled = True
else:
    is_tiled = False


if is_tiled:
    if is_zstack:
        in_tif_pattern = snakemake.config["import_blaze"]["raw_tif_pattern_zstack"]
    else:
        in_tif_pattern = snakemake.config["import_blaze"]["raw_tif_pattern"]
else:
    in_tif_pattern = snakemake.config["import_blaze"]["raw_tif_pattern_notile"]


# parse the filenames to get number of channels, tiles etc..
if is_tiled:
    if is_zstack:
        prefix, tilex, tiley, channel = glob_wildcards(in_tif_pattern, files=tifs)
    else:
        prefix, tilex, tiley, channel, zslice = glob_wildcards(
            in_tif_pattern, files=tifs
        )
else:
    prefix, channel, zslice = glob_wildcards(in_tif_pattern, files=tifs)

if is_tiled:
    tiles_x = sorted(list(set(tilex)))
    tiles_y = sorted(list(set(tiley)))

channels = sorted(list(set(channel)))
prefixes = sorted(list(set(prefix)))

if not is_zstack:
    zslices = sorted(list(set(zslice)))


if not is_zstack:
    zslices = sorted(list(set(zslice)))

    # read in series metadata from first file
    in_tif = in_tif_pattern.format(
        tilex=tiles_x[0],
        tiley=tiles_y[0],
        prefix=prefixes[0],
        channel=channels[0],
        zslice=zslices[0],
    )
else:
    in_tif = in_tif_pattern.format(
        tilex=tiles_x[0], tiley=tiles_y[0], prefix=prefixes[0], channel=channels[0]
    )

with fs.open(f"gcs://{in_tif}", "rb") as tif_file:
    raw_tif = tifffile.TiffFile(tif_file, mode="r")

    axes = raw_tif.series[0].get_axes()
    shape = raw_tif.series[0].get_shape()

    ome_dict = xmltodict.parse(raw_tif.ome_metadata)


physical_size_x = ome_dict["OME"]["Image"]["Pixels"]["@PhysicalSizeX"]
physical_size_y = ome_dict["OME"]["Image"]["Pixels"]["@PhysicalSizeY"]
physical_size_z = ome_dict["OME"]["Image"]["Pixels"]["@PhysicalSizeZ"]

if is_tiled:
    chunks = list(range(len(tiles_x) * len(tiles_y)))

    # stage positions, from measurementInfo.txt
    offsets = tile_offsets(
        ome_dict,
        lambda: read_measurement_info(sample_uri, read_bytes=fs.cat_file),
        is_zstack,
        tiles_x,
        tiles_y,
        tiles_x,
        tiles_y,
        channels,
        allow_ome=allow_ome_positions(snakemake.config),
    )


metadata = {}
if is_tiled:
    metadata["tiles_x"] = tiles_x
    metadata["tiles_y"] = tiles_y
    metadata["chunks"] = chunks
    metadata.update(offsets)

metadata["channels"] = channels

if not is_zstack:
    metadata["zslices"] = zslices
metadata["prefixes"] = prefixes
metadata["axes"] = axes
metadata["shape"] = shape
metadata["physical_size_x"] = float(physical_size_x)
metadata["physical_size_y"] = float(physical_size_y)
metadata["physical_size_z"] = float(physical_size_z)
metadata["ome_full_metadata"] = ome_dict
metadata["PixelSize"] = [
    metadata["physical_size_z"] / 1000.0,
    metadata["physical_size_y"] / 1000.0,
    metadata["physical_size_x"] / 1000.0,
]  # zyx since OME-Zarr is ZYX
metadata["PixelSizeUnits"] = "mm"
metadata["is_zstack"] = is_zstack
metadata["is_tiled"] = is_tiled

# write metadata to json
with open(snakemake.output.metadata_json, "w") as fp:
    json.dump(metadata, fp, indent=4)
