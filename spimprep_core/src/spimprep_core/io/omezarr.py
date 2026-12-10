"""OME-Zarr metadata: omero channel labels/colours and orientation."""

from __future__ import annotations

import json

import zarr


def omero_channels(channels: list, ocfg: dict) -> list:
    cmap = ocfg.get("color_mapping") or {}
    default = ocfg.get("default_color", "FFFFFF")
    window = dict(
        ocfg.get("window") or {"min": 0, "max": 65535, "start": 0, "end": 65535}
    )
    return [
        {
            "label": str(name),
            "color": str(cmap.get(name, default)),
            "active": True,
            "coefficient": 1.0,
            "inverted": False,
            "family": "linear",
            "window": window,
        }
        for name in channels
    ]


def finalize_ome_zarr(path, channels: list, cfg: dict) -> None:
    """Add channel labels/colours (omero) and the orientation attribute
    (``xyz_orientation``, as read by zarrnii) to a written OME-Zarr."""
    group = zarr.open_group(str(path), mode="a")
    attrs = dict(group.attrs)
    # NGFF 0.5 nests metadata under "ome"
    target = attrs.get("ome", attrs) if "ome" in attrs else attrs
    omero = dict(target.get("omero") or {})
    existing = omero.get("channels") or []
    new_channels = omero_channels(channels, cfg.get("omero") or {})
    for i, ch in enumerate(new_channels):
        # keep the contrast limits multiview-stitcher computed, if any
        if i < len(existing) and isinstance(existing[i].get("window"), dict):
            ch["window"] = dict(existing[i]["window"])
    omero.update(
        channels=new_channels,
        rdefs={"defaultT": 0, "defaultZ": 0, "model": "color"},
        name=omero.get("name", "spim"),
        version=omero.get("version", cfg.get("ngff_version", "0.4")),
    )
    target["omero"] = omero
    if "ome" in attrs:
        attrs["ome"] = target
    if cfg.get("xyz_orientation"):
        attrs["xyz_orientation"] = str(cfg["xyz_orientation"])
    group.attrs.update(attrs)


def write_provenance(path, record: dict) -> None:
    """Store the provenance record in the root attributes (``spimprep``)."""
    group = zarr.open_group(str(path), mode="a")
    group.attrs["spimprep"] = json.loads(json.dumps(record, default=str))


def read_provenance(path) -> dict | None:
    attrs = dict(zarr.open_group(str(path), mode="r").attrs)
    return attrs.get("spimprep")
