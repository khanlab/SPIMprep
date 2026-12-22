"""The Snakemake pipeline's config translation (workflow/lib/spimprep_config.py)
gives settings that spimprep_core knows."""

import importlib.util
from pathlib import Path

import pytest
import yaml

from spimprep_core import config as config_mod

REPO = Path(__file__).resolve().parents[2]
LIB = REPO / "workflow" / "lib" / "spimprep_config.py"
pytestmark = pytest.mark.skipif(
    not LIB.exists(), reason="no workflow/ (installed copy)"
)

# passed through to multiview-stitcher (not in defaults.yaml)
PASSTHROUGH = {("registration",)}


@pytest.fixture(scope="module")
def sc():
    spec = importlib.util.spec_from_file_location("spimprep_config", LIB)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


@pytest.fixture(scope="module")
def smk_config():
    return yaml.safe_load((REPO / "config" / "config.yml").read_text())


def unknown_keys(cfg: dict, ref: dict, path=()):
    out = []
    for k, v in cfg.items():
        p = path + (k,)
        if k not in ref:
            if path not in PASSTHROUGH:
                out.append(".".join(p))
        elif isinstance(v, dict) and isinstance(ref[k], dict) and ref[k]:
            # free-form mappings (colour tables, fitting options) are not checked
            if p in {
                ("ome_zarr", "omero", "color_mapping"),
                ("flatfield", "fitting_opts"),
            }:
                continue
            out += unknown_keys(v, ref[k], p)
    return out


@pytest.mark.parametrize("gpu", [False, True])
def test_translated_keys_exist(sc, smk_config, gpu):
    cfg = sc.core_config(smk_config, ["Abeta", "PI"], gpu=gpu)
    assert unknown_keys(cfg, config_mod.defaults()) == []
    assert cfg["import"]["channels"] == ["Abeta", "PI"]
    assert cfg["flatfield"]["device"] == ("cuda" if gpu else "cpu")
    assert cfg["fusion"]["backend"] == ("cupy" if gpu else "numpy")
    assert set(cfg["fusion"]["output_chunksize"]) == {"z", "y", "x"}
    # the former Snakemake behaviour
    assert cfg["registration"]["exclude_background_min_tiles"] == 0
    assert cfg["ome_zarr"]["xyz_orientation"] is None
    # loads like a --config file
    merged = config_mod.deep_merge(config_mod.defaults(), cfg)
    assert merged["registration"]["registration_binning"] == {"z": 4, "y": 4, "x": 4}


def test_orientation_opt_in(sc, smk_config):
    c = dict(smk_config, ome_zarr=dict(smk_config["ome_zarr"], xyz_orientation="RPI"))
    assert sc.core_config(c, ["A"], gpu=False)["ome_zarr"]["xyz_orientation"] == "RPI"


def test_tile_position_settings(sc, smk_config):
    cfg = sc.core_config(smk_config, ["A"], gpu=False)
    assert cfg["import"]["positions_fallback"] == "none"
    assert cfg["registration"]["min_overlap_px"] == 24
    c = dict(
        smk_config,
        import_blaze=dict(smk_config["import_blaze"], positions_fallback="ome"),
        multiview_stitcher=dict(smk_config["multiview_stitcher"], min_overlap_px=10),
    )
    cfg = sc.core_config(c, ["A"], gpu=False)
    assert cfg["import"]["positions_fallback"] == "ome"
    assert cfg["registration"]["min_overlap_px"] == 10


def test_spimprep_core_block_wins(sc, smk_config):
    c = dict(smk_config)
    c["spimprep_core"] = {"fusion": {"backend": "numpy", "chunk_cache_mb": 64}}
    cfg = sc.core_config(c, ["A"], gpu=True)
    assert cfg["fusion"]["backend"] == "numpy"
    assert cfg["fusion"]["chunk_cache_mb"] == 64
    assert cfg["flatfield"]["device"] == "cuda"
