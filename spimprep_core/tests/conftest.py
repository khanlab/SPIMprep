import logging
import os

import pytest

from spimprep_core import config as config_mod
from spimprep_core.testing import make_synthetic_blaze


def pytest_addoption(parser):
    parser.addoption(
        "--regression",
        action="store_true",
        help="run the comparison against Snakemake pipeline outputs "
        "(set SPIMPREP_REGRESSION_SNAKEMAKE and SPIMPREP_REGRESSION_STANDALONE)",
    )


def pytest_collection_modifyitems(config, items):
    if config.getoption("--regression"):
        return
    skip = pytest.mark.skip(reason="needs --regression")
    for item in items:
        if "regression" in item.keywords:
            item.add_marker(skip)


EVENTS_NAME = "events.ndjson"


@pytest.fixture(autouse=True)
def _log_level():
    logging.getLogger("spimprep").setLevel(logging.INFO)


@pytest.fixture(scope="session")
def synthetic(tmp_path_factory):
    """2 x 3 tiles, 2 channels, known stage jitter and vignetting."""
    root = tmp_path_factory.mktemp("synthetic")
    truth = make_synthetic_blaze(root / "blaze", grid=(2, 3))
    return root / "blaze", truth


def small_cfg(**overrides):
    """Small, fast settings for the synthetic data."""
    o = {
        "workers": min(4, os.cpu_count() or 1),
        "import.intensity_rescaling": 1.0,
        # explicit, so results don't depend on where the temp dir lives
        "import.overlap": False,
        "import.mode": "copy",
        "import.channels": ["Abeta", "PI"],
        "flatfield.max_n_images": 200,
        "registration.registration_binning": {"z": 1, "y": 1, "x": 1},
        "fusion.output_chunksize": {"z": 32, "y": 128, "x": 128},
        "flatfield.out_chunks": [32, 128, 128],
        "import.shard_zyx": [32, 128, 128],
        "import.chunk_z": 8,
        "intensity_normalization.z_bin": 32,
        "intensity_normalization.z_step": 2,
        "intensity_normalization.downsample": 1,
        "overlap_scoring.downsample": 1,
        "overlap_scoring.max_shift_px": 8,
    }
    o.update(overrides)
    return config_mod.load(overrides=o)


@pytest.fixture
def make_cfg():
    return small_cfg


@pytest.fixture(scope="session")
def run_dirs(synthetic, tmp_path_factory):
    """One full `run` (including QC) on the synthetic data, shared by tests
    that only read its outputs. Its progress events are in
    <work>/../events.ndjson (EVENTS_NAME)."""
    from spimprep_core import events, pipeline

    src, truth = synthetic
    root = tmp_path_factory.mktemp("run")
    work, out = root / "work", root / "out.ome.zarr"
    logging.getLogger("spimprep").setLevel(logging.INFO)  # before _log_level
    with events.session(root / EVENTS_NAME):
        pipeline.run_all(src, out, small_cfg(), work=work)
    return work, out, truth
