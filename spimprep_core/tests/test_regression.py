"""Regression against the Snakemake pipeline (opt-in: pytest --regression).

Both pipelines are run on the same Blaze data beforehand (see
tests/regression/run_regression.sh); this test compares their outputs:

    SPIMPREP_REGRESSION_SNAKEMAKE   fused OME-Zarr from the Snakemake pipeline
    SPIMPREP_REGRESSION_STANDALONE  fused OME-Zarr from `spimprep run`
    SPIMPREP_REGRESSION_SNAKEMAKE_AFFINES / _STANDALONE_AFFINES (optional)
                                    registration affines (npz) to compare
"""

import os

import numpy as np
import pytest

from spimprep_core.compare import compare_ome_zarr

pytestmark = pytest.mark.regression


def _env(name):
    v = os.environ.get(name)
    if not v:
        pytest.skip(f"{name} not set")
    return v


def test_fused_output_matches_snakemake():
    res = compare_ome_zarr(
        _env("SPIMPREP_REGRESSION_SNAKEMAKE"), _env("SPIMPREP_REGRESSION_STANDALONE")
    )
    assert res["shape_a"] == res["shape_b"]
    np.testing.assert_allclose(res["spacing_a"], res["spacing_b"])
    np.testing.assert_allclose(res["origin_a"], res["origin_b"], atol=1e-3)
    for ch in res["channels"]:
        assert ch["ncc"] > 0.999, res
        assert ch["mean_abs_diff_rel"] < 0.002, res


def test_affines_match_snakemake():
    a = np.load(_env("SPIMPREP_REGRESSION_SNAKEMAKE_AFFINES"))
    b = np.load(_env("SPIMPREP_REGRESSION_STANDALONE_AFFINES"))
    assert sorted(a.files) == sorted(b.files)
    for k in a.files:
        np.testing.assert_allclose(a[k], b[k], atol=0.05)  # um
