"""Helpers for GPU (cupy) setup in pip-based environments."""

import ctypes
import glob
import os
import sys


def preload_pip_cuda_libs(cuda_major: str = "12"):
    """cupy-cuda12x (<14) does not look in the pip ``nvidia-*-cu12`` wheels
    (e.g. pulled in by torch) for NVRTC etc.; preload them so cupy can find
    them when no system CUDA toolkit is on the library path."""
    for sp in sys.path:
        nv = os.path.join(sp, "nvidia")
        if not os.path.isdir(nv):
            continue
        for lib in ("cuda_nvrtc", "cuda_runtime", "cufft", "curand", "cublas"):
            for so in sorted(
                glob.glob(os.path.join(nv, lib, "lib", f"lib*.so.{cuda_major}*"))
            ):
                try:
                    ctypes.CDLL(so, mode=ctypes.RTLD_GLOBAL)
                except OSError:
                    pass
