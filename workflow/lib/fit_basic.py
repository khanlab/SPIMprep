"""Command-line helper: fit one BaSiC model on a stack of images saved as .npy.

Run as a separate process (one per channel) so that channels can be fitted at
the same time on different GPUs, and so that the calling process never loads
PyTorch/CUDA (which must not be forked).

usage: python fit_basic.py images.npy model_dir options.json
"""

import json
import sys
import time

import numpy as np


def main(images_npy, model_dir, options_json):
    import torch
    from basicpy import BaSiC

    with open(options_json) as fp:
        opts = json.load(fp)
    device = opts["device"]
    if device == "auto":
        device = "cuda" if torch.cuda.is_available() else "cpu"
    fitting_opts = dict(opts["fitting_opts"])

    images = np.load(images_npy)
    t0 = time.time()
    basic = BaSiC(device=device, **fitting_opts)
    basic.fit(images)
    if not np.all(np.isfinite(basic.flatfield)) and fitting_opts.get("get_darkfield"):
        # darkfield estimation can diverge (NaN) in BaSiCPy 2
        print("WARNING: non-finite flatfield, refitting without darkfield")
        fitting_opts["get_darkfield"] = False
        basic = BaSiC(device=device, **fitting_opts)
        basic.fit(images)
    if not np.all(np.isfinite(basic.flatfield)):
        raise RuntimeError("BaSiC fit produced non-finite flatfield")
    fit_time = time.time() - t0
    print(f"BaSiC fit on {device}: {images.shape} in {fit_time:.1f}s")

    basic.save_model(model_dir, overwrite=True)
    with open(f"{model_dir}/fit_info.json", "w") as fp:
        json.dump(
            {
                "device": device,
                "fit_time_s": fit_time,
                "n_images": int(images.shape[0]),
                "fit_image_shape": list(images.shape[1:]),
                "full_image_shape": opts["full_image_shape"],
                "prefactor": opts["prefactor"],
            },
            fp,
            indent=2,
        )


if __name__ == "__main__":
    main(*sys.argv[1:4])
