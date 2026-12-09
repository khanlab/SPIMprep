"""Copy an OME-Zarr directory to the output dir, or zip it (stored, not
compressed: chunks are already compressed) when use_zipstore is set."""

import os
import shutil
import zipfile

src = snakemake.input.zarr
dst = snakemake.output.zarr

with open(snakemake.log[0], "w") as logf:
    if snakemake.params.use_zipstore:
        tmp = dst + ".partial"
        with zipfile.ZipFile(
            tmp, "w", compression=zipfile.ZIP_STORED, allowZip64=True
        ) as zf:
            for dirpath, _, files in os.walk(src):
                for fn in sorted(files):
                    path = os.path.join(dirpath, fn)
                    zf.write(path, os.path.relpath(path, src))
        os.replace(tmp, dst)
    else:
        shutil.copytree(src, dst, dirs_exist_ok=True)
    print(f"exported {src} -> {dst}", file=logf)
