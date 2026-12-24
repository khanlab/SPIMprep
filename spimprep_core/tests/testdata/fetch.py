"""Download the published test data (doi.org/10.5281/zenodo.25588129).

    python fetch.py FOLDER [FILE ...]

Default: the files test_testdata.py needs (0.7 GB). Files that are already
there with the right checksum are kept. Standard library only.
"""

import hashlib
import shutil
import sys
import time
import urllib.request
from pathlib import Path

RECORD = "25588129"
URL = f"https://zenodo.org/records/{RECORD}/files/{{}}?download=1"
# Zenodo asks for an identifiable client, and refuses some libraries' defaults
AGENT = "spimprep-tests (+https://github.com/khanlab/SPIMprep)"
SHA256 = {
    "spim-crop-3um_tiles.zip": "287145e6fe707b4122c57f0e724580688168586b712aa9b3840137b260ce8067",
    "spim-crop-3um.ozx": "aa723206d2c0c836a321077b55c925de3a30f61433a3f59ccfd3dbb94e1f5b30",
    "spim-brain-26um_tiles.zip": "44edd4b89fa2ce4c847043e042883234ac5cd609e79010fcfccbb83a212edffe",
    "spim-brain-26um.ozx": "3ef05679f8de46add718680e937b166b737781226fb1bc41ab2a810c91a6b2ef",
}


def sha256(path: Path) -> str:
    with open(path, "rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def fetch(folder: Path, name: str, tries: int = 5) -> Path:
    dest = folder / name
    if dest.exists() and sha256(dest) == SHA256[name]:
        print(f"have {name}", flush=True)
        return dest
    part = dest.with_name(name + ".part")
    for i in range(tries):
        try:
            req = urllib.request.Request(
                URL.format(name), headers={"User-Agent": AGENT}
            )
            t = time.time()
            with urllib.request.urlopen(req, timeout=120) as r, open(part, "wb") as f:
                shutil.copyfileobj(r, f, 1 << 20)
            if sha256(part) != SHA256[name]:
                raise OSError("wrong checksum")
            part.replace(dest)
            print(f"got {name} in {time.time() - t:.0f} s", flush=True)
            return dest
        except OSError as e:  # includes HTTP errors and timeouts
            print(f"{name}: {e} (attempt {i + 1} of {tries})", flush=True)
            if i + 1 < tries:
                time.sleep(15 * 2**i)
    raise SystemExit(f"could not download {name}")


if __name__ == "__main__":
    if len(sys.argv) < 2:
        raise SystemExit(__doc__)
    out = Path(sys.argv[1])
    out.mkdir(parents=True, exist_ok=True)
    for n in sys.argv[2:] or SHA256:
        fetch(out, n)
