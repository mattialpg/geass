"""Build a Geass release wheel containing the precomputed MAP4 cache."""

import shutil
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
MRS = Path("geass/resources/MRS.pkl.xz")
CACHE = Path("geass/resources/MRS_map4_minhash.npz")


def main() -> None:
    if not (ROOT / CACHE).is_file():
        raise SystemExit(
            f"Missing {CACHE.as_posix()}. Wait for the annotated Geass run to finish, "
            "then rerun this script.")

    dist = ROOT / "dist"
    dist.mkdir(exist_ok=True)
    with TemporaryDirectory(prefix=".build-", dir=dist) as temp:
        source = Path(temp) / "source"
        source.mkdir()
        for name in ("pyproject.toml", "README.md", "LICENSE"):
            shutil.copy2(ROOT / name, source / name)
        shutil.copytree(
            ROOT / "geass", source / "geass",
            ignore=shutil.ignore_patterns("__pycache__", ".*.tmp.npz"))

        expected_shape = (len(pd.read_pickle(source / MRS)), 1024)
        with np.load(source / CACHE, allow_pickle=False) as cache:
            fingerprints = cache["fp"]
            if fingerprints.shape != expected_shape or fingerprints.dtype != np.uint32:
                raise SystemExit(f"{CACHE.as_posix()} must contain a uint32 {expected_shape} matrix.")

        subprocess.run(
            [sys.executable, "-m", "pip", "wheel", "--no-deps", "--wheel-dir", temp, "."],
            cwd=source, check=True)
        wheel, = Path(temp).glob("*.whl")
        with ZipFile(wheel) as archive:
            for path in (MRS, CACHE, Path("geass/resources/reactions.yml")):
                archive.getinfo(path.as_posix())
        output = wheel.replace(dist / wheel.name)

    print(f"Release wheel ready at {output}")


if __name__ == "__main__":
    main()
