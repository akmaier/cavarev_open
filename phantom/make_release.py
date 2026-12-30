#!/usr/bin/env python3
"""Assemble the release folder from the generated data. Publishes nothing.

    python3 phantom/make_release.py <original data dir> [output dir]

Expects phantom/out/{card,cardbreath}.bin and phantom/out/truth_{card,cardbreath}/.
"""
import hashlib
import pathlib
import shutil
import sys
import zipfile
from concurrent.futures import ThreadPoolExecutor

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from cavarev import open_projections, read_matrices  # noqa: E402
from cavarev.filtering import filter_projections  # noqa: E402

# from density line integrals (g/cm2) to the intensity scale of the original images
INTENSITY = 0.166


def zip_file(source, target):
    with zipfile.ZipFile(target, "w", zipfile.ZIP_DEFLATED, compresslevel=1) as z:
        z.write(source, source.name)
    source.unlink()


def main():
    original = pathlib.Path(sys.argv[1])
    out = pathlib.Path(sys.argv[2]) if len(sys.argv) > 2 else HERE.parent / "release"
    if out.exists():
        sys.exit(f"{out} exists; move it away first")
    out.mkdir(parents=True)
    for name in ("cavarev.matrices.bin", "phasedata_card.txt", "phasedata_breath.txt"):
        shutil.copyfile(original / name, out / name)
    matrices = read_matrices(out / "cavarev.matrices.bin")
    raw = []
    for scenario in ("card", "cardbreath"):
        source = open_projections(HERE / "out" / f"{scenario}.bin")
        images = np.memmap(out / f"cavarev_open_{scenario}.images.bin", "<f4", "w+", shape=source.shape)
        for i in range(len(source)):
            images[i] = INTENSITY * source[i]
        images.flush()
        filtered = np.memmap(out / f"cavarev_open_{scenario}.filtered.bin", "<f4", "w+", shape=source.shape)
        filter_projections(images, matrices, filtered)
        filtered.flush()
        raw += [pathlib.Path(images.filename), pathlib.Path(filtered.filename)]
        truth = sorted((HERE / "out" / f"truth_{scenario}").glob("phase_*.vol.gz"))
        if len(truth) != len(matrices):
            sys.exit(f"truth_{scenario}: {len(truth)} volumes, expected {len(matrices)}")
        # already compressed
        with zipfile.ZipFile(out / f"cavarev_open_{scenario}.truth.zip", "w") as z:
            for t in truth:
                z.write(t, f"truth_{scenario}/{t.name}")
        shutil.copyfile(HERE / "out" / f"truth_{scenario}" / "centrelines.csv.gz",
                        out / f"cavarev_open_{scenario}.centrelines.csv.gz")
        del images, filtered
    with ThreadPoolExecutor(4) as pool:
        list(pool.map(lambda f: zip_file(f, f.with_name(f.name + ".zip")), raw))
    shutil.copyfile(HERE / "release_readme.md", out / "README.md")
    lines = []
    for f in sorted(p for p in out.iterdir() if p.name != "SHA256SUMS"):
        h = hashlib.sha256()
        with open(f, "rb") as s:
            while block := s.read(1 << 22):
                h.update(block)
        lines.append(f"{h.hexdigest()}  {f.name}\n")
        print(f"{f.stat().st_size / 1e6:8.1f} MB  {f.name}")
    (out / "SHA256SUMS").write_text("".join(lines))


if __name__ == "__main__":
    main()
