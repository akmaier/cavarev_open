"""Command line: `python -m cavarev filter|fdk|score ...`."""
import argparse

import numpy as np

from . import (gated_fdk, gating_weights, open_projections, q3d, q4d, q_matrix,
               read_matrices, read_phases, read_volume, to_uint8, write_volume)
from .filtering import filter_projections


def main(argv=None):
    p = argparse.ArgumentParser(prog="cavarev")
    sub = p.add_subparsers(dest="cmd", required=True)
    f = sub.add_parser("fdk", help="ECG-gated FDK reconstruction")
    f.add_argument("filtered"), f.add_argument("matrices")
    f.add_argument("phases"), f.add_argument("output")
    f.add_argument("--ref", type=float, default=0.9, help="reference heart phase")
    f.add_argument("--width", type=float, default=0.25, help="gating window width")
    f.add_argument("--no-gating", action="store_true", help="use all projections")
    f.add_argument("--size", type=int, nargs=3, default=(256, 256, 256), metavar=("X", "Y", "Z"))
    f.add_argument("--voxel", type=float, default=0.43, help="voxel size in mm")
    r = sub.add_parser("filter", help="turn raw projections into the input of fdk")
    r.add_argument("images"), r.add_argument("matrices"), r.add_argument("output")
    s = sub.add_parser("score", help="Q3D (one reconstruction) or Q4D (several)")
    s.add_argument("--truth", nargs="+", required=True, help="ground-truth volumes, one per phase")
    s.add_argument("recon", nargs="+")
    a = p.parse_args(argv)

    if a.cmd == "fdk":
        w = gating_weights(read_phases(a.phases), a.ref, None if a.no_gating else a.width)
        vol = gated_fdk(open_projections(a.filtered), read_matrices(a.matrices), w,
                        tuple(a.size), a.voxel)
        write_volume(a.output, to_uint8(vol))
        print(f"{a.output}: {(w != 0).sum()} of {len(w)} projections used")
    elif a.cmd == "filter":
        images = open_projections(a.images)
        out = np.memmap(a.output, "<f4", "w+", shape=images.shape)
        filter_projections(images, read_matrices(a.matrices), out)
        out.flush()
        print(f"{a.output}: {len(images)} projections filtered")
    else:
        q = q_matrix(map(read_volume, a.recon), map(read_volume, a.truth))
        if len(a.truth) != 133:
            print(f"warning: {len(a.truth)} ground-truth phases given, CAVAREV has 133")
        if len(a.recon) == 1:
            print(f"Q3D = {q3d(q):.4f} (best at phase index {q[:, 0].argmax() + 1})")
        print(f"Q4D = {q4d(q):.4f} ({len(a.recon)} reconstruction(s), {len(a.truth)} phases)")


if __name__ == "__main__":
    main()
