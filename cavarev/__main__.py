"""Command line: `python -m cavarev fdk ...` and `python -m cavarev score ...`."""
import argparse

from . import (gated_fdk, gating_weights, open_projections, q3d, q4d, q_matrix,
               read_matrices, read_phases, read_volume, to_uint8, write_volume)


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
    else:
        q = q_matrix(map(read_volume, a.recon), map(read_volume, a.truth))
        if len(a.truth) != 133:
            print(f"warning: {len(a.truth)} ground-truth phases given, CAVAREV has 133")
        if len(a.recon) == 1:
            print(f"Q3D = {q3d(q):.4f} (best at phase index {q[:, 0].argmax() + 1})")
        print(f"Q4D = {q4d(q):.4f} ({len(a.recon)} reconstruction(s), {len(a.truth)} phases)")


if __name__ == "__main__":
    main()
