"""README figures from the released data: python docs/make_figures.py <data dir> <std.vol> <gated.vol>

<data dir> holds the unzipped Zenodo files. The volumes come from `python -m cavarev fdk` on CARD, without
and with gating. Needs matplotlib and Pillow.
"""
import csv, glob, gzip, os, sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from mpl_toolkits.mplot3d.art3d import Line3DCollection
from PIL import Image, ImageDraw, ImageFont

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
import cavarev as c

data, std, gated = sys.argv[1:4]
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "images")
FONT = ImageFont.load_default(18)
phases = c.read_phases(f"{data}/phasedata_card.txt")


def save_gif(name, frames, ms):
    pal = frames[0].convert("P", palette=Image.ADAPTIVE, colors=64) if frames[0].mode != "L" else None
    q = [f.quantize(64, palette=pal, dither=0) if pal else f.quantize(80) for f in frames]
    q[0].save(f"{OUT}/{name}", save_all=True, append_images=q[1:], duration=ms, loop=0, optimize=True)
    print(name, os.path.getsize(f"{OUT}/{name}") // 1024, "kB")


def projections():
    """The simulated C-arm rotation for both scenarios."""
    sets = [np.memmap(f"{data}/cavarev_open_{s}.images.bin", "<f4", "r", shape=(133, 960, 960)) for s in ("card", "cardbreath")]
    lo, hi = np.percentile(sets[0][::20, ::8, ::8], [2, 99.7])
    frames = []
    for k in range(0, 133, 3):
        tiles = [np.asarray(s[k]).reshape(320, 3, 320, 3).mean((1, 3)) for s in sets]
        im = 255 * (1 - np.clip((np.hstack([tiles[0], np.full((320, 6), hi), tiles[1]]) - lo) / (hi - lo), 0, 1)) ** 0.8
        im = Image.fromarray(np.vstack([np.zeros((28, im.shape[1])), im]).astype("u1"))
        d = ImageDraw.Draw(im)
        d.text((8, 4), "CARD: heartbeat", 255, FONT), d.text((334, 4), "CARDBREATH: heartbeat + breathing", 255, FONT)
        frames.append(im)
    save_gif("projections.gif", frames, 130)


def centrelines():
    v = {}
    with gzip.open(f"{data}/cavarev_open_card.centrelines.csv.gz", "rt") as f:
        for r in csv.DictReader(f):
            v.setdefault((int(r["projection"]), r["vessel"]), []).append([float(r[k]) for k in ("x_mm", "y_mm", "z_mm", "radius_mm")])
    return {k: np.array(a) for k, a in v.items()}


def beating_tree():
    """Ground truth: the artery tree over one heartbeat, from the projections sorted by heart phase."""
    lines = centrelines()
    order = np.argsort(phases)
    pick = [order[np.abs(phases[order] - p).argmin()] + 1 for p in np.arange(24) / 24]
    names = sorted({n for _, n in lines})
    frames = []
    for i, k in enumerate(pick):
        fig = plt.figure(figsize=(4.4, 4.4), dpi=100, facecolor="white")
        ax = fig.add_axes([0, 0, 1, 1], projection="3d", facecolor="white")
        for n in names:
            colour = "#c0392b" if n.startswith("RCA") else "#1f5fa8"
            still, a = lines[pick[0], n], lines[k, n]
            ax.plot(*still[:, :3].T, color="#bbbbbb", lw=1)
            ax.add_collection3d(Line3DCollection(np.stack([a[:-1, :3], a[1:, :3]], 1), colors=colour, linewidths=3.2 * (a[1:, 3] + a[:-1, 3]) / 2 + .6, capstyle="round"))
        ax.set_xlim(-55, 45), ax.set_ylim(-50, 50), ax.set_zlim(-45, 55)
        ax.set_box_aspect((1, 1, 1), zoom=1.55), ax.view_init(12, -70), ax.set_axis_off()
        fig.text(.03, .94, f"heart phase {phases[k - 1]:.2f}", fontsize=12)
        fig.text(.03, .05, "right coronary artery", color="#c0392b", fontsize=11)
        fig.text(.03, .015, "left coronary artery   (grey: start of cycle)", color="#1f5fa8", fontsize=11)
        fig.canvas.draw()
        frames.append(Image.fromarray(np.asarray(fig.canvas.buffer_rgba())[..., :3]))
        plt.close(fig)
    save_gif("beating_tree.gif", frames, 60)


def reconstructions():
    """What motion does to a reconstruction, and the ground truth it is scored against."""
    truth = sorted(glob.glob(f"{data}/**/phase_*.vol.gz", recursive=True) or glob.glob(f"{data}/truth/phase_*.vol.gz"))
    vols = [c.read_volume(std), c.read_volume(gated)]
    scores = [c.q_matrix([v], map(c.read_volume, truth))[:, 0] for v in vols]
    best = int(scores[1].argmax())
    t = c.read_volume(truth[best])
    fig, axes = plt.subplots(1, 3, figsize=(10.5, 3.9))
    titles = [f"All projections\nQ3D = {scores[0].max():.2f}", f"ECG-gated (phase 0.9)\nQ3D = {scores[1].max():.2f}", "Ground truth\nat the best matching phase"]
    for a, v, title in zip(axes, vols + [t], titles):
        img = np.asarray(v.data).max(1).astype(float)
        x0, z0 = v.origin[0], v.origin[2]
        a.imshow(img, cmap="gray", origin="lower", extent=(x0, x0 + v.voxel * img.shape[1], z0, z0 + v.voxel * img.shape[0]),
                 vmin=np.percentile(img, 5) if v is not t else 0, vmax=np.percentile(img, 99.8) if v is not t else 1)
        a.set_facecolor("black"), a.set_title(title, fontsize=11)
        a.set_xlim(-55, 55), a.set_ylim(-55, 55), a.set_xticks([]), a.set_yticks([])
    fig.tight_layout()
    fig.savefig(f"{OUT}/reconstructions.png", dpi=110)
    print("reconstructions.png", scores[0].max(), scores[1].max())


if __name__ == "__main__":
    projections(), beating_tree(), reconstructions()
