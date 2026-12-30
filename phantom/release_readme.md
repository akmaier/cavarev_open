# CAVAREV open: data

Simulated rotational coronary angiography for evaluating 3-D and 4-D reconstruction, with ground truth for
every projection. It re-opens the CAVAREV benchmark of Rohkohl et al. (*Phys. Med. Biol.* 55(10):2905, 2010,
doi:10.1088/0031-9155/55/10/008). It uses the XCAT phantom
(Segars et al., *Med. Phys.* 37(9):4902, 2010, doi:10.1118/1.3480985).
This data set: doi:[10.5281/zenodo.25806509](https://doi.org/10.5281/zenodo.25806509). Code: <https://github.com/akmaier/cavarev_open>

Two scenarios: **card** (heartbeat, breath hold at full exhale) and **cardbreath** (heartbeat and breathing).

| File | Content |
|---|---|
| `cavarev.matrices.bin` | 133 projection matrices, 3x4 float32, row-major; world unit mm, origin at the iso-centre |
| `phasedata_card.txt` | relative heart phase per projection |
| `phasedata_breath.txt` | relative breathing phase per projection; full exhale is at about 0.3, full inhale at about 0.7 |
| `cavarev_open_*.images.bin.zip` | 133 projections of 960 x 960 pixels, float32 line integrals |
| `cavarev_open_*.filtered.bin.zip` | the same, filtered and weighted for FDK back-projection |
| `cavarev_open_*.truth.zip` | 133 vessel masks in the CAVAREV volume format, gzipped, 0.25 mm voxels |
| `cavarev_open_*.centrelines.csv.gz` | centreline points and mean vessel radius in mm per projection and vessel |
| `SHA256SUMS` | checksums |

All binary data are little-endian. Volumes have a 28-byte header: 3 float32 position of the first voxel
centre (mm), 3 uint32 size, float32 voxel size (mm); then uint8 voxels with x running fastest.
Vessels: RCA1-2 and LCA1-10 as named in XCAT.

## Reference results

FDK, 256^3 voxels of 0.43 mm, scored with `python -m cavarev score`. Gating: phase 0.9, width 0.25.

| Q3D | Published (2010) | Original images | These images |
|---|---|---|---|
| card, standard | 0.435 | 0.402 | 0.436 |
| card, gated | 0.744 | 0.566 | 0.635 |
| cardbreath, standard | - | 0.209 | 0.180 |
| cardbreath, gated | 0.157 | 0.136 | 0.122 |

The published gated values were read from Figure 7.4 of Rohkohl's dissertation. "Original images" are the 2010
projections scored with the ground truth of this release.

**Open point.** Quality over the 133 projections follows the published gated curves closely (correlation 0.98 for
card, 0.92 for cardbreath), but the gated values are somewhat lower. The regenerated motion is slightly different
from the original, which likely contributes for the original images. The original vessel volumes, scoring grid and
use of streak reduction are not documented well enough to resolve the rest. Compare methods within this release,
not with values published for the 2010 data.

**One phantom.** There is a single anatomy with a single motion pattern. Scores are single values without a standard
deviation, so small differences between methods are not evidence that one is better.

## Known differences from the 2010 data

- The 2010 settings were not documented. Heart and torso placement, motion, breathing and contrast were fitted
  to the original projections. Arteries typically agree within 2 to 3 detector pixels.
- Airways and vessels in the lungs are missing, and there is slightly too little tissue at the shoulders.
- Projections are ideal line integrals: no noise, scatter or beam hardening.

## Licence

These data are licensed under the Creative Commons Attribution 4.0 International licence (CC BY 4.0):
<https://creativecommons.org/licenses/by/4.0/>. When using them, please cite both:

- A. Maier. CAVAREV open: simulated rotational coronary angiography with 4-D ground truth. Zenodo, 2026.
  doi:[10.5281/zenodo.25806509](https://doi.org/10.5281/zenodo.25806509)
- C. Rohkohl, G. Lauritsch, A. Keil, J. Hornegger. CAVAREV — an open platform for evaluating 3D and 4D cardiac
  vasculature reconstruction. *Physics in Medicine and Biology* 55(10):2905, 2010.
  doi:[10.1088/0031-9155/55/10/008](https://doi.org/10.1088/0031-9155/55/10/008)
