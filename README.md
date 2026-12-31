# CAVAREV open

An open re-release of **CAVAREV** (CArdiac VAsculature Reconstruction EValuation), the benchmark for
3-D and 4-D reconstruction of the coronary arteries from rotational C-arm angiography introduced by
Rohkohl et al. in 2010. The original platform at www.cavarev.com, including its online evaluation, is no
longer available. This repository provides the scoring code openly; the data are on Zenodo:
doi:[10.5281/zenodo.25806509](https://doi.org/10.5281/zenodo.25806509).

## What it shows

A C-arm rotates around the patient once and takes 133 X-ray images while the heart beats. From these images, a
method has to reconstruct the coronary arteries in 3-D, or in 4-D over the heartbeat.

![Simulated X-ray images during the C-arm rotation, with heartbeat only and with heartbeat and breathing](docs/images/projections.gif)

*The input: simulated projections of the two scenarios, CARD (heartbeat) and CARDBREATH (heartbeat and breathing).*

| ![Coronary arteries moving over one heartbeat](docs/images/beating_tree.gif) | The arteries move by about a centimetre during each heartbeat. Because this is a simulation, their exact position is known for every single image. This is the ground truth.<br><br>The benchmark compares a reconstruction with it and gives one number between 0 (no overlap) and 1 (perfect): [Q3D or Q4D](#metric). |
|---|---|

![Reconstruction from all projections, ECG-gated reconstruction, and ground truth](docs/images/reconstructions.png)

*Why motion matters: using all images blurs the arteries (left). Using only images from a similar heart phase is
sharper but leaves streaks (middle). Maximum intensity projections of the CARD scenario; the right image is the ground truth.*

## References

- C. Rohkohl, G. Lauritsch, A. Keil, J. Hornegger. CAVAREV — an open platform for evaluating 3D and 4D
  cardiac vasculature reconstruction. *Physics in Medicine and Biology* 55(10):2905, 2010.
  doi:[10.1088/0031-9155/55/10/008](https://doi.org/10.1088/0031-9155/55/10/008)
- C. Rohkohl. *Motion Estimation and Compensation for Interventional Cardiovascular Image
  Reconstruction.* Dissertation, FAU Erlangen-Nürnberg, 2011. Open access:
  <https://nbn-resolving.org/urn:nbn:de:bvb:29-opus-22150> (§6.2 optimisation, §7.1 the CAVAREV platform)
- A. Maier, H. G. Hofmann, C. Schwemmer, J. Hornegger, A. Keil, R. Fahrig. Fast simulation of x-ray
  projections of spline-based surfaces using an append buffer. *Physics in Medicine and Biology*
  57(19):6193–6210, 2012. doi:[10.1088/0031-9155/57/19/6193](https://doi.org/10.1088/0031-9155/57/19/6193),
  open access: [PMC3480228](https://pmc.ncbi.nlm.nih.gov/articles/PMC3480228/) (the OpenCL renderer in
  CONRAD used to generate the projections)
- S. Çimen, M. Unberath, A. Frangi, A. Maier. CoronARe: A Coronary Artery Reconstruction Challenge. In: *CMMI,
  RAMBO, SWITCH 2017*, LNCS 10555, 96–104, 2017.
  doi:[10.1007/978-3-319-67564-0_10](https://doi.org/10.1007/978-3-319-67564-0_10),
  [open access](https://eprints.whiterose.ac.uk/145450/) (follow-up benchmark: background-free images, symbolic
  and tomographic reconstruction, corrupted input)
- W. P. Segars, G. Sturgeon, S. Mendonca, J. Grimes, B. M. W. Tsui. 4D XCAT phantom for multimodality imaging
  research. *Medical Physics* 37(9):4902–4915, 2010. doi:[10.1118/1.3480985](https://doi.org/10.1118/1.3480985)
- W. P. Segars, J. Bond, J. Frush, et al. Population of anatomically variable 4D XCAT adult phantoms for imaging
  research and optimization. *Medical Physics* 40(4):043701, 2013.
  doi:[10.1118/1.4794178](https://doi.org/10.1118/1.4794178)
- W. P. Segars, A. I. Veress, G. M. Sturgeon, E. Samei. Incorporation of the Living Heart Model into the 4D XCAT
  phantom for cardiac imaging research. *IEEE Trans. Radiat. Plasma Med. Sci.* 3(1):54–60, 2019.
  doi:[10.1109/TRPMS.2018.2823060](https://doi.org/10.1109/TRPMS.2018.2823060)
- E. Malin, C. Ceritoglu, E. Abadi, J. T. Ratnanather, E. Samei, W. P. Segars. Library of realistic 4D digital
  beating heart models based on patient CT data. *Medical Physics* 52(7):e17945, 2025.
  doi:[10.1002/mp.17945](https://doi.org/10.1002/mp.17945)

## Original data format (CAVAREV 1.0)

| File | Content |
|---|---|
| `cavarev.matrices.bin` | 133 projection matrices, 3×4 float32, little-endian, row-major |
| `cavarev_{card,cardbreath}.{images,filtered}.hq.bin` | 133 projections, 960×960 float32 each; `filtered` = post-processed input for FDK |
| `phasedata_{card,breath}.txt` | 133 relative heart phases in [0, 1) |
| reconstruction volume | 3×float32 origin of the first voxel (mm), 3×uint32 size, float32 voxel size (mm), then uint8 voxels row-major |

Two scenarios: **CARD** (cardiac motion only) and **CARDBREATH** (cardiac and respiratory motion).

## Metric

One motion phase per projection, N = 133. For phase i, the reconstruction f is binarised at threshold a
and compared with the ground-truth vessel volume of phase i by the Dice similarity coefficient; the best
value over a gives Q_i(f). Then

- **Q3D(f) = max_i Q_i(f)** — for a single 3-D reconstruction;
- **Q4D(f_1, …, f_M) = (1/N) Σ_i max_m Q_i(f_m)** — for a series of M reconstructions.

(Dissertation, eqs. 7.4 and 7.5.)

The original description does not say how a reconstruction is mapped onto the ground-truth grid. This
code samples the ground-truth mask (nearest neighbour) at the reconstruction's voxel centres, and counts
vessel volume outside the reconstructed field of view as missed. Scores may therefore differ slightly
from those of the 2010 website.

## Usage

Needs Python ≥ 3.10, NumPy and SciPy. Unzip the projection data first.

```bash
python -m cavarev filter images.bin cavarev.matrices.bin filtered.bin   # only for raw projections
python -m cavarev fdk cavarev_card.filtered.hq.bin cavarev.matrices.bin phasedata_card.txt reco.bin --ref 0.9 --width 0.25
python -m cavarev score reco.bin --truth truth/phase_*.vol.gz
python -m unittest discover -s tests
```

Ground-truth files use the reconstruction volume format (non-zero = vessel), one per motion phase and
sorted by phase. Several reconstructions give Q4D.

Note on the original C++ example (`gated_fdk.cpp`): its `main()` never passes the gating parameters on, so
it always reconstructs with phase 0 and width 1. With that corrected, it and this code agree to within
one grey level on the CARD data.

## Status

- Done: readers for the CAVAREV 1.0 formats, projection filter, ECG-gated FDK baseline (port of the original
  `gated_fdk.m`), Q3D/Q4D.
- Done: a regenerated XCAT phantom for both scenarios, keeping the original geometry and phase sequences, with
  vessel masks and centrelines for all 133 projections (see [phantom/](phantom/README.md)).
- Data: doi:[10.5281/zenodo.25806509](https://doi.org/10.5281/zenodo.25806509). [phantom/release_readme.md](phantom/release_readme.md) describes the files,
  reference results and known differences from the 2010 data.
- Limitation: there is one anatomy and one motion pattern, as in CAVAREV and CoronARe. Scores therefore have no
  standard deviation, and small differences between methods should not be over-interpreted.
- Open: gated FDK scores somewhat lower than published (CARD Q3D 0.57 on the original images against 0.74). The
  quality curves have the same shape (correlation 0.98). Slightly different motion likely contributes; the original
  ground truth would be needed to settle the rest.

## Licence

Code: MIT (see `LICENSE`).

Data: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). This covers the released images, vessel masks,
centrelines, matrices and phase files, not the XCAT files needed to generate them.
