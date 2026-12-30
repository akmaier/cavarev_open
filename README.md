# CAVAREV open

An open re-release of **CAVAREV** (CArdiac VAsculature Reconstruction EValuation), the benchmark for
3-D and 4-D reconstruction of the coronary arteries from rotational C-arm angiography introduced by
Rohkohl et al. in 2010. The original platform at www.cavarev.com, including its online evaluation, is no
longer available. This repository provides the scoring code openly; the data will be published on Zenodo.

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
python -m cavarev fdk cavarev_card.filtered.hq.bin cavarev.matrices.bin phasedata_card.txt reco.bin --ref 0.9 --width 0.25
python -m cavarev score reco.bin --truth truth/phase_*.bin
python -m unittest discover -s tests
```

Ground-truth files use the reconstruction volume format (non-zero = vessel), one per motion phase and
sorted by phase. Several reconstructions give Q4D.

Note on the original C++ example (`gated_fdk.cpp`): its `main()` never passes the gating parameters on, so
it always reconstructs with phase 0 and width 1. With that corrected, it and this code agree to within
one grey level on the CARD data.

## Plan

- Done: readers for the CAVAREV 1.0 formats, an ECG-gated FDK baseline (port of the original
  `gated_fdk.m`), and Q3D/Q4D.
- A regenerated XCAT phantom with ground truth for all 133 motion phases (vessel masks and centrelines),
  keeping the original geometry and heart-phase sequences.
- Data on Zenodo; code here under the MIT licence.

## Licence

Code: MIT (see `LICENSE`).
