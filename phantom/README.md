# Phantom generation

Glue code that renders the XCAT coronary arteries with [CONRAD](https://github.com/akmaier/CONRAD)'s
OpenCL append-buffer renderer (Maier et al. 2012, see the main README), using the original CAVAREV
projection matrices, detector and heart phases.

## Setup

1. Check out CONRAD to `CONRAD/` in the repository root (`master`, commit `f01f2b4` or later).
   Older versions drop parts of the torso, map the heart phase wrongly and do not run on Apple GPUs.
2. Java 11 or newer (`JAVA_HOME`, default is Homebrew's `openjdk@17`).
3. On Apple Silicon, put JOCL 2.6.0 into `phantom/lib/`: `jocl`, `gluegen-rt` and their
   `natives-macosx-universal` jars from <https://jogamp.org/deployment/maven/>. CONRAD ships JOCL 2.2.4,
   which has no arm64 build. Other systems need the natives jar for their platform instead;
   `run.sh` never uses CONRAD's own JOCL jars. Only macOS has been tested.
4. The XCAT/NCAT 2.0 files (`artery_tree.nrb`, `heart_base*.nrb`). They are licensed separately and are
   not part of this repository.

## Use

In these commands `<xcat>` is the XCAT folder and `<data>` the folder with the original CAVAREV files.

```bash
phantom/run.sh cavarev.phantom.BuildCardScene <xcat>/ <data>/cavarev.matrices.bin phantom/heart_pose.properties phantom/scenes/card.4dsp
```

```bash
phantom/run.sh cavarev.phantom.BuildBodyScenes <xcat>/ <data>/cavarev.matrices.bin phantom/heart_pose.properties phantom/torso_pose.properties phantom/scenes/
```

```bash
phantom/run.sh cavarev.phantom.RenderCombined phantom/scenes/ <data>/cavarev.matrices.bin <data>/phasedata_card.txt none phantom/out/card.bin
```

```bash
phantom/run.sh cavarev.phantom.BuildVolumes phantom/scenes/card.4dsp <data>/cavarev.matrices.bin <data>/phasedata_card.txt none 0.25 phantom/out/truth_card/
```

```bash
python3 phantom/make_release.py <data>
```

The last command collects images, filtered images, ground truth and centrelines in `release/`; it needs both
scenarios in `phantom/out` (`card.bin`, `cardbreath.bin`, `truth_card/`, `truth_cardbreath/`).

For CARDBREATH, replace `none` by `<data>/phasedata_breath.txt`. A fixed heart phase such as `0` gives a static
heart, and a list such as `1,20,39` at the end of `RenderCombined` renders only those views.
`RenderProjections` renders the arteries alone (path length in mm), `ExportCentrelines` writes their centrelines.

- Scenes are CONRAD 4-D spline files in CAVAREV world coordinates: `card.4dsp` (12 arteries), `heart.4dsp` and
  `torso.4dsp`. They contain XCAT surfaces and must not be published without permission.
- Images are float32, 133 x 960 x 960. `RenderCombined` gives density line integrals in g/cm2.

## Reconstruction with CONRAD

`ReconstructFDK` is an ECG-gated FDK built from CONRAD's own tools, for comparison with the Python code. It takes
raw or filtered images and writes a volume that `python -m cavarev score` reads.

```bash
phantom/run.sh cavarev.phantom.ReconstructFDK filtered release/cavarev_open_card.filtered.bin release/cavarev.matrices.bin release/phasedata_card.txt 0.9,0.25 phantom/out/card_gated.vol
```

Use `raw` with `*.images.bin` for CONRAD's cosine weighting, Parker weighting and ramp filter, and `none` instead of
`0.9,0.25` to use all projections. On CARD, with 256^3 voxels:

| Q3D | Python | CONRAD, same filtered images | CONRAD, from raw images |
|---|---|---|---|
| standard | 0.436 | 0.436 | 0.433 |
| gated | 0.635 | 0.635 | 0.629 |

With the same filtered images, both back-projectors agree to within one grey level.

## How it was matched to the original

Rohkohl's settings are not documented. They were recovered from the original data:

- **Heart** (`heart_pose.properties`): registration of the artery centrelines to CARD. The arteries follow the
  left-ventricle myocardium (Parzen motion field, sigma 8 mm); heart phase maps linearly to the XCAT states.
- **Torso** (`torso_pose.properties`): registration of ribs and sternum to an FDK reconstruction of CARD.
- **Anatomy** (`Anatomy.java`): 10 mm tissue around heart, liver and left diaphragm, body outline at the original
  XCAT size, diaphragm 8 mm higher, solid bones, gas only in the large intestine.
- **Breathing** (`Breathing.java`): heart, liver, left diaphragm, stomach and spleen move 20 mm down and 12 mm forward, with full inhale 0.4 of a cycle
  after full exhale. Full exhale is at 0.3 in `phasedata_breath.txt`.
- **Vessel contrast**: 12 times that of water, measured on CARD.

- **Arms**: raised by rotating XCAT's lowered arms about the shoulders; the pose was fitted to the side views of CARD.

Known differences: no airways and vessels in the lungs, slightly too little tissue at the shoulders.

## Licence

This code calls CONRAD, which is GPL-3.0. Programs built from the two together are covered by the GPL.
