# Phantom generation

Glue code that renders the XCAT coronary arteries with [CONRAD](https://github.com/akmaier/CONRAD)'s
OpenCL append-buffer renderer (Maier et al. 2012, see the main README), using the original CAVAREV
projection matrices, detector and heart phases.

## Setup

1. Check out CONRAD to `CONRAD/` in the repository root and apply the fixes:
   `git -C CONRAD apply ../phantom/conrad.patch`
2. Java 11 or newer (`JAVA_HOME`, default is Homebrew's `openjdk@17`).
3. On Apple Silicon, put JOCL 2.6.0 into `phantom/lib/`: `jocl`, `gluegen-rt` and their
   `natives-macosx-universal` jars from <https://jogamp.org/deployment/maven/>. CONRAD ships JOCL 2.2.4,
   which has no arm64 build. Other systems need the natives jar for their platform instead;
   `run.sh` never uses CONRAD's own JOCL jars. Only macOS has been tested.
4. The XCAT/NCAT 2.0 files (`artery_tree.nrb`, `heart_base*.nrb`). They are licensed separately and are
   not part of this repository.

## Use

```bash
phantom/run.sh cavarev.phantom.BuildCardScene <xcat dir> <cavarev.matrices.bin> phantom/pose.properties phantom/scenes/card.4dsp
```

```bash
phantom/run.sh cavarev.phantom.RenderProjections phantom/scenes/card.4dsp <cavarev.matrices.bin> <phasedata_card.txt> phantom/out/card_vessel.bin
```

```bash
phantom/run.sh cavarev.phantom.ExportCentrelines phantom/scenes/card.4dsp <cavarev.matrices.bin> phantom/out/states.csv
```

- The scene is a CONRAD 4-D spline file: 12 arteries (2 right, 10 left), 27 heart states, CAVAREV world
  coordinates. The heart phase of each projection is set when rendering.
- Projections are float32, 133 x 960 x 960, and hold the path length through the arteries in mm. There is
  no body background yet.

## How it was matched to the original

Rohkohl's heart placement and artery motion are not documented. They were recovered from the original data:

- **Pose** (`pose.properties`): registration of the artery centrelines to the CARD data.
- **Motion**: the arteries follow the left-ventricle myocardium through CONRAD's Parzen motion field with
  sigma 8 mm. This agreed best with the CARD images among the surfaces and widths tried.
- **Timing**: heart phase maps linearly to the XCAT states, with state 0 at phase 0.

CONRAD's spline kernel (`evaluate3DTextureInterp`) reads heart state `31 t - 2` instead of `26 t` for a
27-state scene and does not close the cycle. `SceneFile` corrects for this; CONRAD itself is unchanged there.

## Licence

This code calls CONRAD, which is GPL-3.0. Programs built from the two together are covered by the GPL.
