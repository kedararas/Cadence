# Release notes

Newest release first. Copy the latest entry into the GitHub Release description
when you publish, and attach the platform installer/DMG as a release asset.

---

## v1.0.4 — macOS (Apple Silicon) + Windows

The release used for the revised CADENCE manuscript. It corrects how motion
correction was applied in v1.0.3 and adds batch tools. Both platforms are built
from the same app code. An internal batch-tools export labelled v1.0.4 (18 December
2026) predates the motion fix; replace it with this release.

**Install**

| Platform | Download | MATLAB Runtime R2025b |
|---|---|---|
| **macOS, Apple Silicon** (M1–M4) | `CADENCE-1.0.4-AppleSilicon.dmg` | install first — variant **macOS Apple silicon** |
| **Windows 10/11, 64-bit** | `CADENCE_Installer_Windows.exe` | downloaded by the installer if missing |

- **macOS:** install the free MATLAB Runtime R2025b
  (https://www.mathworks.com/products/compiler/matlab-runtime.html), open the DMG
  and drag **CADENCE** to Applications. The build is code-signed and notarized by
  Apple, so it opens normally.
- **Windows:** run `CADENCE_Installer_Windows.exe`; it installs CADENCE and, if
  needed, downloads the MATLAB Runtime R2025b. The installer is **not
  code-signed**, so Windows SmartScreen shows "Windows protected your PC" —
  choose **More info → Run anyway**.

**Changes since v1.0.3, apps and batch**

- **Motion correction (*results*, only with motion correction on):** it now runs
  on the raw frames, before drift removal.
  - **Before:** it ran after drift removal and filtering, which take out the
    tissue texture the tracker follows. SciMedia `.gsd` frames are also stored as
    changes from a background frame, and the background was not added back, so
    on those recordings it did not correct the motion.
  - **Test:** a public recording with a known 3 px motion added, APD80 error in
    frames (median / 95th percentile):
    - no correction: 110 / 129
    - v1.0.3 order, absolute frames: 19 / 131
    - new order, SciMedia-format frames without the background: 111 / 128
    - this release, SciMedia-format frames: 5 / 105. Large errors remain in some
      pixels.
    - for comparison, the exact added motion undone: 3 / 89, so most of the
      remaining large errors do not come from the tracking.
  - **Frame edges:** pixels moved in from outside the frame take the nearest edge
    value instead of 0.
  - In the app, motion correction is still **off by default**, and with it off this change
    does not affect the conditioned output. Use it for recordings that show
    motion with each beat. On recordings with almost no motion it can add error.
  - Recordings conditioned in v1.0.3 or earlier with motion correction on should
    be conditioned again.
- **Camera row noise (*results*, slightly, in every recording where the step
  runs):** light scattered from the heart is now taken out column by column before
  each row's offset is estimated. Before, where the usable background changed
  from one row to the next, a little scattered light was subtracted from the
  tissue and showed as a horizontal line in the maps (one rat recording: APD80
  +2.7 ms on two rows, CaTD80 +1.2 ms on one). A background pixel now counts only
  if there is background above and below it in its column.

**Changes since v1.0.3, batch tools** (`batch_extraction_helper/`)

- **Motion correction is on by default in the batch (*results*)**, in the window
  and in scripts; in the app it stays off. Turn it off with MOTION CORRECTION =
  NO, or `'ConditionOpts', struct('Motion', false)`. Resuming a folder processed
  without it redoes those recordings.
- **Motion setting recorded and checked.** Each conditioned file and the medians
  table say whether motion correction was used. A resumed run redoes recordings
  made with the other setting; files without the record count as not corrected.
- **Beat-linked motion measured.** The medians table gives how far the tissue
  moves with each paced beat, in pixels, measured on the raw frames whether or
  not correction is on. It does not change the data.
- **APD50 and APD80 alternans columns.** Concordance, the fraction of pixels with
  alternans > 15%, coverage and APD dispersion at both levels in every recording.
  The earlier columns use a level chosen per recording; they are now labelled
  "auto level" and `apd_level_v` gives that level. Their values are unchanged.
- **Periodic window** for APD/CaTD at fast pacing can be switched on in the batch
  window (off by default); the setting is recorded and checked on resume.
- **Several recordings at a time** (`'Workers'`, default 1), with the Parallel
  Computing Toolbox.
- **Hand-drawn tissue masks, one per experiment and camera (*results*, when
  used).**
  - **Why:** the adaptive SNR mask is a threshold, and scattered light from the
    heart passes it.
  - **Drawing:** `cadence_draw_masks` (the batch UI's DRAW TISSUE MASKS button)
    lists every experiment under the raw folder. An experiment is the folder
    holding the recording folders, as for the session polarity prior. It shows
    each camera's raw background frame, read straight from the raw files with
    nothing converted first. You draw one outline per experiment and camera, or
    record that a camera keeps the automatic mask.
  - **Running:** draw them all first, then run unattended. TISSUE MASK = DRAWN
    (REQUIRED), or `'UserMasks','require'`, refuses to start while any
    experiment camera has no mask, and lists the missing ones.
  - **Drift and moved hearts:** each recording's background frame is compared
    with the frame its mask was drawn on, using phase correlation confirmed on
    edge images.
    - **Drift** (a shift under 3% of the frame: 8 px at 256 px, 3 px at
      100 px) is followed: the outline moves with it (`MaskAlign`, default
      on). In the 3-experiment test data two experiments drifted 5–6 px
      between their two recordings.
    - **MOVED** covers a bigger shift, rotation, or another view, for example
      a heart repositioned after the cannula came off, or a knocked camera. It
      is listed **before the run starts**, marked `!n MOVED` in the drawing
      window, and logged as a WARNING. With REQUIRED the run waits until each
      such recording has its own mask.
  - **Records:** the medians CSV gains `Mask` (what was used) and `Mask_fit`
    columns, and the metrics file gets `cmos_all_data.user_mask`. Resume
    redoes recordings whose mask changed since they were extracted.
  - **Default:** `'use'`. With no mask files, the automatic masks are used as in
    v1.0.3.
- **Declared polarity (*results*):**
  - Each camera's orientation is now declared from its signal type: voltage
    inverted, calcium upright. Other options are INVERT / DON'T INVERT /
    DETECT.
  - Before, it was decided from each recording's data. At fast pacing the
    stimulus check can be confidently wrong (synthetic CL 40–55: 10 of 16
    checks), and an upside-down calcium gives negative Vm–Ca delays and short
    rise times.
  - The data check still runs and logs a confident disagreement.
  - Existing conditioned files that disagree are flipped and re-extracted.
- **Periodic-window durations:** an opt-in engine for APD/CaTD at fast pacing
  (`PeriodicWindow`). **Default off:** durations are measured as in v1.0.3 and
  in the apps.
- **APD spatial dispersion:** a new medians column, `apd_disp_v`. It was
  already computed by the substrate analysis but never exported.
- **alignImages:** the unused SURF method is removed. The intensity method the
  app uses is unchanged. The compiled app needs the same MATLAB Runtime
  components as v1.0.3, so a Runtime installed for v1.0.3 still works.
- **Packaging:** `export_source.sh --version` labels an internal export
  without changing `CITATION.cff`. The Windows build compiles from the
  release tag.

---

## v1.0.3 — macOS (Apple Silicon) + Windows

The first public release since v1.0.1. The v1.0.2 tag marked an internal batch-tools update and
had no public release; its changes are included here. Both platforms are built
from the same commit.

**Install**

| Platform | Download | MATLAB Runtime R2025b |
|---|---|---|
| **macOS, Apple Silicon** (M1–M4) | `CADENCE-1.0.3-AppleSilicon.dmg` | install first — variant **macOS Apple silicon** |
| **Windows 10/11, 64-bit** | `CADENCE_Installer_Windows.exe` | downloaded by the installer if missing |

- **macOS:** install the free MATLAB Runtime R2025b
  (https://www.mathworks.com/products/compiler/matlab-runtime.html), open the DMG
  and drag **CADENCE** to Applications. The build is code-signed and notarized by
  Apple, so it opens normally.
- **Windows:** run `CADENCE_Installer_Windows.exe`; it installs CADENCE and, if
  needed, downloads the MATLAB Runtime R2025b. The installer is **not
  code-signed**, so Windows SmartScreen shows "Windows protected your PC" —
  choose **More info → Run anyway**.

**Changes since v1.0.1, apps.** All three change extracted values (*results*).
Re-condition before combining results across versions.

- **Signal Conditioning, SVD denoising (*results*):** the default rank goes from
  8 to 15. On synthetic tissue with known APD, rank 8 exaggerated small
  (≤ 3 px) APD islands by about 7 ms and shrank an 8 px island by about 5 ms.
  Rank 15 kept island errors within about 3 ms, with no added noise away from
  the islands. The rank used is saved in `CAM<n>_svd_rank`.
- **Signal Conditioning, SVD denoising (*results*):** camera row noise is now
  removed (destriping, on by default). This is the per-row, per-frame CMOS
  offset that shows as horizontal stripes in frames and maps.
  - It is estimated from background pixels, which are found automatically.
  - Only the row-to-row part is subtracted, so fluorescence scattered from the
    heart into the background is not taken out of the tissue signal.
  - On test recordings it left no measurable APD or activation-time shift.
- **Signal Conditioning, motion correction (*results*, only with motion
  correction on):** the tracker's local normalization goes from 8 to 4 px.
  - Ground truth was a contraction added to an uncoupled recording.
  - At 8 px, about a third of the motion artifact stayed in bright,
    high-gradient regions (APD80 95th-percentile error 104 ms with 6 px motion).
  - At 4 px the error was 15 ms at the 95th percentile and 2 ms at the median.
  - Results on motion-free and real contracting-heart recordings were no worse.

**Changes since v1.0.1, batch tools** (`batch_extraction_helper/`; the apps
are unaffected unless stated)

- **Hybrid temporal filter:**
  - Conditioning runs at 100 Hz and stores a 50 Hz ensemble average alongside.
  - AP/Ca rise times and DF/RI/OI come from the 100 Hz data; every other
    metric comes from the 50 Hz data.
  - It is the batch UI default. The command-line default stays at the app's
    50 Hz.
  - A resumed run never mixes filters: files and rows made with another filter
    are redone.
- **Rhythm-aware extraction:**
  - Each recording is classified as paced, uncaptured or arrhythmia from its
    data. The file-name tag is used only as a hint.
  - Arrhythmia recordings get voltage DF/RI/OI and, optionally, phase,
    wavefront and rotor dynamics in a new Arrhythmia sheet.
  - Lost capture and conduction block are not counted as arrhythmia.
  - Overrides go in `cadence_rhythm_overrides.csv` or the UI's RHYTHM menu.
- **Polarity:** cameras judged only by signal shape take their session's
  orientation. When a calcium camera is present, the voltage polarity is also
  checked from the per-pixel Vm–Ca lag.
- **SVD:** the rank-15 default and the `Destripe` option (default on) match the
  app. Their provenance is saved as `CAM<n>_svd_rank` and
  `CAM<n>_destripe_rows`.
- **Masks option:** a user tissue mask per camera replaces the adaptive SNR
  mask, as a drawn ROI does in Feature Extraction.
- **Condition parser:** concentration-tagged drug files (for example
  `0.5uMIP`, `3uMIP`, `ISO100nM`) are now read as IP. Before, they had a blank
  condition and were summarized with baseline. VEH and OLDISO are now their
  own conditions, and there is a new `Concentration_nM` column.
  - Per-metric sheets no longer merge (and silently drop) conditions of one
    experiment.
- **Summary columns:**
  - ZT is derived from the labelled clock (lights on 06:00 by default).
  - Acquisition time comes from the raw header.
  - Batch CSVs are read with fixed text columns.
- **Robustness:**
  - A truncated secondary camera file no longer fails the whole recording.
  - The run stops with one clear message when the output disk is full, CSVs
    are written safely, and a recording whose metrics file exists is adopted
    rather than extracted again.
- **Metric labels:** per-beat APD and CaTD are now labelled as using different
  reference levels from the ensemble values.

**Other**

- The README cites the bioRxiv preprint.
- New `packaging/export_source.sh` builds a clean internal distribution folder.

---

## v1.0.1 — macOS (Apple Silicon) + Windows

Bug-fix release in the 1.0 series, and the first Windows build. Both platforms
are built from the same commit.

**Install**

| Platform | Download | MATLAB Runtime R2025b |
|---|---|---|
| **macOS, Apple Silicon** (M1–M4) | `CADENCE-1.0.1-AppleSilicon.dmg` | install first — variant **macOS Apple silicon** |
| **Windows 10/11, 64-bit** | `CADENCE_Installer_Windows.exe` | downloaded by the installer if missing |

- **macOS:** install the free MATLAB Runtime R2025b
  (https://www.mathworks.com/products/compiler/matlab-runtime.html), open the DMG
  and drag **CADENCE** to Applications. The build is code-signed and notarized by
  Apple, so it opens normally.
- **Windows:** run `CADENCE_Installer_Windows.exe`; it installs CADENCE and, if
  needed, downloads the MATLAB Runtime R2025b. The installer is **not
  code-signed**, so Windows SmartScreen shows "Windows protected your PC" —
  choose **More info → Run anyway**.

**Changes since v1.0.0** — two of these change extracted values (marked
*results*); re-condition or re-extract before combining results across versions.

- **Signal Conditioning (*results*):** ensemble-average outlier-beat rejection
  now uses a robust rule (RMS deviation > median + 3 × max(1.4826·MAD,
  0.10·median), applied from 4 beats). The previous mean + 3 SD rule could not
  reject a beat when 10 or fewer beats were available. Recordings with recurring
  abnormal beats get cleaner averages; clean recordings are unchanged.
- **Arrhythmia substrate (*results*):** alternans concordance, nodal lines and
  the risk map now take the alternans phase at the same APD level as the
  significance mask (the automatic level, APD50 at fast pacing). Previously the
  phase was always APD80, which could push the concordance ratio below its 0.5
  floor and over-call discordant alternans. The APD level used is saved as
  `apd_level`.
- **Signal Conditioning:** motion correction without a pacing channel no longer
  aborts the run; the polarity confidence is signed the same way for the
  stimulus and shape checks, with its source saved (`CAM<n>_polarity_source`);
  the SVD rank kept is saved (`CAM<n>_svd_rank`).
- **Feature Extraction:** image alignment now applies the same transform to the
  data as to the displayed image (the data stack previously got transposed
  translations); alternans panel labels corrected; the activation-time note now
  reads "50% crossing of the upstroke".
- **Conduction Velocity:** with auto-correct on, a valid manual pacing origin is
  no longer replaced by the auto-detected one; the engine label shows the engine
  actually used.
- **Running from source:** the Computer Vision Toolbox is no longer required;
  build output and hidden folders are kept off the MATLAB path at startup.

---

## v1.0.0 — macOS (Apple Silicon)

The release accompanying the CADENCE manuscript.

**Install**
1. Install the free **MATLAB Runtime R2025b** — choose release **R2025b**,
   variant **macOS Apple silicon**:
   https://www.mathworks.com/products/compiler/matlab-runtime.html
2. Open `CADENCE.dmg` and drag **CADENCE** to Applications.
3. Launch CADENCE.

The build is code-signed and notarized by Apple, so it opens normally.

*Apple Silicon only. Apple has discontinued Intel Mac support; an Intel build
can be produced on request — open an issue if you need one.*

**Analysis changes since v2026.1** — metrics extracted with earlier versions are
not directly comparable; re-extract before combining results across versions.

- **Conduction velocity:** the local polynomial gradient fit (polyfit) is now the
  default gradient estimator for the inverse-gradient method (lowest error across
  every geometry in the synthetic validation); interior-margin, support and
  planarity guards applied to the longitudinal/transverse fit.
- **Activation time:** sub-frame 50% upstroke (LAT50) used consistently as the
  duration reference, with guards against negative and out-of-window crossings.
  APD, repolarization, CaT duration and Ca decay shorten ~5 ms relative to
  earlier versions.
- **Calcium kinetics:** tau refit in the untransformed domain with a baseline
  term; Vm–Ca delay now requires a voltage and a calcium camera and reports a
  signed delay; rise time rewritten.
- **Alternans:** sub-frame repolarization/decay crossings in the 3-D paths,
  trough-referenced calcium baseline, and a corrected APD-gradient border in the
  arrhythmia substrate.
- **Arrhythmia dynamics:** sign-aware phase-singularity de-duplication with an
  opposite-sign guard; spectral DF refined to sub-bin precision.
- **Feature Extraction:** raw-referenced alternans, headless batch runner.
- **Interface:** representative-signal axis labelled Time (ms); calcium traces
  drawn black dashed.

**Validation.** Metrics were compared against blinded manual marking by three
observers (2382 APD80 pairs, 15 hearts) and, for dominant frequency, against the
pacing stimulus channel (88 paced recordings, 83 hearts).

---

## v2026.1 — macOS (Apple Silicon + Intel)

CADENCE is an end-to-end toolkit for processing and analyzing cardiac
optical-mapping recordings (transmembrane voltage and intracellular calcium):
data conversion, signal conditioning, feature extraction (activation, APD,
conduction velocity, calcium kinetics, alternans, arrhythmia/rotor dynamics),
visualization, and analysis. No MATLAB license required.

Both macOS builds are **code-signed and notarized by Apple** — they open
normally, no Gatekeeper warning.

**Pick the build for your Mac, and install the matching MATLAB Runtime R2025b**
(free, no license — choose release **R2025b** on the download page):
https://www.mathworks.com/products/compiler/matlab-runtime.html

| Your Mac | Download | MATLAB Runtime variant |
|---|---|---|
| **Apple Silicon** (M1/M2/M3/M4) | `CADENCE-AppleSilicon.dmg` | R2025b — **macOS Apple silicon** |
| **Intel** | `CADENCE-Intel.dmg` | R2025b — **macOS Intel** |

*(Not sure? `CADENCE-Intel.dmg` also runs on Apple Silicon via Rosetta 2, but the
Apple Silicon build is faster on M-series Macs.)*

**Install**
1. Install the matching **MATLAB Runtime R2025b** (table above).
2. Open the DMG for your Mac, drag **CADENCE** to Applications.
3. Launch CADENCE.

**Requirements:** macOS (Apple Silicon or Intel); 16 GB RAM minimum (32 GB
recommended); SSD strongly recommended. Full system requirements and usage:
https://kedararas.github.io/Cadence/

**Notes**
- Windows and Linux builds are planned and will be released separately.
- Recordings are large; ample RAM and an SSD are recommended.

**License:** MIT — © 2026 Kedar Aras (ARAS Lab). Bundled third-party components
and the MATLAB Runtime retain their own licenses (see the repository).
