# Batch feature extraction (headless)

Re-runs the Feature Extraction pipeline on every conditioned recording under
an input parent folder (any depth of sub-folders) without the app UI, writes
the `*-metrics.mat` files the other CADENCE modules consume into the same
relative folders under an output parent folder, and builds one Excel workbook
of per-recording metric medians grouped by experiment and by ZT.

```
input_root/ZT2_8am/R2/05-Rat-R2-20250511-8AM-Baseline-200ms-3v.mat
        -> output_root/ZT2/R2/05-Rat-R2-20250511-8AM-Baseline-200ms-3v-metrics.mat
           (a folder named ZT<n>_anything is written as ZT<n>; pass 'NormalizeZT', false to mirror names exactly)
output_root/cadence_recording_medians.csv      one row per recording (appended after every file)
output_root/CADENCE_median_summary.xlsx        Recordings | By experiment | By ZT | one sheet per metric | README
output_root/CADENCE_median_summary_*.csv       CSV copies of the three tables
output_root/cadence_batch_log.txt              timestamped log
```

## Run

Generic form, any study: supply the input parent folder and the output parent
folder.

```matlab
addpath('batch_extraction_helper');
T = run_cadence_batch('/path/to/conditioned_root', '/path/to/metrics_root');
T = run_cadence_batch(in, out, 'Folders', {'ZT2_8am/R2'});   % one sub-folder (and everything below it)
T = run_cadence_batch(in, out, 'DryRun', true);              % list what would run
```

From a shell (no desktop needed):

```bash
/Applications/MATLAB_R2025b.app/bin/matlab -nodisplay -batch "addpath('batch_extraction_helper'); run_cadence_batch('/in', '/out')"
```

`run_g1_rat_batch.m` is the same call pre-filled for the G1 rat study; edit
`TEST_FOLDERS` there (`{}` = whole study). The run is
resumable: recordings already listed in the medians CSV whose metrics file
exists are skipped, so a long run can be interrupted and restarted. Use
`'Resume', false` to force re-extraction. `'DryRun', true` lists what would be
processed. Files are written to a `.part` name and renamed on completion, so
an interrupted save never leaves a truncated `-metrics.mat`.

## From raw camera files: convert, condition, extract

`run_cadence_pipeline` runs all three modules headlessly, starting from the
raw camera files. Every folder under the raw parent folder (any depth) that
holds `.tif` volumes or SciMedia `.gsh/.gsd` pairs is one recording (the Data
Conversion app's rules: the files are its cameras in directory order, or, for
legacy folders where every file ends in a camera letter A-D, one recording per
letter-stripped name). Each recording is converted, conditioned with the
Signal Conditioning app's default settings, plus motion correction, and
extracted in turn.

```
raw_root/ZT2_8am/R2/05-Rat-R2-20250511-8AM-Baseline-200ms-3v/01_voltage.gsh  (+.gsd, 02_calcium.gsh ...)
        -> processed_root/converted/ZT2_8am/R2/05-Rat-R2-20250511-8AM-Baseline-200ms-3v.mat
        -> processed_root/conditioned/ZT2_8am/R2/05-Rat-R2-20250511-8AM-Baseline-200ms-3v-conditioned.mat
        -> metrics_root/ZT2/R2/05-Rat-R2-20250511-8AM-Baseline-200ms-3v-metrics.mat
processed_root/cadence_conditioning_log.csv    one row per conditioned recording: format, cameras,
                                               frames, frame rate, pacing found, polarity decision per
                                               camera, conditioning QC flags, stage errors, time
metrics_root/...                               medians CSV, workbook, log, excluded list as above
```

```matlab
addpath('batch_extraction_helper');
T = run_cadence_pipeline('/path/to/raw_root', '/path/to/processed_root', '/path/to/metrics_root');
T = run_cadence_pipeline(raw, proc, met, 'Folders', {'ZT2_8am/R2'});   % one sub-folder first
T = run_cadence_pipeline(raw, proc, met, 'DryRun', true);              % list recordings and what exists
```

```bash
/Applications/MATLAB_R2025b.app/bin/matlab -nodisplay -batch "addpath('batch_extraction_helper'); run_cadence_pipeline('/raw', '/processed', '/metrics')"
```

`cadence_pipeline_ui` opens a window for the same run, laid out like the
other CADENCE modules: SELECT buttons for the raw, processed and metrics
folders, a list of the raw folder's sub-folders to restrict the run (none
selected = whole tree), the Signal Conditioning dropdowns with their defaults,
the field of view, the run options (dry run, resume, re-condition,
re-convert, keep converted files, RHYTHM: AUTO / ALL PACED / ALL ARRHYTHMIA,
arrhythmia dynamics on/off), a
RUN button, a STOP button that ends the run after the current recording, and
a console that echoes every batch log line. If the processed or metrics
folder is left empty, `<raw folder>_processed` and `<raw folder>_metrics`
next to the raw folder are used.

The window's TEMPORAL FILTER defaults to **HYBRID 100/50**: the data are
conditioned at [0, 100] Hz and a [0, 50] Hz ensemble average is kept as well.
AP/Ca rise times and DF/RI/OI then come from the 100 Hz data, which the 50 Hz
filter slows and smooths, and every other metric from the 50 Hz data, which
keeps repolarization-based metrics at their 50 Hz noise level. The medians
`Filter` column reads `hybrid 100/50 Hz`. It needs ensemble averaging. Pick a
single band (e.g. `[0, 50]`) and MOTION CORRECTION = NO to reproduce the app's
defaults exactly. A conditioned file
made this way holds the 100 Hz stacks, so opening it in the apps gives
100 Hz results.

Conditioning reproduces the app's EXECUTE SIGNAL CONDITIONING with its
dropdown defaults, in the app's stage order: SNR map, motion correction (on by
default here, off in the app; on the raw frames), drift correction, SVD
denoising (rank 15, 5 x 5 binning fallback; rank 8 before 2026-12), temporal filter [0, 50] Hz,
normalization, polarity check (post-stimulus deflection, shape fallback),
ensemble averaging on `analog1` (auto-detected beats when there is no pacing
channel), SNR >= 2 tissue mask, `conditioned` stamp and QC log. Spatial
binning is off, as in the app. Change any of these with
`'ConditionOpts'` (fields `Drift, SVD, SVDRank, Binning, BinSize, FilterHz,
LowBandHz, Motion, Normalize, Ensemble, MaskFloor`, see `cadence_condition_data.m`;
the hybrid is `struct('FilterHz', 100, 'LowBandHz', 50)`; the command-line
default stays the app's single [0, 50] Hz band).
Extraction uses the per-camera adaptive SNR mask and the ensemble beat, as
described below; `'ExtractOpts'` passes through (FOV_mm etc.). `.tif`
recordings carry no frame rate; `'SamplingHz'` supplies it (default 1000 Hz,
the app's field default). `.gsh` headers always carry it.

The run is resumable at every stage: a recording already in the medians CSV
with its metrics file is skipped; one with a conditioned file is only
re-extracted; one with a converted file is only re-conditioned. A recording
conditioned or extracted with a different temporal filter than the run asks
for is re-conditioned and re-extracted rather than skipped, so one medians
table never mixes filters (files from before the filter was recorded count as
single-band). The same holds for the motion-correction setting (files from
before it was recorded count as not corrected) and for the duration window
(fixed or periodic). `'Resume',
false` re-extracts everything from the conditioned files, `'Recondition',
true` rebuilds the conditioned files from the converted ones (use this after
changing `ConditionOpts`; a conditioned file is never conditioned again),
`'Reconvert', true` starts over from the raw files. A partial re-run
(`'Folders'` with any of these) replaces its own rows in the CSVs and keeps
the others. `'SaveConverted', false` skips writing the converted files if
disk is short; re-conditioning then reads the raw files again.

Every recording is extracted with the metric set its rhythm calls for (see
*Paced and arrhythmia recordings* below). A conditioning
stage that throws fails the recording (nothing saved, `FATAL` in its row;
`'StrictConditioning', false` saves and extracts anyway, as the app would).

The conditioned tree is exactly what `run_cadence_batch(<processed_root>/conditioned,
<metrics_root>)` re-extracts, so the last stage can be re-run on its own.

### Motion correction and beat-linked motion (v1.0.4)

Motion correction is **on by default** in the batch, in the window and in
scripts; the app's own default is off. Turn it off with MOTION CORRECTION = NO,
or `'ConditionOpts', struct('Motion', false)`. It adds several minutes per
camera to a 4000-frame recording. Recordings made without it are redone when a
folder is resumed, so one table never mixes the two. On 25 paced rat recordings
it lowered the local variation of the duration maps in 48 of 49 camera views;
on tissue that barely moves (slice, wedge) it can add a little error. Whether it is on or off, the batch
measures how far the tissue moves with each paced beat, on the raw frames
(`cadence_beat_motion`), and writes it to the medians table and the Recordings
sheet:

| Column | Meaning |
|---|---|
| `Motion` | `not corrected`, `corrected`, or `requested, not applied` (no beat found); empty = not recorded |
| `Motion_px` | peak displacement within the beat, in pixels, camera that moves most |
| `Motion_ratio` | that peak divided by the displacement before the stimulus |
| `Motion_cams` | the same for every camera |

It is a measurement only: it never switches the correction on or off. Judge by
the pixels. On seven test recordings the still ones (slice, wedge, VT) read 0.06 px
or less and the moving whole hearts 0.18–0.48 px; the ratio overlapped. Use
one setting for the whole study. In the one VT recording tested (0.06 px),
correction left DF unchanged but raised RI and OI by about 0.1 and halved the
number of phase singularities, so never mix settings in arrhythmia results. Recordings without a stimulus are not measured.

### Fast pacing: periodic window (v1.0.4)

`'ExtractOpts', struct('PeriodicWindow', true)`, or the Periodic window box,
reads durations past the end of the beat window as one period of a repeating
beat (see `window_duration`). Off by default; `Duration_window` records it.

### Several recordings at a time (v1.0.4)

`'Workers', 4`, or RECORDINGS AT A TIME in the window, processes that many
recordings at once. It needs the Parallel Computing Toolbox; without it the run
goes one at a time and says so. Each recording needs its own memory, so start
low and watch the memory use. The shared tables are written by the main process
only. STOP lets the recordings already running finish.

## Hand-drawn tissue masks (v1.0.4)

The adaptive SNR mask is a threshold, and scattered light from the heart
passes it. A hand-drawn outline decides which pixels image tissue. The heart
stays mounted through an experiment, so **one outline per experiment and
camera** covers all of its recordings. An *experiment* is the folder that holds
the recording folders (`raw_root/ZT2_8am/R2/<recording>/` → `ZT2_8am/R2`), the
same unit as the session polarity prior.

**Each slice is its own experiment**, even when slices of one heart and time
point share a folder. A slice tag in the recording name is added to the key:
- a numbered slice, `CS2`, `CS_2` or `Slice2` (any case):
  `…_Human12_D0_CS2_1000ms_3v` in `4-30-2026-Human-D0/` → experiment
  `4-30-2026-Human-D0/CS2`. A test folder of 26 human recordings gives 2
  experiments (CS1: 12, CS2: 14);
- a culture chamber, `M2Ch5` or `Ch5`: `…_D6_CT26_Pig2C2_M2Ch5_2000ms_3v` in
  `Pig1C2_CT26_CS_D6/` → `Pig1C2_CT26_CS_D6/M2Ch5`. The same slice at another
  culture time sits in another folder, so it is another experiment, which is
  right because it was re-mounted.

The tag is read from the recording name, not the folder name.

**Draw them all first, then run unattended.** Drawing takes a few minutes per
experiment. Each recording takes minutes to convert, condition and extract, so
pausing the batch for every experiment would keep someone at the computer for
the whole run.

```matlab
cadence_draw_masks(raw, proc, 'Cams', [1 2]);   % or the UI's DRAW TISSUE MASKS button
cadence_batch_pipeline(raw, proc, met, 'UserMasks', 'require', ...);   % UI: TISSUE MASK = DRAWN (REQUIRED)
```

- **Window.**
  - The list has one line per experiment and camera: `[x]` drawn, `[a]`
    automatic chosen, `[ ]` not yet, `+n` = recordings with their own mask.
  - The image is the camera's raw background frame, read from the raw files
    (only the header and one frame), so nothing has to be converted first. It
    shows no maps and no SNR mask.
  - The tools are Add/Subtract (freehand or polygon), Undo, Clear, Copy from
    the previous camera, and Use automatic mask.
  - "Check all recordings" shows the outline on every recording of the
    experiment, where the batch will place it.
- **Files**, in `<processed_root>/masks/` (`cadence_user_masks` describes the
  fields):
  - `<experiment>/CAM<n>_tissue_mask.mat` (+ `.png` preview): the experiment's
    mask.
  - `<experiment>/recordings/<recording>/CAM<n>_tissue_mask.mat`: one
    recording's own mask. It wins over the experiment's.
  - `previous/`: replaced files, time-stamped. Nothing is overwritten.
  - `mask_index.csv`: every mask file.
- **`UserMasks`:**
  - `'use'` (default): cameras with a mask file use it; others keep the
    adaptive mask. With no files the run is identical to v1.0.3.
  - `'require'`: the run does not start while an experiment's voltage or
    calcium camera has no file, and it lists them.
  - `'off'`: the adaptive mask everywhere.
- **Drift and moved hearts (or a moved camera).** Each recording's background
  frame is registered to the frame its mask was drawn on, by phase
  correlation. The result is confirmed on edge images (gradient magnitude),
  which must match after the shift (r ≥ 0.9, and better than before). Plain
  intensity correlation stays about 0.99 whatever the position, so it cannot
  confirm a shift.
  - **Drift**, a shift under 3% of the frame (8 px at 256 px, 3 px at 100 px),
    is followed: the outline moves with it by whole pixels (`MaskAlign`,
    default on). A few pixels at the edge do not matter; the outline's job is
    to keep the scattered-light halo out. In the 3-experiment test data two
    experiments drifted 5–6 px between their two recordings (edge r 0.81 →
    0.97 after the shift).
  - **MOVED** is a bigger shift, a rotation, or another view: a heart
    repositioned after the cannula came off, or a knocked camera. The outline
    is not moved. It is reported three times:
    - before the run starts, with every MOVED recording listed;
    - in the drawing window, as `!n MOVED` on the experiment's line;
    - in the log, as a WARNING, and in `Mask_fit`.
  - With `'require'`, the run waits until each MOVED recording has its own
    mask: pick it in the window, choose "this recording only", draw, Save.
  - Tested on synthetic moves: 12 and 25 px shifts, an 8° rotation, and a 4 px
    shift on a 100 px frame were all flagged; 5 px at 256 px and 2 px at
    100 px were followed.
- **Medians columns.**
  - `Mask` records what was used, e.g. `CAM1 drawn exp 2026-12-18 10:21:07;
    CAM2 auto exp 2026-12-18 10:22:40`, or `adaptive`.
  - `Mask_fit` records the frame correlation, the shift, and whether the
    outline was moved. `CHECK` marks a recording to look at.
  - The metrics file carries the same in `cmos_all_data.user_mask`.
- **Resume** redoes a recording whose mask changed since it was extracted: a
  mask drawn, redrawn or removed, or `UserMasks` switched.

## Cardiac maps as PDF

`'SaveMapsPDF', true` (a checkbox in the window) also writes
`<metrics_root>/<rel>/<name>-maps.pdf` for every extracted recording: the map
windows the Feature Extraction app pops up and saves after EXTRACT FEATURES,
one page per feature and camera in the app's order (activation, APD,
repolarization, AP rise, CV with propagation arrows, V-Ca delay, CaTD, Ca
decay, Ca rise, Ca tau, the batch-only APD50 / CaTD50, DF / RI / OI,
alternans substrate panels), each with the map over the camera image on the
app's robust colour scale, histogram, representative trace and statistics.
Pages are rendered headlessly (raster, like the app's PDF); the option works
with `run_cadence_pipeline`, `run_cadence_batch` and
`cadence_recompute_medians`, and the PDF path is recorded in the `Maps_pdf`
column of the medians CSV. On a resumed run, recordings already extracted but
without a PDF get one rendered from their saved metrics file, without
re-extraction; `cadence_recompute_medians(metrics_root, 'SaveMapsPDF', true)`
does the same for a whole existing metrics tree (about 15 s per file to load
plus a few seconds to render). `cadence_maps_pdf(metrics_struct, pdf_file)`
renders one recording.

## ZT, acquisition time and disk space

**ZT and acquisition time** come from the file label
(`cadence_parse_recording_name`). An explicit label wins: a `ZT<n>` folder, or
`ZT<n>` / `CT<n>` in the file name. Otherwise ZT is derived from the clock in
the label, ZT = clock hour − lights-on (mod 24), with lights on at 06:00 by
default (`'LightsOnHour'`): 8AM → ZT2, 12PM → ZT6, 4PM → ZT10, 8PM → ZT14,
12AM → ZT18, 4AM → ZT22. `ZT_source` records which. `Clock` is the labelled
clock and `Acquired` the labelled date and time (`2025-11-10 08:00`); this is
the nominal time in the label, not the camera's own time stamp. Both the
hyphen form (`26-Rat-R5-20251110-8AM-IP-90ms-4v`) and the older underscore
form (`41_11_11_2025_Rat_WH_12pm_R7_IP_..._175ms_4v`) are read. Rows already
in the CSVs are refilled from their file names on the next run.

`Acquired_camera` is the camera's own time stamp for each recording
(`2025-12-08 20:45:39`). `cadence_batch_pipeline` reads it from the raw
header alone (`cadence_acquisition_time`: the `Date created` line of a `.gsh`
file, or the TIFF DateTime tag), about a millisecond per recording, with no
conversion; rows of recordings already extracted are filled too. It needs the
raw folder to be reachable when the pipeline runs, and it is the acquisition
computer's clock. The batch reads its CSVs back with fixed column types
(`cadence_read_table`), so time-stamp columns are not reinterpreted.

The per-camera table (`cadence_camera_medians.csv`) also carries `Clock`,
`Acquired` and, on the calcium camera's row, the pair metrics **Vm-Ca delay**,
**Ca-AP coupling** and **Ca-AP in-phase fraction**.

**Disk space.** A save to a full disk fails inside MATLAB with "Unable to
write to file … because it appears to be corrupt" or "No space left on
device". The batch now checks the free space before every converted,
conditioned and metrics file and **stops the run** with one clear message when
it is short (`cadence_require_space`); nothing half-written is left behind.
The CSVs are written through `cadence_write_table` (temporary file, then
rename), so a full disk can no longer truncate the medians table to 0 bytes.
If the medians CSV is lost anyway, a resumed run **adopts** every recording
whose `-metrics.mat` exists: its medians are read from the saved file (about
10–20 s) instead of extracting it again. Budget roughly 2 GB per conditioned
file and 2.5 GB per metrics file (4 GB for an arrhythmia recording) at
256 × 256 × 4000; the converted copies add about 0.65 GB each and can be
skipped with `'SaveConverted', false` (UI: untick *Keep converted files*).

## Paced and arrhythmia recordings

Each recording is classified from its own data before extraction
(`cadence_extract_features`, RHYTHM), because file-name tags are not always
right:

- **Stimulus present** (a regular train on `analog1`): the voltage dominant
  frequency is compared with the pacing rate. Within max(5%, 0.55 FFT bin) is
  1:1 capture, so the recording is **paced**. Within 15% it is also **paced**
  if the signal is organized (OI >= 0.5) and the file name does not say
  arrhythmia: 5% is finer than the frequency resolution of a few-second
  recording at slow pacing, and alternans broadens the peak. Beyond that,
  arrhythmia needs evidence: a DF above the pacing rate (the tissue outruns
  the drive), a disorganized signal (OI < 0.5), or a file-name arrhythmia tag
  is **arrhythmia**. What is left, an organized signal slower than the
  stimulus, is 2:1 block or lost capture and is **uncaptured**: the heart is
  not being driven, but it is not in arrhythmia.
- **No stimulus**: an irregular rhythm (beat-interval CV of the tissue-mean
  trace > 0.15, or median OI < 0.35) is **arrhythmia**. A regular one cannot
  be told from sinus rhythm by the data alone: it is **arrhythmia** if the file
  name carries an arrhythmia tag, otherwise **paced** (sinus/spontaneous).

Paced recordings get every metric: voltage activation, rise, repolarization,
APD80 and APD50, local CV (FOV), alternans and DF/RI/OI; calcium Vm-Ca delay
(dual mapping), rise, decay, CaTD80 and CaTD50, tau and alternans.
Uncaptured recordings get the paced metric set and stay in the paced sheets,
labelled `uncaptured` in the `Rhythm` column so an analysis can drop them;
they are never counted as arrhythmia.
Arrhythmia recordings get voltage only: DF/RI/OI, then the phase movie,
wavefront dynamics and phase-singularity/rotor dynamics, computed as the
Feature Extraction app does and stored in the same `ep_metrics` fields, so
Signal Analysis plays them. With the hybrid filter, DF/RI/OI use the 100 Hz
data and phase, wavefronts and rotors the 50 Hz band (the band of Fig 5).
The wavefront and rotor tracking takes about 5-7 min per 4000-frame
recording. To leave it out, untick **Arrhythmia dynamics** in the UI
(`ExtractOpts.ArrDynamics = false`). Arrhythmia recordings are then still
classified and get DF/RI/OI. Their wavefront and rotor columns stay empty, and
`Rhythm_basis` says `arrhythmia dynamics skipped`. A later run with the
dynamics on redoes those recordings, even with Resume.

The medians CSV records `Rhythm`, `Capture`, `Rhythm_basis` (the numbers
behind the decision, plus a NOTE when the file name disagrees) and
`Name_tag`. Arrhythmia recordings get their per-recording dynamics
(wavefronts per frame, tracked wavefronts and PS per second, fractionation /
collision / termination / breakthrough / reentry rates, PS lifespan, stable
rotors, longest rotor, time with a rotor) in the workbook's **Arrhythmia**
sheet; every other sheet summarizes the paced and uncaptured recordings. The
alternans onset analysis uses the class only where its own rules (file tag,
DF above the pacing rate, lost capture with OI < 0.5) cannot judge a
recording; the class never turns an organized, blocked or uncaptured
recording into an arrhythmia.

To overrule the classification for particular recordings, put
`cadence_rhythm_overrides.csv` (columns `File`, `Rhythm` = paced | arrhythmia)
in the metrics folder. The UI's RHYTHM menu forces one set for the whole run.
The old behaviour (skip tagged recordings) is still available with
`'ExcludePattern'`, which now defaults to `''`.

### Polarity of arrhythmia and unpaced recordings

Without a usable stimulus, conditioning can only judge polarity from signal
shape, which is unreliable for near-sinusoidal VT (it inverted the Fig 5
voltage). Two safeguards, in order:

1. **Session prior** (`'SessionPolarity'`, default on). Polarity is set by the
   dye and the optics, not by the rhythm, so within one experiment folder
   (the folder that holds the recording folders, e.g. `ZT2_8am/R2`) each
   camera keeps the orientation its stimulus-based checks found. Every
   camera's decision is logged in `<processed>/cadence_polarity_log.csv`. A
   camera whose own check fell back to shape takes the session's orientation
   when at least 2 paced recordings of that camera agree (>= 90%; source
   `session`). Tagged arrhythmia recordings are processed last in their
   folder so the prior exists; a recording oriented before its session had a
   prior is corrected (conditioned file flipped and re-saved) and
   re-extracted at the end of the run. Works for any rig, including
   voltage-only multi-camera rigs.
2. **Vm-Ca timing** (dual mapping, no session prior). Calcium must follow
   voltage by a few ms; the median over pixels of each pixel's correlation
   with calcium at -2 to +15 ms decides, and only when decisive (r >= 0.3,
   leading by >= 0.2; source `vm-ca lag`). The pipeline passes the camera
   roles (`VoltageCams` / `CalciumCams` in `ConditionOpts`).

A camera with neither keeps the shape decision; its `*_polarity_source` and
confidence are in the conditioned file and the polarity log for review.

## Analysis sheets

Besides the medians, the workbook carries three derived sheets (also written
as CSV):

- **Alternans onset** (one row per ZT × experiment × condition): the longest
  CL at which voltage and calcium alternans appear (`Onset_CL_V`,
  `Onset_CL_Ca`), which came first, the concordant → discordant → arrhythmia
  transition with the CL of each step, the functional refractory period
  (shortest CL still at 1:1 capture), and the same onsets read from the
  file-name tags (`Alternans`, `Dis`, `Arrhythmia`) for comparison. Criteria:
  alternans present when ≥ 10 % of tissue pixels have ratio > 0.10 and
  p < 0.05 and this also holds at the next shorter CL; discordant when the
  concordance ratio < 0.80; arrhythmia from the file tag, or from the metrics
  when the voltage DF exceeds the pacing rate by more than 15 % (the tissue is
  no longer driven by the stimulus; ratios below 1 are block, not arrhythmia),
  or when capture is lost with OI < 0.5. The per-recording sheet names the
  criterion that fired. Thresholds are options of `cadence_alternans_onset`.
- **Alternans per recording**: the classification behind it, one row per
  recording with its state string.
- **Circadian cosinor**: for every metric (per-experiment value at a reference
  CL, default 150 ms Baseline) and every onset measure, a 24 h cosinor fit
  (mesor, amplitude, acrophase, R², F-test p). Change the reference CL with
  `cadence_build_summary(..., 'RefCL', 125)`.

`cadence_recompute_medians(output_root)` rebuilds the CSV and workbook from
saved metrics files without re-extracting (about 15 s per file), for use after
editing the metric list or the analysis rules.

## What is computed, and how it matches the app

`cadence_extract_features` is a line-for-line port of the app's private
extractors (`extract_apd`, `extract_rise_time`, `extract_tau`,
`extract_v_c_delay`, `extract_cv`, `extract_act_time`, `extract_alternans`,
`extract_arr_complexity`, `extract_combo_masks`, `despeckle_act_map`) driving
the same shared helpers (`compute_lat_50`, `conduction_velocity`,
`analyzeAPAlternans`, `analyzeCaTransientAlternans`,
`assess_arrhythmia_substrate`, `cardiacSpectralMetrics`, `create_snr_mask`,
`extract_beat_frames`, `normalize_data`). Output cell layouts
(`ep_metrics.<field>{camera, slot}`) are identical to the app's, and
`window`, `data_masks`, `FOV` are written as `compile_data` writes them.

Settings reproduce the app's batch defaults on the lab's dual-camera rig
(these are also what the existing metrics files on the drive were made with):

| Setting | Value |
|---|---|
| Analysis window | ensemble-averaged beat (`CAM<n>_average`); no window drawn |
| Mask | adaptive SNR mask per camera, `create_snr_mask(snr, [], true)` |
| CAM1 (voltage) | LAT (50 % upstroke), APD80, repolarization 80 %, rise 20–90 %, local CV (inverse gradient, FOV 20 mm) |
| CAM2 (calcium) | V–Ca delay, CaTD80, decay time 80 %, rise 20–90 %, tau fit 90 %→20 % plus model-free 1/e |
| Alternans | AP alternans on CAM1, Ca alternans on CAM2, combined substrate; beats from `analog1` |
| DF / RI / OI | CAM1 (voltage) over the full record |
| Representative pixel | image centre |

Change any of these through `ExtractOpts` (see the header of
`cadence_extract_features.m`). One deliberate addition beyond the app's
output: APD50 and CaTD50 maps are stored as `ep_metrics.apd50_data` and
`ep_metrics.ca50_data` (same 6-slot layout, same engine as APD80; option
`ExtraAPDLevels`, pass `[]` to omit). The app's own fields are unchanged.
Arrhythmia recordings run the arrhythmia-dynamics stages instead (see
*Paced and arrhythmia recordings*).

Parity with the app was checked two ways: (1) `mv_reextract_check` between an
app-produced metrics file and the headless output of the same recording gives
bit-identical activation, APD, repolarization, CaTD and Ca decay-time maps
and identical CV medians (the rise-time, tau, V–Ca delay and alternans maps
differ only because those algorithms were rewritten after the app file was
made); (2) a line-level diff of each ported extractor against the app source
shows the computational lines are identical. To re-check on a recording
extracted by the current app build, run BATCH PROCESSING in the app on that
one file into a scratch folder, then:

```matlab
mv_reextract_check('/scratch/<name>-metrics.mat', '/metrics_root/ZT2/R2/<name>-metrics.mat')
```

Every field should report "identical". If the app's extractors are edited,
port the change here too and repeat.

## Spreadsheet columns

Every value is the median over finite pixels of the masked map for that
recording. Definitions are in `cadence_metric_labels.m` and on the README
sheet of the workbook. Conduction velocity is pooled over the tissue interior
(8 px erosion), the same gate Signal Analysis and the Conduction Velocity
module apply; two CV columns are given. Both are the inverse-gradient method
(v = ∇T/‖∇T‖²) and differ only in how ∇T is estimated: the map saved by Feature
Extraction uses finite differences, the recomputation uses a local polynomial
gradient fit (polyfit), the CV module's default estimator.

Column labels reused from the previous Python summary (`extract_medians.py`)
are unchanged: Activation time (V) [ms], APD (V) [ms], Repolarization time (V)
[ms], AP rise time (V) [ms], Voltage-Ca delay [ms], Ca transient duration
[ms], Ca decay time [ms], Ca rise time [ms], Ca decay tau [ms], Dominant
frequency (V) [Hz], Regularity index (V), Organization index (V), APD spatial
gradient (V), APD restitution slope (V), APD alternans ratio (V), AP amplitude
ratio (V), Alternans phase (V).

Renamed or replaced: the old "(Ca)" copies of the substrate columns (APD
spatial gradient, restitution slope, APD alternans ratio, Alternans risk) were
duplicates of the voltage values and are replaced by true calcium alternans
metrics (CaT amplitude alternans ratio, CaTD50/80 alternans ratio, Ca release
and load alternans, Ca spectral index, Ca–AP coupling). "Alternans risk (V/Ca)"
is now a single "Arrhythmia risk (composite)" from the combined Vm+Ca
substrate. "Conduction dv/dt ratio" is now "dV/dt alternans ratio (V)".

Metadata columns come from the folder and file names: the nearest ancestor
folder named `ZT<n>...` → ZT; the nearest ancestor folder named `R<n>` →
Experiment (else the immediate parent folder);
`<run>-Rat-R<rat>-<date>-<clock>-<Baseline|IP>-<CL>ms-<stim>v[-<tag>]`.

Condition is read from whole tags in the file name (between `-`, `_` or a
space), in any case:

| Tag | Condition | Concentration (nM) |
|---|---|---|
| `IP`, `0.5uMIP`, `3uMIP`, `100nMIP`, `ISO100nM`, `ISO1uM` | `IP` (isoproterenol) | from the tag: 500, 3000, 100, 100, 1000; blank for bare `IP` |
| `OLDISO` | `OLDISO` (degraded old stock) | blank |
| `VEH`, `Vehicle` | `VEH` (vehicle control) | blank |
| `Baseline` | `Baseline` | blank |

A drug tag wins over a baseline tag in the same name, so
`...-CT46-B-0.5uMIP_2000ms-...` is `IP`. A name with none of these tags has a
blank Condition (a bare `B` is not read as Baseline). The workbook re-reads
Condition and Concentration from the File column every time it is built, so
an older medians CSV (written when only bare `IP` was recognised) is
summarized correctly, and the grouped sheets keep each condition and
concentration apart. Test: `cadence_parse_recording_name_test`.

### APD50 and APD80 alternans columns (v1.0.4)

Concordance, APD dispersion and one APD alternans ratio come from a level the
code chooses for each recording (the deepest level that covers enough of the
tissue). Those columns now say "auto level", and `apd_level_v` gives the level.
Two recordings at different levels cannot be compared, so the same quantities
are also given at both fixed levels in every recording:

| Columns (`apd50_…` and `apd80_…`) | Meaning |
|---|---|
| `_conc_v` | concordance; empty when no pixel has alternans > 15% |
| `_alt_frac_v` | fraction of the mapped pixels with alternans > 15% |
| `_alt_cov_v` | fraction of the activated pixels that have a value at this level |
| `_disp_v` | SD of the APD map (ms) |

They are computed from the saved metrics file, so `cadence_recompute_medians`
fills them for recordings extracted earlier.

## Beat-windowed columns and ensemble validity

The timing metrics above are measured on the ensemble-averaged beat. At fast
pacing the calcium transient may not relax within the cycle; the ensemble
window then references the "baseline" to the previous transient's tail and
CaTD, Ca rise, tau and V–Ca delay collapse (a negative V–Ca delay is the
tell). Rather than substituting a different estimator at those CLs, which
would confound method with pacing rate, every recording also gets a
**beat-windowed** column set taken from the per-beat maps the alternans
analysis already stores: each beat in its own stimulus-to-stimulus window,
referenced to its own trough. Ca time-to-peak, decay-50 and decay-80 from the
peak, their onset-referenced sums (CaTD50/80), the diastolic level, and
beat-windowed APD50/APD80 for voltage. Values are the per-pixel median over
beats, then the median over pixels. Use these consistently across all CLs.

At fast pacing the transient legitimately becomes more symmetric (rise and
decay speeds converge), so a polarity detector run on the ensemble beat drifts
toward zero and starts returning arbitrary signs. Do not use one to
"auto-correct" fast-paced recordings; the sign carries no information there.

Two flags, `Ca ensemble metrics valid` and `V ensemble metrics valid`, mark
recordings where the ensemble values pass every test: the same guard the app
applies to the averaged beat (`check_analysis_window`, in
`feature_extraction_helper` — window not wrapped, decay fraction at least 0.5),
plus outcome checks the guard cannot make because it never sees the extracted
values (non-negative V–Ca delay, enough valid pixels, plausible duration,
within 50 % of the beat-windowed value). Rows flagged 0 should have their
ensemble Ca (or V) timing cells treated as missing and the beat-windowed
columns used instead.

Note the difference in behaviour between the two tools, which is deliberate.
The app **refuses** to write a feature whose window fails the guard, because
its user is looking at one recording and a missing map is an unmissable
signal. This batch tool **extracts anyway and flags**, because a study-wide
spreadsheet is more useful when the questionable value is visible next to the
flag and the beat-windowed alternative. Re-run `cadence_recompute_medians` to
refresh the flags after changing the guard; it does not re-extract.

## QC columns

Three columns exist only to catch the failure modes that matter for the
downstream questions:

- **V and Ca maps identical (QC flag)** — 1 if the APD80 map equals the CaTD80
  map, the two activation maps are equal, or the two camera stacks are the
  same array. Any 1 means the calcium results were not read from the calcium
  camera and the row should not be used.
- **Pacing rate measured [Hz]** — from the stimulus channel (`analog1`).
- **Capture ratio (DF / pacing rate)** — voltage dominant frequency over the
  pacing rate: ≈1 is 1:1 capture, ≈0.5 is 2:1 block. Within one experiment and
  condition, the shortest CL whose capture ratio is still ≈1 is the functional
  refractory period; the first CL below it that drops to ≈0.5 marks loss of
  capture.

**APD spatial dispersion (V) [ms]** (`apd_disp_v`) is the substrate's
`apd_disp_global`: one standard deviation, across pixels, of the beat-mean APD
map. It is not the same as **APD spatial gradient (V)** (`apd_gradient_v`),
which is the median of the per-pixel Sobel gradient magnitude of that map
(local steepness, ms/px). Dispersion says how spread out APD is across the
whole map; gradient says how steeply it changes between neighbouring pixels.
Two cautions when comparing it with **APD (V)** (`apd_v`):

- It uses the beat-mean APD map (`apd_mean_map`, the mean of the per-beat APD
  maps), not the ensemble-average map that `apd_v` is read from.
- Its pixels are those with a valid alternans estimate as well as a positive
  mean APD (`~isnan(apd_alt) & ~isnan(apd_mean_map) & apd_mean_map > 0`). That
  is a stricter set than the one `apd_valid_frac_v` describes.

The value has always been in `*-metrics.mat` (`substrate.apd_disp_global`), so
existing metrics files give it without re-extraction. Summaries written before
the column was added lack it; a byte-for-byte comparison with an older
medians CSV shows one extra column.

Note that the restitution slope, APD gradient and concordance columns are
voltage (APD vs diastolic interval) quantities by definition; CADENCE computes
no calcium restitution. The calcium alternans columns (CaT amplitude, CaTD50/80
ratio, release/load) come from `analyzeCaTransientAlternans` on CAM2 and are
independent of the voltage ones; Ca–AP coupling r and the in-phase fraction are
the cross-camera measures.
