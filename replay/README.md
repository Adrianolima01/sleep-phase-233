# Rebuild the measurements from OpenNeuro

[Overview](../README.md) · [Methods](../METHODS.md) · [Original plan](../provenance/PLAN_EXCERPT.md) · [Technical review](../review/README.md) · [Example run record](verified_run.json)

This replay starts with the public reconstructed complex MRI, corrected EEG and supporting data released with [ds005127 v2.0.3](https://doi.org/10.18112/openneuro.ds005127.v2.0.3). It rebuilds our analysis without the original project directory, previous processing cache or private run list. It does not repeat coil reconstruction, EEG artifact correction, AFNI motion estimation or human sleep scoring. It does not reproduce the original conjecture authors’ different 15-person analysis.

## 1. Prepare a Python environment

Use a clean Python 3.12 environment, with this checkout as your working directory. The reference run used 64-bit Windows, CPython 3.12.14 and the versions in [requirements.txt](requirements.txt). Use a short local path on Windows. Allow about 20 GB of free disk space in addition to any existing dataset and plan for 16 GB RAM. Online staging needs a recent `curl` executable on the search path. No GitHub or OpenNeuro account is needed for the public inputs.

```sh
python -m pip install -r replay/requirements.txt
python -B replay/tests.py
```

Leave Python assertions enabled. The tests use synthetic data only. All examples use sibling directories outside this checkout. Choose distinct paths for the dataset, templates, staging cache, trigger segments and output. Keep these directories private. They may contain recognizable public filenames, signals, intermediate images and logs.

## 2. Choose one way to stage the inputs

**I have a copy of ds005127.** Point `--dataset` at the directory containing the participant folders and `derivatives/`. The following command copies only the required inputs and downloads about 8 MB of templates.

```sh
python -B replay/catalogue.py import-data --dataset ../ds005127 --fetch-templates --cache ../records
```

For a completely offline import after installing dependencies, place the four files listed [below](#data-and-templates) together in one directory and use this instead.

```sh
python -B replay/catalogue.py import-data --dataset ../ds005127 --templates ../templates --cache ../records
```

Use the original folder structure, filenames and file bytes. With DataLad or git-annex, materialize the files first. Pointers, recompressed images or a renamed BIDS conversion cannot be matched to these checksums. A copy without the published derivatives is incomplete for this analysis.

**I need the data.** This command downloads a pinned metadata archive from GitHub, verifies the git-annex inventory and stages only the 230 required objects from OpenNeuro and FieldTrip. The total payload is 11,892,347,792 bytes plus the metadata archive. It never executes code from the archive.

```sh
python -B replay/catalogue.py fetch --cache ../records --jobs 3
```

Either approach verifies every selected object's size and SHA-256. Interrupted staging can be rerun. A mismatched existing file stops the command, which leaves that file in place. Check your source files or use a new cache. The following offline command verifies an existing cache without running the models.

```sh
python -B replay/catalogue.py verify --cache ../records
```

## 3. Run the analysis offline

```sh
python -B replay/run.py --cache ../records --out ../rebuilt --jobs 3
```

Use an output directory that does not yet exist. The program checks inputs, constructs the EEG and physiological regressors, computes fields, fits the complex MRI data, rebuilds the statistical tables and figure, recomputes the current-model supplement, runs the retrospective checks, then compares results with this release. The `--jobs` option selects one to four parallel slice computations during dense field construction. Try `--jobs 1` on a smaller machine. The program limits BLAS to one thread per process.

Success prints **Recording replay verified** and creates `../rebuilt/replay_receipt.json`. The [reference run](verified_run.json) took 837 seconds after staging the inputs on the project machine. All 59 intermediate checksums matched. The 30 CSV files, three archives containing 74 arrays, and the SVG figure matched byte for byte. Other machines may differ in runtime and numerical precision. Agreement checks the computation and leaves the biological interpretation open.

| Rebuilt path under `../rebuilt/` | What to compare |
| --- | --- |
| `inputs/` | Nine tables, phase and predictor summaries, decision and equal-person means. The historical acquisition record is retained only in the repository. |
| `measured/` and `results.svg` | Twelve tables covering the primary decision, timing, held-out predictions, spatial sensitivity, direction and transfer, plus the main figure. |
| `source/` | Two tables, quality diagnostics and model matrices for the 416 source calculations. |
| Seven top-level CSVs and `review_products.npz` | Clock, geometry, spatial adjustment, inserted fields, timing, orientation and shift variability. The uncorrected EEG boundary check below is separate. |
| `build/` and `prepared.json` | Private work files and the comparison to 59 historical intermediate hashes. Never upload the build directory. |

The same program can run one stage at a time. Add one of `--step prepare`, `--step measure`, `--step supplement`, `--step audit` and `--step compare` to the command above, in that order. Use the same cache and output for the sequence. Only `prepare` starts a fresh output directory. Subsequent stages recheck input and preparation hashes. If a stage has already created partial output, use a fresh output directory for a clean restart. A comparison-only receipt times just that step.

The [comparison code](compare.py) verifies file inventories, table structure, labels, finite values, array keys, shapes and dtypes. It reports byte identity separately. Scalar comparisons use a relative tolerance of 2 × 10⁻⁷ and an absolute tolerance of 2 × 10⁻¹⁰. Each array uses the same relative tolerance and an absolute tolerance of 5 × 10⁻¹³ times its largest reference magnitude. The SVG must match byte for byte. Differences in numerical libraries can change rounding, intermediate hashes and near ties. Inspect any failed comparison before interpreting results. Recreating the original local timestamp is outside the replay.

## 4. Optional check of uncorrected EEG

One extra scanner trigger occurs in each selected sleep run. To reproduce [the 24 boundary checks](../review/trigger_check.csv), supply a local dataset with the original, uncorrected 5 kHz BrainVision `.eeg` files.

```sh
python -B replay/triggers.py --cache ../records --segments ../cycles --dataset ../ds005127
```

Alternatively, replace `--dataset ../ds005127` with `--fetch` to download 12 byte ranges totaling 46,800,000 bytes. With these segments cached, omit both options to rerun offline. Each range is tied to raw marker positions and a [content hash](trigger_ranges.json). The program compares `../cycles/trigger_check.csv` with the supplied table. This check uses no additional MRI measurements and does not change the original alignment.

## Data and templates

The [selection manifest](selection.json) fixes the [OpenNeuro revision](https://github.com/OpenNeuroDatasets/ds005127/tree/d2514e77f6aec06b912ec366536d9bc08a62dc92), run-key hashes, participants, image windows and file digests. [Catalogue resolution](catalogue.py) matches the SHA-256 of each public BIDS run stem against filenames in the local dataset or the pinned annex index. These hashes let readers recover the exact selection. They do **not** make the coded windows anonymous.

| Selection | Source files |
| --- | --- |
| 26 EEG windows × 8 files | Corrected `.dat`, `.vhdr`, `.vmrk` under `derivatives/eeg_gac_cbc`, raw `.vhdr` and `.vmrk`, BIOPAC `.svd`, `derivatives/afni_proc_motionpars` motion and `derivatives/sleep_scoring_mr` scores. |
| 12 awake controls | Resting `func-complex` NIfTI files from the development participants. These are separate backgrounds paired with sleep EEG. |
| Three sleep windows | Three complete compressed `func-complex` files for integrity checking and the first 8,192 compressed bytes of each matching magnitude file for header checks. Only the designated 200 volumes per window enter the phase analysis. |
| Four template files | `standard_bem.mat`, `standard_1005.elc`, `cortex_20484.surf.gii` and `cortex_5124.surf.gii`. The exact URLs and checksums are in the manifest. |

For each fixed EEG run, the code reselects the central 200 volumes of the longest eligible stretch. Each volume's midpoint and a margin of 1.75 seconds on either side must lie within fully scanned N2/N3 epochs under both scoring alignments. Ties go to the earlier stretch. The sleep windows start at zero-based frames **74, 321 and 197**. W24 and W25 come from the same sleeper. W26 comes from the other. W01–W12 and W13–W23 are development and repeat EEG windows. Their sleep MRI phase is excluded. [Selection code](select_eeg.py) · [Image restrictions](base.py)

Credit the selected recordings and derivatives to Picchioni, Duyn and de Zwart, [OpenNeuro ds005127 v2.0.3](https://doi.org/10.18112/openneuro.ds005127.v2.0.3). See the [attribution note](../METHODS.md#credits-and-data-use). The [pinned FieldTrip templates](https://github.com/fieldtrip/fieldtrip/tree/1dc3bf1d56f7641564e4dc2e9427fd2fd3140c80/template) provide the [head model](https://www.fieldtriptoolbox.org/template/headmodel/), [electrode positions](https://www.fieldtriptoolbox.org/template/electrode/) and [cortical surfaces](https://www.fieldtriptoolbox.org/template/sourcemodel/). Consult the providers’ terms and citations when reusing these files. Neither the recordings nor the template files are redistributed here.
