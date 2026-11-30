<p align="center">
  <img src="merlin.png" alt="logo" width="400" align="center">
</p>

# merlin

End-to-end reduction and analysis pipeline for Magellan/MagE echellette spectra
of outer-halo stars. Raw frames are reduced with PypeIt (v1.15.0), matched to
all-sky photometry, and fit star-by-star with MINESweeper to produce an "rcat"
of stellar parameters, distances, and Galactic kinematics.

Everything runs on the Harvard FAS Cannon cluster via SLURM. This README
describes the pipeline as it exists in September 2026.

## Overview

The pipeline has two halves:

1. **Reduction** (`radagast.py`): one SLURM job per observing night turns raw
   MagE frames into flux-calibrated, order-stitched 1D coadds using PypeIt.
2. **Analysis** (`01`–`06`): coadds are collated into a survey catalog
   ("spall"), cross-matched to Gaia EDR3 / PS1 / 2MASS / unWISE / SDSS
   photometry ("acat"), fit one-star-per-job with MINESweeper, and the fit
   results are collated into a results catalog ("rcat").

```
raw frames (per night)
   │  00_reduce.py  →  radagast.py   [pypeit2 env, 8 cores/night]
   ▼
data/<night>/reduced_v0/magellan_mage_A/Science/coadd/<target>_coadd.fits
   │  01_make_spall.py
   ▼
catalogs/spall.fits            (one row per coadd, joined to target DBs)
   │  02_xmatch_gall.sh → 02_xmatch_gall.py   [SLURM array, 27 chunks]
   ▼
catalogs/xgall/mage_xgall_<i>.fits
   │  03_merge_acat.py
   ▼
catalogs/mage_acat.fits        (spall + photometry, ACAT_ID assigned)
   │  07_telluric_rv.py   [per-exposure telluric RV zero points → catalogs/rvtell/spectra_tell.fits]
   │  05_runms_cat.py → 04_runms_star.py   [SLURM array, one star per task]
   │       runMS.py → calcpars.py → compmod.py → corner.py
   ▼
samples/mage/<VER>/*_samp.dat, pars/mage/<VER>/*.pars, plots/mage/<VER>/
   │  06_mkrcat.py
   ▼
catalogs/mage_rcat_<VER>_MSG.fits
```

## Data layout

All data live on lab storage, not in this repo:

```
/n/holystore01/LABS/conroy_lab/Lab/vchandra/mage/
├── data/
│   ├── <YYYY_MM_DD>/raw/          raw MagE frames for one night (survey nights)
│   ├── <YYYY_MM_DD>/reduced_v0/   PypeIt output for that night
│   ├── b<YYYY_MM_DD>/             same, for Ana Bonaca's program nights
│   ├── reduced/v0/                all coadds copied here as <night>_<target>.fits
│   └── *.zip                      raw data not yet unpacked/reduced
├── catalogs/
│   ├── tdb/targetdb_*.fits        target databases per semester (2022b–2024a, bonaca)
│   ├── spall.fits                 collated observation log
│   ├── xgall/                     per-chunk photometry crossmatch outputs
│   ├── mage_acat.fits             analysis catalog (input to MINESweeper)
│   └── mage_rcat_<VER>_MSG.fits   results catalogs
├── samples/<cat>/<VER>/           dynesty posterior samples per star
├── pars/<cat>/<VER>/              one-row summary per star (.pars)
├── plots/<cat>/<VER>/             best-fit spectrum / SED / corner plots
└── logs/                          SLURM stdout/stderr
```

The repo itself lives at `/n/home03/vchandra/outerhalo/08_mage/` and all
scripts hard-code both that path and the data path above.

The `99_store_to_scratch.sh` / `99_scratch_to_store.sh` scripts are relics of
when the data lived on `holyscratch01`. Everything has since been moved to
`holystore01` (commits of April 2024), and the SLURM templates now point there.

## Environments

Two conda environments are used:

| Env       | Used by                                | Notes                                   |
|-----------|----------------------------------------|-----------------------------------------|
| `pypeit2` | `radagast.py` (reduction)              | PypeIt v1.15.0; see `environment.yml`   |
| `outerhalo` | everything else (MINESweeper, catalogs) | needs `minesweeper`, `gala`, astropy   |

MINESweeper model files are expected under `~/software/MS_files/`:
the R=12k LinNet spectral and continuum ANNs (`NN/R12K/modV0_*_LinNet_R12K_WL445_565.h5`),
the photometric ANN directory (`VARRV/`), the MIST grid
(`MIST_2.0_spot_EEPtrk_small.h5`), and the CKC library used by `calcpars.py`.

## Pipeline stages

### 00 — Reduce a night (`00_reduce.py` → `radagast.py`)

```bash
cd pipeline
python 00_reduce.py --dir=2024_04_23 --version=0        # one night
python 00_reduce.py --dir=all --version=0               # every data/202* night
python 00_reduce.py --dir=bonaca --version=0            # every data/b202* night
python 00_reduce.py --dir=<night> --dryrun=1            # only build obslog + .pypeit file
python 00_reduce.py --dir=<night> --skipred=1           # keep cals, redo flux/coadd only
```

`00_reduce.py` fills `slurm/reduce_template.txt` and submits one 8-core job
per night, which runs `radagast.py`. Radagast does the following for a night:

1. Gunzips raw frames, builds an obslog with `pypeit_obslog`, and un-comments
   any frames PypeIt mistyped.
2. Classifies frames by target name: `j*` = science, `hip*`/`ltt*` = standard,
   `thar`/`arc` = arc, `flat`/`flash` = trace+flats. Only the last exposure of
   each standard is kept.
3. Pairs every science/standard frame with the nearest **following** ThAr arc
   and assigns calib groups. Frames with the same target name get the same
   `comb_id` so PypeIt coadds them.
4. Writes `obslog_edited.txt` and a `.pypeit` file with custom parameters
   (no bias, no flexure correction, `edge_thresh=1`, `snr_thresh=3`,
   `maxnumber_sci=1`, `max_mask_frac=1.0`), then runs `run_pypeit`.
5. Picks the flux standard from the `flux_standards` list at the top of the
   file. **If you observe a new standard star, add it there** or the script
   raises. The sensfunc block assumes an A0 star with `star_mag=7.27`.
6. "Fudge-fixes" order 6 of the standard's spec1d (copies boxcar extraction
   into the optimal columns) so `pypeit_sensfunc` doesn't fail on a missing
   order.
7. Runs `pypeit_sensfunc`, `pypeit_flux_calib`, and `pypeit_coadd_1dspec` per
   target (velocity-grid wave method), then writes preview PNGs to
   `reduced_v0/magellan_mage_A/plots/`.

Nights that fail are usually fixed by hand: adding a standard to the library,
renaming a mis-labelled frame in the special-case block, or the
`nb/99_fix_files.ipynb` notebook. `nb/99_check_reductions.ipynb` summarises
which nights/targets have coadds.

### 01 — Build a target database for new nights (`01_make_tdb_2026.py`)

Before `01_make_spall.py` can keep a coadd, its target name must exist in one
of the `catalogs/tdb/targetdb_*.fits` files (columns `source_id, ra, dec,
name, selection`). `01_make_tdb_2026.py` builds `targetdb_2026a.fits` for the
two 2026 Bonaca nights and is the template for future nights:

1. Takes the `name` of every science/standard frame from the FITS `OBJECT`
   header (lower-cased), so the join in make_spall is guaranteed to hit.
2. Looks each name up in the night's observing plan for an approximate
   position, G magnitude, and selection tag. Plan coordinates are **not**
   written to the tdb: the February plan lists RA to 1 s (~11"), far coarser
   than the 3" photometry match.
3. Runs batched Gaia DR3 cone searches (25" around the plan position,
   constant centres so the archive's index is used) and adopts the source
   whose G matches the plan within 0.4 mag (1.5 mag for HIP standards),
   nearest first. This gives the precise `ra, dec` and `source_id`.
4. Cross-checks against the FITS header pointing (catches mislabeled frames)
   and against any existing tdb rows (catches method errors), and prints every
   anomaly to `targetdb_2026a_issues.txt` with a full per-target table in
   `targetdb_2026a_diagnostics.csv`.

Run it in the `outerhalo` env; it needs network access to the Gaia archive.
Known 2026 quirks it handles: the frame labelled `hip21020` on 2026-02-07 was
actually pointed at hip21024 (kept under the header name with hip21024's
coordinates), and the plan's `j1200m2755`/`j1200m2755b` pair 11" apart
resolves to the unsuffixed star.

### 01 — Collate coadds (`01_make_spall.py`)

Copies every `*_coadd.fits` and preview PNG into `data/reduced/v0/` and
`plots/v0/`, named `<night>_<target>`. Builds `spall.fits` with one row per
coadd (name, date, header keys prefixed `mage_`), then left-joins to the union
of the target DBs (`tdb_` columns: RA, Dec, selection, etc.). Rows with no
target-DB match are dropped and printed. Use `--no-transfer` to skip the rsync
step and only rebuild the table.

Note the special case `j2035m2245 → j2035m2445` for a mis-named header.
The list of target DBs is hard-coded in this script; add new ones there.

### 02 — Photometry crossmatch (`02_xmatch_gall.sh`)

```bash
sbatch 02_xmatch_gall.sh
```

A 27-task SLURM array; each task loads one chunk of Charlie Conroy's Gaia EDR3
"gall2" all-band photometry catalog and sky-matches spall to it (3 arcsec, or
20 arcsec for `rvs`/`tell` targets). Output: `catalogs/xgall/mage_xgall_<i>.fits`.

### 03 — Merge into the acat (`03_merge_acat.py`)

Stacks the xgall chunks, drops a few unWISE columns, sorts by MJD, and assigns
`ACAT_ID` (a running integer). Output: `catalogs/mage_acat.fits`.
`ACAT_ID` is the index used by the SLURM array in the next step, so
**re-running this script renumbers stars**.

### 04/05 — MINESweeper fits (`05_runms_cat.py` → `04_runms_star.py`)

```bash
python 05_runms_cat.py --catalog=mage --version=V0.09                  # fit every star without a .pars
python 05_runms_cat.py --catalog=mage --version=V0.09 --sel=jet        # one tdb_selection
python 05_runms_cat.py --catalog=mage --version=V0.09 --dates=b2026_04_25,b2026_05_22
python 05_runms_cat.py --catalog=mage --version=V0.09 --no-submit      # write task lists + .sh only
python 05_runms_cat.py --catalog=mage --version=V0.08 --skipfit=1      # legacy path: redo postprocessing
```

**Everything version-dependent lives in `msconfig.py`.** A version string fully determines how a
star is fit, so old versions stay reproducible after code or MINESweeper changes:

| | V0.08 (legacy) | V0.09 |
|---|---|---|
| LSF | `lsf_mode='legacy'`, σ_arc × 0.5, fixed | `lsf_mode='instrumental'`, free scale `Inst_R` ~ TruncN(0.9, 0.15) on [0.5, 1.5] × σ_arc |
| Vrot | Beta(1.05, 1.5) on [0, 250] | fixed 0 (the Inst_R scale absorbs LSF mismatch from inside its prior, not at an edge) |
| Sampler | Static, rwalk, 25 walks, nlive 500, dlogz 0.01, no seed | Static, rslice (5 slices), nlive 400 per stratum, dlogz 0.1, `first_update`, seeded |
| EEP | one fit over [100, 808] | **stratified**: separate fits over MS [100,454), RGB [454,605), CHeB [605,707), AGB [707,808] |
| Age | TruncN(10, 4) on [4, 14] | TruncN(12.5, 1.5) on [8, 14]; U[4, 14] for rvs/tell/hvs/hvs_euclid/ylgr/kd6 (MIST unreliable below 4 Gyr) |
| Av | TruncN(Av_SFD, 0.15 Av_SFD) | TruncN(Av_SFD, max(0.03, 0.3 Av_SFD)) |
| Vrad | U(±500) | ±150 km/s around a pre-fit velocity (`prefit.py`) |
| Spectral errors | raw | × √χ²_ν of the pre-fit (V0.08 median χ²_ν was 2.1) |
| Blaze priors | N(1,.5), N(0,.5), N(0,.5), N(0,.25) | N(1,.2), N(0,.1), N(0,.05), N(0,.05) |
| Parallax | Gaia σ | √(σ² + 0.015²) mas |

Suffixes change one setting for tests: `_s<N>` (seed N), `_single` (one unstratified fit over the
full EEP range, nlive 1000), `_young` (U[4, 14] age prior for every selection), e.g.
`V0.09_single_s2`. Unknown versions fall back to V0.08.

**V0.10 = V0.09 fitted under U[4, 14] for every star, with the age prior applied afterwards.** The
spectra and photometry barely constrain age, so the age prior sets the luminosity (and distance) of
giants: on the calibrators U[4, 14] puts old giants ~9% too far (Cra 2 1.07, Sextans 1.05 vs 0.99,
0.97 under the halo prior) and lets 6/19 Jet BHBs jump to ~4 Gyr main-sequence solutions. Fitting
once under the broad prior and importance-reweighting the samples (`calcpars.apply_report_prior`,
weights × π_report/π_fit) reproduces direct halo-prior fits to 1.8% in distance with no bias, and
puts 97% of stars in the same phase (`99_ageprior.py`; report
https://claude.ai/artifact/7R67tFwuA7mwMkJ4HxHoet). This only works in that direction: halo-prior
samples have no support below 8 Gyr. So in V0.10:
- the default (unsuffixed) columns use the V0.09 assignment (halo prior TruncN(12.5, 1.5) on [8, 14],
  U[4, 14] for the young selections; `age_prior_halo` = 1/0), so V0.10 is a drop-in for V0.09;
- `*_U` columns (Dist, Age, EEP, Teff, logg, FeH, aFe, initMass, `pw_*_U`, `ess_U`) give the fit-prior
  (U[4, 14]) posterior; `rw_ess` and `rw_mean` describe the reweighting (FLAG bit 512 if `rw_ess` < 50);
- the combined sample file carries `log(wt)` under the report prior and `log(wt_fit)` under U[4, 14],
  so any other age prior (Magellanic, [Fe/H]-dependent, ...) is a reweighting, not a refit;
- the strata screen keeps any stratum that passes under U[4, 14] *or* under a target prior
  (`reweight_priors` in `msconfig`), so every stratum a halo-prior fit would use is sampled.

**Why stratify.** MagE's 4800–5500 Å spectra constrain log g weakly and most targets have no useful
parallax, so at fixed Teff/[Fe/H] MIST offers several luminosity solutions (MS/SGB, RGB, CHeB/HB,
AGB). A single dynesty run often loses a mode for good, at random: refitting V0.08 with the same
settings (V0.07 vs V0.08) moved 21% of stars to another branch and 9% by more than 30% in distance.
That is the origin of the ~50 kpc Jet giants (AGB solutions; the RGB at their Teff gives ~30 kpc).
Fitting each EEP range separately and combining the runs with weights Z_k (b_k − a_k)/708 is exact
for the uniform EEP prior and cannot lose a mode. krieg's speedup work reached the same conclusion
(better sampler settings did not fix mode choice; EEP strata did).

**Which strata are fit (`ms_screen.py`).** Before submission each star gets a photometry +
parallax screen: for every point of a MIST library (`catalogs/ms_screen_lib.npz`, built once with
`python ms_screen.py --build`) the SED is fit for distance modulus and Av, the parallax χ² is added,
and the best χ² in each stratum is compared. Strata worse than the best by > 36 (6σ) are skipped.
In practice: faint stars with ϖ ≈ 0 skip MS, BHBs skip RGB/AGB, cool giants keep RGB/CHeB/AGB. The
spectrum is not used, so the screen only removes strata that are excluded regardless of it. The
choice is written to `samples/<cat>/<VER>/*_strata.json`.

**Jobs.** For V0.09+ `05_runms_cat.py` writes a task list (`slurm/04_runms_<cat>_<VER>_fit.tasks`,
one line per star × stratum) and submits an array in which each job runs `--nper` tasks
serially (default 3), throttled to `--maxrun` concurrent jobs (default 100). A post-processing array
(`--nper_post` stars per job) follows with `--dependency=afterany`. Tasks are single-threaded
(`OMP_NUM_THREADS=1` etc. in the template; threaded BLAS is ~20× slower on shared nodes), use
≤ 3 GB (fit) / 4.5 GB (post), and take ~35–45 min per stratum. Every fit writes
`<sample>.done` on completion; resubmitting skips finished strata. V0.08 keeps the old
one-star-per-task path (`--ind=<ACAT_ID>`).

**Per star** (`04_runms_star.py`):
- `runMS.py` — pre-fit (V0.09), builds the MINESweeper input from `msconfig`, runs dynesty.
  Writes `samples/<cat>/<VER>/mage_<GaiaID>_<date>_<VER>_samp[_<stratum>].dat`.
- `calcpars.py` — combines strata (writes the combined, normalised samples to the unsuffixed
  sample file), summarises the posterior, χ² at the maximum-likelihood sample with the fit's LSF,
  phase weights `pw_MS…pw_AGB` and per-phase distances `Dist_MS…`, stratum weights `w_*`, ESS, and
  kinematics from joint (Dist, Vrad) posterior draws. A `.pars` with `MS_STATUS` is written on
  every exit path (0 ok, 1 some strata missing, 2 not converged, 3 no samples).
- `compmod.py`, `corner.py` — plots (skipped when the fit failed).

`getdata.py` defines the fitted spectrum: it reads `catalogs/<catalog>_acat.fits`, looks the
star up by (Gaia ID, date) (ACAT_ID only within that catalog), keeps 4800–5500 Å with good
mask/ivar, rejects 10σ outliers against a 5-pixel median filter, normalises by the median flux, and
sets σ_arc(λ) from `control/res_sigma_p.txt` × the version's `res_fac`.

MINESweeper is the local `dynesty3` fork at `~/software/MINESweeper`; `msconfig.MS_COMMIT`
records the commit validated with (da6fdb8 adds the optional sampler seed / `first_update`).

### 07 — Telluric RV zero points (`07_telluric_rv.py`; V0.11+)

MagE has no simultaneous wavelength reference, and slit centring and arc-to-science drift shift each exposure by a
few km/s: MINESweeper RVs of cool standards scatter by 3.5 km/s about Gaia DR3 and the same star varies by ~4 km/s
between visits. The O2 A (7586–7700 Å, order 8) and B (6864–6920 Å, order 9) bands enter the slit with the starlight,
so their shift measures the exposure's offset.

```bash
python 07_telluric_rv.py --build-template                   # median of 40 hot telluric-standard exposures
sbatch --array=0-3 slurm/07_telluric_rv.sh                  # measure every exposure (~1 min per task)
python 07_telluric_rv.py --collate                          # -> catalogs/rvtell/spectra_tell.fits
python 05b_calcpars.py --catalog mage --version V0.11 --submit   # calcpars only, V0.10 samples, corrected Vrad
python 06_mkrcat.py --catalog=mage --version=V0.11
```

Each exposure's band is divided by a linear continuum in the observatory frame (wavelengths / `VEL_CORR`) and fitted
with the template shifted by v and raised to a power (airmass), on a velocity grid; A and B are combined by inverse
variance (they agree to 1.8 km/s robust), and the exposures of a coadd likewise. The shift correlates with
MagE−Gaia at r = 0.91, and subtracting it cuts the standards' scatter about Gaia from 3.54 to 1.66 km/s. Refitting the
RV error model (Gaia standards + repeats; `science/jet`, Appendix F of its report) gives a per-spectrum floor of
1.27 km/s (was 3.0) and night terms of 0.4 km/s (were 1.7). Validation: `science/jet/data/rvcal_telluric.json`.

**V0.11 = the V0.10 fits with telluric-corrected RVs.** No refit: `msconfig` maps V0.11's sample paths to V0.10
(`samples_version`) and calcpars, for `telluric=True`, subtracts the spectrum's `v_tell` from every Vrad draw. The
kinematic columns are recomputed from the corrected draws, broadened to the adopted total RV error
`Vrad_err_tot = sqrt((s·Vrad_err)² + f² + v_tell_err²)` with (s, f) = (0.78, 1.27 km/s) for Teff < 6500 K and
(1.86, 0.55 km/s) above. New columns: `Vrad_ms` (uncorrected MINESweeper median), `v_tell`, `v_tell_err`,
`Vrad_err_tot`. `Vrad_err` stays the posterior width. A residual shared night term of ~0.4 km/s is not included
in `Vrad_err_tot`. The absolute zero point is the template's (mean of the telluric standards): corrected RVs sit
+0.6 ± 0.6 km/s from Gaia DR3, not applied.

### 06 — Build the rcat (`06_mkrcat.py`)

```bash
python 06_mkrcat.py --catalog=mage --version=V0.09
```

Copies the acat, adds the MINESweeper/kinematic columns from each star's `.pars` (V0.09 extras:
`MS_STATUS`, `w_*`, `pw_*`, `Dist_*`, `lnZ_*`, `errscale`, `prefit_*`, `ess`, `Dist_q05/q95`),
renames columns to be IDL-safe (`[Fe/H]→FeH`, `log(g)→logg`, `initial_→init_`), flags duplicates
(`dup` = 1 for the highest-`spec_snr` epoch of a repeated Gaia source, 2 for the others), sets
`FLAG`, computes Sgr coordinates and writes `catalogs/<cat>_rcat_<VER>_MSG.fits`.

**rcat FLAG bits** (0 = clean):

| bit | value | meaning |
|---|---|---|
| 0 | 1 | `MS_STATUS` ≠ 0 (not fitted = −1, failed, or strata missing) |
| 1 | 2 | Vrad within 20 km/s of its prior bound |
| 2 | 4 | at a prior wall: EEP ≥ 805, init [Fe/H] ≤ −3.95, or Age ≥ 13.9 Gyr |
| 3 | 8 | χ²_spec/npix > 3 or χ²_phot/nbands > 5 |
| 4 | 16 | collapsed posterior (Dist_err/Dist < 10⁻³ or ESS < 50) |
| 5 | 32 | Gaia RUWE > 1.4 |
| 6 | 64 | fewer than 4 photometric bands |
| 7 | 128 | lower-S/N repeat epoch (`dup` = 2) |
| 8 | 256 | multimodal: no evolutionary phase holds ≥ 80% of the posterior |
| 9 | 512 | V0.10+: age-prior reweighting ESS < 50 (`rw_ess` = 0: no support, fit prior reported) |
| 10 | 1024 | V0.11+: no telluric RV zero point measured; `Vrad` is uncorrected |

### Calibration sample (`99_make_cal_acat.py`, `99_calreport.py`)

`catalogs/cal_acat.fits` holds the acat rows used to validate fitting versions: the H3 overlap
(H3 rcat V4.0.5, which includes the Sextans targets), the Jet stream targets and the Crater 2
targets. `99_calreport.py` compares versions against H3 labels/distances, the Jet BHB distance
track of Ferguson et al. 2022 ((m−M) = 17.45 − 0.014 φ₁), and the Crater 2 (117.5 kpc,
[Fe/H] −2.16) and Sextans (86 kpc, [Fe/H] −1.93) literature values, plus seed-to-seed stability.

## Helper modules

| File            | Purpose                                                        |
|-----------------|----------------------------------------------------------------|
| `getdata.py`    | Load one star's photometry row + cleaned spectrum from the acat |
| `phaseafy.py`   | Posterior samples → Galactic phase-space quantities (gala)      |
| `potentials.py` | Milky Way potential definitions used by `phaseafy`              |
| `photsys.py`    | Photometric system / filter-curve lookup                        |
| `star_basis.py` | Stellar spectral basis interpolation (used by `compmod`)        |
| `ccm_curve.py`  | CCM extinction curve                                            |
| `quantiles.py`  | Weighted quantiles                                              |
| `99_runstar.py` | Older standalone MINESweeper runner (pre-acat); superseded      |
| `msconfig.py`   | Fit configuration per version; sample/pars path helpers; status codes |
| `prefit.py`     | CCF velocity + least-squares pre-fit (Vrad prior centre, error scale) |
| `ms_screen.py`  | Photometry + parallax screen choosing EEP strata; MIST library builder |

## Notebooks (`pipeline/nb/`)

| Notebook                   | What it does                                                        |
|----------------------------|---------------------------------------------------------------------|
| `00_survey_overview`       | Survey progress / sky maps / comparisons to H3 (figures in `nb/fig/`) |
| `01_measure_res`           | Measure MagE resolution vs wavelength from arcs → `control/res_sigma_p.txt` |
| `02_make_acats`            | Inspect/subset the acat (e.g. the `rvs` RV-standard sub-catalog)     |
| `03_preview_cals`          | Look at raw frames / calibrations for one night before reducing      |
| `04_preview_chains`        | Inspect dynesty chains for a version                                 |
| `05_h3cal`                 | Compare MagE fits of H3 stars to the H3 rcat (`h3cal` catalog)       |
| `06_preview_fits`          | Plot best-fit models against spectra                                 |
| `99_check_reductions`      | Per-night audit of what reduced and what failed                      |
| `99_collate_coadds`, `99_dev_getspec`, `99_fix_files`, `99_newpsc` | scratch / one-off fixes |

## SLURM conventions

- Templates live in `pipeline/slurm/*_template.txt`; generated scripts are
  written next to them and committed as a record of what was run.
- Reduction: 8 cores, 4.5 GB/core, 5 h, partitions `conroy_priority,shared,itc_cluster`.
- MINESweeper: 1 core, single-threaded, 4 GB (fit) / 6 GB (post), partitions
  `conroy,shared,itc_cluster,sapphire`, Intel nodes only; V0.09+ arrays pack several
  fits per job and are throttled (see 04/05).
- Logs go to `<datadir>/logs/reduce/` and `<datadir>/logs/<catalog>/<VER>/` (`%A_%a`,
  `fit_%A_%a`, `post_%A_%a`).

## Current state (November 2026)

- All 30 survey nights (2022_08_03 → 2024_04_23), the four 2024 Bonaca
  nights, and the four 2026 Bonaca nights are reduced at `v0`. The duplicate
  night `b2024_03_31` is excluded from spall (see Known issues); spall has
  883 rows. Five older `b2022_*` Bonaca nights have raw data but no reduction.
- MINESweeper: **`V0.11` is the default catalog from 2026-11-17** (`catalogs/mage_rcat_V0.11_MSG.fits`,
  collaborator README `catalogs/README_mage_rcat_V0.11.md`): the V0.10 fits with telluric-corrected RVs and
  recomputed kinematics (see 07). Stellar parameters and distances are identical to V0.10.
- Before that, **`V0.10` was the default catalog** (`catalogs/mage_rcat_V0.10_MSG.fits`, with a
  collaborator-facing `catalogs/README_mage_rcat_V0.10.md`): U[4, 14] fit for every star, the halo prior
  applied by reweighting in the unsuffixed columns, U[4, 14] values in `*_U` (see above). Against V0.09:
  1.7% distance scatter, no bias (the V0.09 seed-to-seed scatter is 1.8%); calibrators Cra 2 0.99,
  Sextans 0.96, Jet 0.99. `V0.09` (EEP-stratified, halo prior fitted directly) is kept, as is `V0.08`
  (legacy, unstratified). Validation report: `plots/cal/report/` (`99_calreport.py`, V0.09).
- Magellanic Stellar Stream: the MSS analysis (all `99_mss*` scripts, write-ups and outputs) moved on 2026-10-26 to a local
  folder in the krieg checkout, `09_sdss5/pipeline/nb/outskirts/` (README there; not in either git repo); outputs in
  `/n/holystore01/LABS/conroy_lab/Lab/vchandra/sdss5/outskirts/`. It still reads the MagE catalogs from here.
- The `ut2403*`/`ut2404*`/`ut2405*` zips in `data/` are the source archives
  for the four reduced `b2024_*` nights and can be ignored.
- 2026 Bonaca nights (observing logs and plans sit at the night level next
  to `raw/`; frames not used are in `raw_unused/` with a README):
  - `b2026_02_07` (128 frames, flux standard hip70050, 30 coadds; hip17819
    and hip22865 failed the 1D coadd) and `b2026_04_06` (137 frames, hip44395,
    37 coadds). Source zips `ut260207_08-*.zip`, `20260406-*.zip`.
  - `b2026_04_25` (155 frames, hip43656, 46 coadds) and `b2026_05_22`
    (110 frames, hip43656, 23 coadds; hip93901 failed the 1D coadd). Source:
    `jx_new.zip`. The April 25 night needed a 12 h reduction limit (it took
    5.7 h; the template default is 5 h). Four April 25 science spectra
    (j0411m3026, j0906m2419, j0908m2351, j2102m6909) had no optimal
    extraction in ORDER0006 and failed the coadd; that order's BOX columns
    were copied to OPT (the same fudge `radagast.py` applies to the flux
    standard; originals in `Science/spec1d_prefudge/`) and the coadds rerun.
- Target DBs: `catalogs/tdb/targetdb_2026a.fits` (68 targets: Feb/Apr 6) and
  `targetdb_2026b.fits` (63 targets: Apr 25/May 22), both built by
  `01_make_tdb_2026.py` and loaded by `01_make_spall.py`.
- A separate `rvs` catalog (RV standards) and `h3cal` catalog (H3 overlap
  stars) have been fit for calibration.

## Known issues / to do

- **Duplicate night `b2024_03_31`** (resolved October 2026). The 2024-03-31
  data were ingested twice, as survey night `2024_03_31` and Bonaca night
  `b2024_03_31` (byte-identical raw frames). `01_make_spall.py` now excludes
  `b2024_03_31` (`exclude_nights`); its reduction stays on disk, and its
  coadd/plot copies were moved to `data/reduced/v0_excluded/` and
  `plots/v0/reduction_excluded/`.
- HIP standards within ~5° of the Galactic plane never get photometry
  because gall2 has no coverage there (hip38789, hip41926, hip42922,
  hip43656, hip44395, hip84267, hip84881). They are dropped at the acat
  stage. Harmless for science targets.
- `radagast.py` only fudge-fixes missing orders on the flux standard, so other
  standards with a missing order fail the 1D coadd (e.g. hip17819 and
  hip22865 on b2026_02_07, hip93901 on b2026_05_22). Science targets can hit
  the same failure (four on b2026_04_25, fixed by hand as described above).
- `slurm/reduce_template.txt` asks for 5 h; nights with more than ~45 science
  targets need longer (b2026_04_25 took 5.7 h).

## Adding a new night

1. Unpack raw frames to `<datadir>/data/<YYYY_MM_DD>/raw/`.
2. Check the standard star is in `flux_standards` in `radagast.py`.
3. `python 00_reduce.py --dir=<night> --dryrun=1`, inspect the obslog and
   `.pypeit` file, then run for real.
4. Add the night's targets to a target DB under `catalogs/tdb/` and load it in
   `01_make_spall.py` if it is a new semester.
5. Re-run steps 01 → 03, then `05_runms_cat.py --version=V0.10` (it will only fit new stars),
   `07_telluric_rv.py` (measure + collate), `05b_calcpars.py --version V0.11`, then `06_mkrcat.py --version=V0.11`.

## Other directories

- `science/01_process_ngc19.py` — converts N-body tracer particle files for the
  NGC 19 simulation into observed-frame coordinates (unrelated to MagE
  reduction; lives here for convenience).
- `old/` — the 2022 pre-pipeline scripts and their SLURM logs, kept for
  reference.
