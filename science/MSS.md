# Magellanic Stellar Stream (MSS) in the MagE survey

Working notes for revisiting the Magellanic Stellar Stream of Chandra et al. 2023 (C23; ApJ 956, 110,
[arXiv:2306.15719](https://arxiv.org/abs/2306.15719)) with the current MINESweeper fits, extending the
search to the full MagE catalog, testing membership with orbits, and checking for confusion with the
Orphan–Chenab stream. Written 2026-10-19. The plan is to add SDSS-V halo stars to the same search
(see [SDSS-V](#sdss-v-krieg-v040)).

Report with figures: https://claude.ai/artifact/2Jc49E1a3d9tZguiYVT3YT (private until shared).

## Scripts and outputs

All in `pipeline/`; outputs go to `<datadir>/plots/mss/` (`<datadir>` = `/n/holystore01/LABS/conroy_lab/Lab/vchandra/mage/`).

| script | does | outputs |
|---|---|---|
| `99_mss_review.py --new V0.09 --old V0.08` | C23 Table 1 members vs the current fits: distance, [Fe/H], [α/Fe], r_gal, L_X, L_MS; re-applies the C23 cuts | `mss_c23_review_<ver>.fits`, `mss_lms_rgal.png`, `mss_param_changes.png` |
| `99_ageprior.py` | age-prior test on calibrators and the 13 members (halo prior vs U[4,14] vs reweighted) | `plots/ageprior/` |
| `99_mss_candidates.py [--version V0.10]` | C23 selection on the full catalog with the uniform-age-prior (`*_U`) values; angular momenta recomputed from `Dist_U` | `mss_candidates_V0.10_U.fits`, `mss_angmom_*.png`, `mss_sky_*.png`, `mss_feh_afe_*.png` |
| `99_mss_orbits.py [--nmc 200]` | agama MW+LMC orbits (LMC-bound fraction) and the Orphan–Chenab comparison; redraws the sky and angular-momentum figures with the Orphan–Chenab track | `mss_orbits_V0.10_U.fits`, `mss_orbits_*.png`, `mss_orphan_*.png`, `orphan_chenab_track_K23.fits` |
| `99_mss_sdss5.py [--nfield 300] [--reuse_orbits 1]` | the same selection, orbits and Orphan–Chenab match on the SDSS-V krieg V0.40 rcat, plotted with the MagE results (see [SDSS-V](#sdss-v-krieg-v040)) | `mss_sdss5_V0.40.fits`, `mss_*_mage_sdss5.png` |
| `99_mss_sdss5_refit.py prep/fit/summarize` | **not run**: GPU refits of SDSS-V stars under U[4, 14] with krieg's fitter (patches fastms's GALAGE age parameters) | `<datadir>/sdss5_mss/` |

Run `99_mss_candidates.py` before `99_mss_orbits.py`, because the latter imports the former's selection. The orbit
script takes about 3 min with `OMP_NUM_THREADS=4` (305 stars × 200 draws × 3.5 Gyr). Both run in the `outerhalo`
environment.

## Which catalog and which prior

- Catalog: `mage_rcat_V0.10_MSG.fits`. Every star is fit under a uniform age prior U[4, 14] Gyr. The unsuffixed
  columns are reweighted to a halo prior; `*_U` columns keep U[4, 14] (see `catalogs/README_mage_rcat_V0.10.md`).
- **The MSS work uses the `*_U` columns.** Magellanic debris can be young, and choosing the prior from the target
  selection is circular when membership is the question. U[4, 14] puts old giants about 9% too far (Crater 2 1.07,
  Sextans 1.05 against 0.99 and 0.96 under the halo prior), so `*_U` distances are an upper bracket for genuinely
  old stars.
- The rcat's `Lx/Ly/Lz`, `R_gal` and `E_*` use the unsuffixed (halo-prior) distance. The MSS scripts recompute
  r_gal and L from `Dist_U` by Monte Carlo (split-normal distance, Gaia proper motions with their correlation, RV).
- Frame: R0 = 8.122 kpc, z_sun = 20.8 pc, v_sun = (12.9, 245.6, 7.78) km/s, the same as C23 and `phaseafy.py`.
  L_MS from gala's `MagellanicStreamNidever08`.

## C23 in brief, and what we could reconstruct

- C23 sample: MagE survey nights through **2023-02-08**. Our catalogs give 224 unique survey stars, 193 beyond
  50 kpc, against the paper's "225 observed, 191 beyond 50 kpc". All 13 members were observed by 2022-11-03.
- C23 selection (§3.1): L_X < −8.5×10³ kpc km/s (or within 1σ of it), L_MS < −15°, d > 50 kpc. Then, by hand:
  - removed Gaia DR3 6538374163768839424 (j2335m3812) for very large angular-momentum errors;
  - removed two stars with large proper-motion errors and V_GSR ≳ 0 (most likely j0203p0359 and j0432m1155);
  - removed one high-L_Y field star (most likely j2336m1758, L_Y = 15 then), since the Clouds have L_Y ≲ 1.

  The text calls the cuts "fine-tuned to produce a pure sample". All 13 members have L_Y ≤ 2.2, L_Z ≤ 1.2 and
  −176 < V_GSR < −75 km/s.
- **The C23 catalog is gone.** It was MINESweeper V0.04 or V0.05, written to holyscratch01, which has since been
  purged. No surviving version reproduces Table 1: V0.0 distances are ~0.90× C23, V0.01 and V0.03 ~1.2×, V0.07
  ~0.95×. V0.03 (March 2023) is the nearest surviving catalog from that period, so "why C23 missed it" for stars in
  its data is a reconstruction.

## Results

### The 13 C23 members under the current fits

- Distances are shorter than published: median D/D_C23 = 0.89 under the halo prior (V0.09) and 0.975 under
  U[4, 14]. The two priors bracket the answer. The metal-rich members, which are the ones most likely to be young
  like the Clouds' own stars, are better served by the U values, and possibly lie farther still if they are
  younger than 4 Gyr.
- The chemistry is unchanged: Δ[Fe/H] median 0.00 (max 0.07), Δ[α/Fe] +0.01 (max 0.05). The α-poor sequence stands.
- r_gal is 51–97 kpc under the halo prior, against 57–112 kpc published. Under the halo prior 12 of 13 still pass
  the stated cuts. j2304p0236 dropped out (L_X −6.2 → −3.4) but passes within 1σ under U (−5.8 ± 4.2).

### New candidates (`99_mss_candidates.py`, U values)

- 305 unique stars beyond 50 kpc. 41 pass the stated cuts, including all 13 members.
- "Promising" means point-estimate L_X < −8.5, L_MS < −15°, and the cuts implied by the C23 excisions:
  L_Y < 2.5 and V_GSR < 0. That gives 7 stars. Another 21 pass only the stated cuts, and most of those have
  V_GSR between 0 and +56 km/s and L_Z between +5 and +20, a different orbit from the members.
- Ratings after the orbit test:

| star | rating | d_U | [Fe/H] | f_bound | why |
|---|---|---|---|---|---|
| j0050m5253 | strong | 90 | −1.21 | 0.79 | on the H I axis, Clouds-like L, passes within 17 kpc of the LMC; first observed 2023-12-20 |
| j0151m4027 | plausible | 88 | −0.98 | 0.46 | Clouds-like L; first observed 2023-10-13 |
| j2321p0543 | candidate | 107 | −0.33 | 0.00 | metal-rich, α-poor, on the H I axis; orbit test uninformative this far down the stream |
| j0247m3316 | weak | 142 | −1.29 | 0.33 | in C23's data, passes their stated cuts; closest approach to the LMC 100 kpc |
| j0214m3231 | weak | 147 | −1.32 | 0.12 | large L errors, like the star C23 excised |
| j2310p0114 | weak | 163 | −1.04 | 0.11 | L_Y, L_Z far from the Clouds'; never within 157 kpc of the LMC |
| j0203p0359 | reject | 109 | −1.40 | 0.00 | V_GSR ≈ 0, never bound (likely one of C23's excisions) |

### Two distance groups near L_MS ≈ −40°

Stars near L_MS −25° to −50° split into 60–90 kpc and 120–160 kpc groups. This comes from the target selection,
not the fits. Below 100 kpc they come from the Pisces Plume XP selection (`pscpl1-3`, 50–100 kpc, G < 17.65) or
`d80`/`d90`. Above 100 kpc they all come from `d100`. The far stars are fainter (G 17.9–18.3 against 16.5–17.9),
their per-phase distances agree (j0214m3231: RGB 145, CHeB 150 kpc), and j0214m3231's uniform-prior age is old
anyway (12 Gyr), so both priors give 147 kpc.

### Orbits (`99_mss_orbits.py`)

- Potential: streamsub's `streamutils.build_mw_lmc_potential(Trewind=-4)` (cached LMC trajectory in
  `/n/holystore01/.../subhalos/streamsub/withlmc/`). It has PriceWhelan22 MW baryons, a Vasiliev+21
  truncated-NFW halo, and a 1.8×10¹¹ M☉ truncated-NFW LMC on its dynamical-friction orbit, plus the MW reflex
  acceleration, in the MW-centred frame. There is no SMC.
- 200 Monte Carlo draws per star, integrated 3.5 Gyr back. A draw counts as **LMC-bound** if at some time its
  LMC-centric energy is negative *while it is inside the LMC Jacobi radius* r_J = R (M_LMC / 3 M_MW(<R))^⅓, which
  is 26 kpc now and 133 kpc 3.5 Gyr ago. An energy-only criterion flagged 30–50% of ordinary halo stars, because
  early on the LMC is far out and its extended halo "binds" slow distant stars that MW tides actually control.
- Separation: the median C23 member has f_bound = 0.51 and the median field star 0.00. Of the 9 stars with
  f_bound > 0.5, 7 are members, plus j0050m5253 and one field star (next point).
- Members beyond L_MS ≈ −80° are rarely bound (j2236m1253 0.00, j2332m0456 0.10, j2304p0236 0.24), so the test
  is uninformative there in an LMC-only model. The far trailing stream may need the SMC, or LMC–SMC interaction.
- Aside: the field star j0956m2635 (116 kpc, L_MS = +57°, on the leading side of the Clouds) is bound in 87% of
  draws and could be Leading Arm debris.

### Orphan–Chenab (`99_mss_orbits.py`)

- Koposov+23 spline measurements: `/n/holystore01/.../streams_overview/data/orphan/koposov2023-measurement_tables/`
  (track φ₂, distance modulus, observed proper motions, V_GSR along φ₁, in gala's `OrphanKoposov19` frame; the
  tabulated range is φ₁ −90° to 120°, and members reach 140°).
- The stream is closer than 50 kpc everywhere except its far southern end (φ₁ ≲ −60°, RA ≈ 330°,
  Dec ≈ −45°, 45–80 kpc), and that end runs straight through C23's metal-poor component, the one offset about 20°
  from the H I gas.
- A star matches when φ₂ (2°), distance (15% plus its error), both proper motions (0.1 mas/yr plus its error)
  and V_GSR (15 km/s) all agree within 3σ:
  - **j2212m3352** ([Fe/H] −2.48) and **j2159m2729** (−2.22), C23's two most metal-poor members, match.
    j2159m2729 is just past the last tabulated bin (extrapolated).
  - j2223m2527 (82 kpc, not an MSS candidate) also matches.
  - The other metal-poor members (j2213m4259, j2127m5120, j2104m5109, j2243m4111) sit on the track in φ₂ but
    1.2–2× farther, with proper motions lower by about the same factor. They are not matched.
- Along most of its length Orphan–Chenab has L_X ≈ 0 to −5, outside the MSS selection. The overlap is only at the
  far end.

## Gotchas

- **gala 1.6.1 `OrphanKoposov19` → ICRS is wrong.** The registered inverse transposes the Newberg+10
  `galactic_to_orp` matrix instead of the Koposov+19 one. ICRS → frame is correct. `99_mss_orbits.py` re-registers
  the correct inverse at import; do the same elsewhere, or upgrade gala. `MagellanicStreamNidever08`
  round-trips correctly.
- agama time unit is 977.79 Myr; multiply Gyr by `streamutils.GYR`. The cached trajectory's time column is in agama
  units.
- `99_mss_orbits.py` redraws `mss_angmom_*` and `mss_sky_*` with the Orphan–Chenab track. Rerunning only
  `99_mss_candidates.py` overwrites them without it.
- The rcat kinematic columns are halo-prior; never mix them with `Dist_U`.

## SDSS-V (krieg V0.40)

`99_mss_sdss5.py` runs the MagE selection on `sdss5/catalogs/mwmhalo_clean_rcat_V0.40.0_MSG.fits` (208,678 stars;
krieg `README.md` and `V040_REPORT.md`) and merges the result with the MagE tables for the figures. It needs the
MagE outputs above (`mss_orbits_V0.10_U.fits`, `orphan_chenab_track_K23.fits`). Run time is ~4 min on 8 cores
once the orbits are cached (`--reuse_orbits 1`, default); the first run integrates ~580 stars.

**Catalog and cleanliness.** krieg has one 0/1 `FLAG`, set for any of:
- NaN labels;
- redchi_spec > 5, or > 1.5 at S/N < 40;
- redchi_phot > 5;
- RUWE > 1.5;
- log g > 4.5 or Teff > 7000 K (so **no BHBs**);
- `smc_conv == 0`;
- `smc_vrad_edge`;
- `RV_SRC` not 1 or 2 (no usable calibrated RV);
- the lower-S/N duplicate.

`Vrad` is the calibrated full-spectrum RV. Error floors (6% distance, 0.07 [Fe/H], 0.06 [α/Fe]) are already in the
errors. "Clean" excludes the Magellanic Cloud fields. The sample is `FLAG == 0` with a finite `Vrad`.

**Distances.** V0.40 uses the GALAGE prior, whose age term beyond ~30 kpc is the halo component,
TruncN(12, 2) on [8, 14] Gyr; there are no uniform-prior columns. The posteriors have no support below 8 Gyr, so
they cannot be reweighted to U[4, 14]. On the 78 stars in both surveys beyond 40 kpc:
- V0.40 distance vs MagE halo-prior: −2.5%, scatter 13%; vs MagE `Dist_U`: −10%;
- [Fe/H] −0.02 ± 0.18;
- Teff −4 ± 42 K;
- Vrad −2.8 ± 6.3 km/s.

So SDSS-V distances are multiplied by `U_SCALE` = median(Dist_U/Dist) of MagE halo-prior stars beyond 50 kpc
(1.088, scatter 0.027 in ln; stored in the table header). The selection is also rerun on the unscaled distances
(`promising_halo`). The proper fix is `99_mss_sdss5_refit.py`, deliberately not run yet.

**Extra cuts for SDSS-V**, beyond the MagE "promising" definition:
- `FLAG == 0`;
- not within a known satellite (`SATELLITES`; dSphs to ~1.5 tidal radii, clusters 0.3°);
- not consistent with Orphan–Chenab;
- σ(L_X) < 10 and L_Y > −10 (C23's excised star had σ(L_X) = 11.1; members have σ ≤ 8.9 and L_Y ≥ −8.5).

**Fornax passes the MSS cuts** (L_X ≈ −12, L_Y ≈ −1), and so would any distant Fornax-like object.

**Results** (`mss_sdss5_V0.40.fits`):
- 3,726 clean stars with d_U > 50 kpc; 79 are also in MagE.
- 85 pass the MagE "promising" cuts and are not in MagE. Of these, 41 are Fornax and 1 Sculptor, 7 match
  Orphan–Chenab, 9 have FLAG = 1 and 13 have poor or non-Clouds L. **14 new candidates** remain.
- f_bound: field (300 random stars at L_MS < −15°) 0 of 300 above 0.5; Fornax median 0.12; Orphan–Chenab stars
  that pass the cuts median 0.86; new candidates median 0.29, 6 above 0.5.
- Re-observed C23 members: j2104m5109 (d_U 53, f_bound 0.64), j2212m3352 (61, consistent with Orphan–Chenab
  again), j2236m1253 (94). Re-observed MagE candidates j0203p0359 (V_GSR +10 again) and j0214m3231 (160 kpc,
  σ(L_X) 15) stay weak.

| star | rating | d_U | [Fe/H] | [α/Fe] | L_MS, B_MS | f_bound | why |
|---|---|---|---|---|---|---|---|
| j2104m5338 | strong | 64 | −2.00 | 0.39 | −34, −36 | 0.71 | L_X + σ < cut; 2.5° from C23 member j2104m5109 and chemically similar |
| j1956m6254 | strong | 63 | −2.10 | 0.38 | −19, −39 | 0.62 | closest candidate to the Clouds along the stream |
| j2329m1735 | plausible | 52 | −1.07 | 0.29 | −73, −7 | 0.57 | below 50 kpc on unscaled distances |
| j0153m0948 | plausible | 60 | −0.46 | 0.06 | −67, 28 | 0.52 | metal-rich, α-poor; 28° off the H I axis |
| j2308m3951 | plausible | 59 | −2.19 | 0.29 | −52, −17 | 0.52 | not on the Orphan–Chenab track (Δφ₂ 11.5°, ΔV_GSR 68) |
| j2158m5013 | MSS or Orphan? | 57 | −2.34 | 0.17 | −41, −29 | 0.71 | on the Orphan–Chenab sky track but 1.46× farther and 44 km/s off, like C23's metal-poor members |
| j2211m2146 | chemistry only | 55 | −0.62 | −0.19 | −73, −26 | 0.01 | most α-poor star; never bound |
| j2312m0548 | candidate (far-trailing) | 74 | −2.72 | 0.20 | −85, −8 | 0.10 | L_X −25.0 ± 4.4 |
| j2325m0509 | candidate (far-trailing) | 73 | −1.28 | −0.03 | −85, −4 | 0.37 | α-poor, on the H I axis; S/N 7 |
| j2353m0650 | candidate (far-trailing) | 65 | −1.40 | −0.04 | −81, 2 | 0.21 | α-poor, on the H I axis |
| j2319p1514 | candidate (far-trailing) | 87 | −1.75 | 0.11 | −105, 1 | 0.00 | on the H I axis |
| j2250m0008 | weak | 83 | −1.07 | 0.13 | −92, −11 | 0.00 | V_GSR −3 |
| j2358p0749 | weak | 73 | −2.12 | 0.12 | −95, 7 | 0.00 | V_GSR ≈ 0 |
| j0209p2027 | weak | 75 | −1.88 | −0.01 | −101, 41 | 0.00 | 41° off the H I axis |

Notes:
- **Orphan–Chenab is well populated in SDSS-V** at L_MS −40° to −70°, B_MS ≈ −28°: 25 clean stars beyond 50 kpc
  match it, 20 of them targeted as distant K giants (only 1 from the `gaiastreams` carton). They pass within 6–20 kpc of the LMC and are often
  "bound", so f_bound can't separate the two populations there.
- Three stars at RA ≈ 2h50, Dec ≈ +11° (j0251p1100, j0253p1112, j0256p1115; 60–68 kpc) share L_Y ≈ −25 to −33.
  They fail the L_Y > −10 test; they may be a separate structure.
- Stated-cut stars with f_bound > 0.5 that fail an effective cut: j2242m5502 ([Fe/H] −0.64, 0.92, L_Y 4.4),
  j0041m4522 (0.67, L_Y 8.2), j2144m5019 (0.65, L_X −8.0).

**Gotchas**
- krieg `FLAG` is not a bitmask.
- krieg names stars by Gaia ID; `99_mss_sdss5.jname` builds MagE-style names from RA/Dec.
- Two different stars can share a name prefix: the Fornax field has two "j0240m3403" stars.

## Re-analysis: four independent axes (MagE + SDSS-V, 2026-10-21)

Report: https://claude.ai/artifact/5bC5jNDEwJetKnCv3KutTv (private until shared). Scripts, in order (`slurm/99_mss2.sh <script>`
runs any of them on 16 cores; outputs in `<datadir>/plots/mss2/`):

| script | does | output |
|---|---|---|
| `99_mss2_mock.py` | LMC debris forward model: Plummer tracers (a = 5/10/15 kpc) in an isotropic DF in the LMC potential, released 3.5 Gyr ago, integrated forward in the streamsub MW+LMC potential | `mock_lmc_debris.fits` |
| `99_mss2_sample.py` | parent sample: MagE V0.10 (U columns) + SDSS-V V0.40 (×1.088), d_U > 40 kpc, one row per Gaia source; Monte Carlo L, orbital pole and angle to the LMC pole, V_GSR and reflex-corrected PMs in MS coordinates (percentile errors); satellites; Orphan–Chenab | `mss2_parent.fits` |
| `99_mss2_orbits.py` | 100 draws per star: f_bound (inside r_J), f_bound2 (2 r_J), f_close, r_LMC,min; central orbits + LMC/SMC tracks for plots | `mss2_orbits.fits`, `mss2_orbit_tracks.npz` |
| `99_mss2_analysis.py` | axes, kinematic-method evaluation, gradient fit, classes | `mss2_scored.fits`, `mss2_members.fits`, `mss2_summary.json` |
| `99_mss2_figures.py` | Mollweide with H I, MS grid and past orbits; along-stream panels; methods; chemistry | `mss2_*.png` |

H I: Nidever+10 column-density map from github.com/dnidever (dnidever.github.io/magstream), gridded in MS coordinates at
`<datadir>/aux/ms_hi/` (README there; use log N_HI >= 19 for "gas present").

Axes:
- **sky**: L_MS < −20°, outside the Clouds' periphery (> 25° from the LMC, > 12° from the SMC), and inside the mock's 90%
  (L_MS, B_MS) region or within 15° of H I.
- **kinematics**:
  - strong: pole θ < 40°, θ_84 < 60°, f_bound > 0.1, V_GSR < 50;
  - plausible: θ < 40° and (f_bound > 0.1 or mock kinematic HDR > 0.1).
- **distance**: within 2σ of the gradient fitted to anchors + C23. The fit uses a mixture with the empirical field
  distance distribution as background and the Gaussian truncated at 40 kpc.
- **chemistry**: Δ[α/Fe] from each survey's own halo sequence; uninformative below [Fe/H] = −1.8.

Classes:
- **gold**: all four axes with strong kinematics;
- **silver**: sky + strong kinematics + one of distance / chemistry, or plausible kinematics with all other axes
  and α-poor chemistry;
- **bronze**: sky, plausible kinematics and distance, not LMC-bound.

Results:
- **Classes**: gold 33 (8 C23, 2 MagE V0.10 candidates, 7 SDSS-V V0.40 candidates, 16 new), silver 5, bronze 62.
  8 gold stars are within 6σ of Orphan–Chenab (`orphan_ambig`).
- **Methods**, on 11 C23 members (no Orphan) against 3,635 off-stream control stars:
  - C23 effective cut: 11/11 recovered, 0.6% of control pass.
  - Pole < 40° & (f_bound > 0.1 or mock): 9/11, 0% of control.
  - f_bound > 0.1: 9/11, 0.3%.
  - C23-like pericentre < 60 kpc: 7/11, 30% of control (useless).
  - Tuned L_X cut: L_X < −5, |L_Y| < 10, V_GSR < 0.
- **Gradient**: d(−50°) = 72 ± 4 kpc, slope 0.01 ± 0.24 kpc/deg, intrinsic σ 17 ± 5 kpc. The C23 members alone give
  −0.32 ± 0.18 kpc/deg (C23: −0.5 ± 0.2).
- **Gas offset**: among gold + silver, metal-poor stars ([Fe/H] < −1.5) sit at median |B_MS| 23° against 12° for
  metal-rich ones (C23's ~20° offset).
- **Bronze / Pisces Plume**: 68 stars pass sky and plausible kinematics but are never LMC-bound, at d ≈ 42–62 kpc
  (L_MS −95° to −45°). This is the Pisces Plume region (Belokurov+19, LMC wake?).
- **magcloud V0.35 is not usable as a chemical reference**: its Cloud giants are α-*richer* than the halo below
  [Fe/H] = −1.5 (0.33–0.37 against 0.21), opposite to APOGEE. Worth checking in krieg.
- **No Leading Arm candidates** pass the strong kinematic test.

## Open questions / next steps

- Add the SMC (or LMC+SMC) to the orbit model to test the far trailing stream (L_MS < −80°), where the LMC-only
  model is uninformative.
- Decide whether j2212m3352 and j2159m2729 belong to Orphan–Chenab: the Koposov+23 [Fe/H] distribution at the far
  end and a joint orbit fit would help.
- Spectroscopic follow-up of j0050m5253, j0151m4027 and j2321p0543 (MagE), and j2104m5338, j1956m6254 (SDSS-V).
- Refit the gold/silver/bronze SDSS-V stars under U[4, 14] (`99_mss_sdss5_refit.py`, ~3,000 stars, ~10 A100-h) to replace
  `U_SCALE`.
- Lower `D_MIN` for SDSS-V: ~11,300 clean stars lie beyond 30 kpc, and the MSS selection has only been tuned
  beyond 50 kpc.
- BHBs: krieg's FLAG drops Teff > 7000 K, so distant SDSS-V BHBs are not in the search.
- Check the b2024_03_30 night (possible wrong star on the slit for j0954m1020 and j0849m2935).
