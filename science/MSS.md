# Magellanic Stellar Stream (MSS) in the MagE survey

Working notes for revisiting the Magellanic Stellar Stream of Chandra et al. 2023 (C23; ApJ 956, 110,
[arXiv:2306.15719](https://arxiv.org/abs/2306.15719)) with the current MINESweeper fits, extending the
search to the full MagE catalog, testing membership with orbits, and checking for confusion with the
Orphan–Chenab stream. Written 2026-10-19. The plan is to add SDSS-V halo stars to the same search
(see [Adding SDSS-V](#adding-sdss-v)).

Report with figures: https://claude.ai/artifact/2Jc49E1a3d9tZguiYVT3YT (private until shared).

## Scripts and outputs

All in `pipeline/`; outputs go to `<datadir>/plots/mss/` (`<datadir>` = `/n/holystore01/LABS/conroy_lab/Lab/vchandra/mage/`).

| script | does | outputs |
|---|---|---|
| `99_mss_review.py --new V0.09 --old V0.08` | C23 Table 1 members vs the current fits: distance, [Fe/H], [α/Fe], r_gal, L_X, L_MS; re-applies the C23 cuts | `mss_c23_review_<ver>.fits`, `mss_lms_rgal.png`, `mss_param_changes.png` |
| `99_ageprior.py` | age-prior test on calibrators and the 13 members (halo prior vs U[4,14] vs reweighted) | `plots/ageprior/` |
| `99_mss_candidates.py [--version V0.10]` | C23 selection on the full catalog with the uniform-age-prior (`*_U`) values; angular momenta recomputed from `Dist_U` | `mss_candidates_V0.10_U.fits`, `mss_angmom_*.png`, `mss_sky_*.png`, `mss_feh_afe_*.png` |
| `99_mss_orbits.py [--nmc 200]` | agama MW+LMC orbits (LMC-bound fraction) and the Orphan–Chenab comparison; redraws the sky and angular-momentum figures with the Orphan–Chenab track | `mss_orbits_V0.10_U.fits`, `mss_orbits_*.png`, `mss_orphan_*.png`, `orphan_chenab_track_K23.fits` |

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

## Adding SDSS-V

The krieg pipeline (`outerhalo/09_sdss5`) fits BOSS spectra with MINESweeper and writes an rcat with the same kind
of columns. To add its stars:

1. **Common input table.** The MSS scripts need, per star: `GAIAEDR3_ID`, RA/Dec, `GAIAEDR3_PMRA/PMDEC` with errors
   and `PMRA_PMDEC_CORR`, `Vrad`/`Vrad_err`, a distance with asymmetric errors, `V_gsr`, `FeH`, `aFe`, `logg`,
   `Teff`, phase weights if any, a quality flag and a `survey` column. `99_mss_candidates.load()` is where to
   generalise: read both rcats, map columns, deduplicate by Gaia ID (prefer MagE for overlaps, or the
   higher-S/N spectrum), and keep `survey` for plotting.
2. **Same age prior.** Use uniform-age-prior distances for SDSS-V too, or reweight krieg's samples to U[4, 14] (or
   both catalogs to a common prior). Mixed priors would mix ~5–10% distance-scale differences into L_X. Check what
   age prior the krieg production version uses before merging.
3. **RV zero point.** Compare MagE and BOSS RVs for stars in both surveys, and look for an offset before merging
   V_GSR.
4. **Distance reach.** BOSS halo targets mostly lie inside 50 kpc. Consider lowering the `D_MIN = 50` cut (and
   the Orphan–Chenab comparison then becomes relevant along the whole stream, which sits at 17–50 kpc), but keep
   the C23-style selection, which was tuned on > 50 kpc stars.
5. **Selection function.** As the two distance groups at L_MS ≈ −40° show, target selection shapes the
   distance distribution. Record each SDSS-V carton alongside the MagE `tdb_selection`.
6. Rerun `99_mss_candidates.py` then `99_mss_orbits.py`. The orbit test and Orphan–Chenab match are per-star and
   need no changes.

## Open questions / next steps

- Add the SMC (or LMC+SMC) to the orbit model to test the far trailing stream (L_MS < −80°), where the LMC-only
  model is uninformative.
- Decide whether j2212m3352 and j2159m2729 belong to Orphan–Chenab: the Koposov+23 [Fe/H] distribution at the far
  end and a joint orbit fit would help.
- Spectroscopic follow-up of j0050m5253, j0151m4027 and j2321p0543.
- Check the b2024_03_30 night (possible wrong star on the slit for j0954m1020 and j0849m2935).
