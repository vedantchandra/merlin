# MINESweeper stage audit: merlin (MagE) vs krieg (SDSS-V), October 2026

Auditor: Claude (read-only audit, 2026-10-15). Nothing in either repo was edited, committed or submitted.
Scratch analysis scripts live in the session scratchpad and are not part of the repo.

**Labels used throughout:**
- **[V]** = verified, either empirically against data on disk or by reading and executing code.
- **[S]** = suspected or inferred, not directly demonstrated.

Line numbers refer to HEAD `545dd8f` (merlin) and MINESweeper `69608ea` (`~/software/MINESweeper`, branch `dynesty3`).

---

## 0. Executive summary

1. **Distances are biased high for faint metal-poor stars. This is the Jet "50 kpc" problem (§1).**
   - It is *not* a units or reporting bug [V].
   - It is *not* krieg's distance-prior bug. MagE uses no GAL/GALAGE prior, so it never touched the double-counted n(d) [V].
   - The Jet fits split into two groups:
     - **Blue horizontal-branch stars** fitted on the HB come out at 30–34 kpc. This matches the expected ~30 kpc [V].
     - **Red giants** come out at 39–55 kpc. Dynesty puts them on the **AGB/upper-RGB branch** (logg 1.8–2.1). The fit also drifts to young, high-mass solutions, and the spectrum has a Teff/logg scale tension with MIST [V].
   - j0927m1744 shows the instability directly. With an identical configuration and identical data, V0.07 put it on the RGB at 31.1 kpc and V0.08 on the AGB at 54.6 kpc. The RGB solution fits the spectrum *better*, by Δχ² = −3.7, yet V0.08 never sampled it [V].
   - The same bias appears wherever it can be tested against parallax. For the 22 NGC 6397-field stars with ϖ/σ > 5, the fitted distances are **1.3–2.1× the parallax distance**, at tensions of 2.5–12σ [V].

2. **EEP mode collapse is common and dominates distance errors.**
   - 567 science stars were fitted twice with the same configuration (V0.07 and V0.08). Between the two runs:
     - 21.5% changed evolutionary branch;
     - 9.2% moved by more than 30% in distance;
     - 10.4% moved by more than 3σ in logg [V].
   - Repeat observations of the same star show the same flips, e.g. j2059p0305 at 6.4 vs 2.1 kpc, and j0925m1858 at 32.7 / 33.5 / 11.2 kpc [V].

3. **The LSF treatment is wrong, and its meaning silently changed on 2026-10-13.**
   - The 0.5 "fudge" combined with legacy MINESweeper smoothing gives an effective model resolution of R ≈ 8000. The arc lines give R ≈ 5500.
   - Vrot absorbs the difference. Median Vrot is 26 km/s for halo giants, against 1.5 km/s in H3 for the same stars [V].
   - MINESweeper `69608ea` (2026-10-13) made `lsf_mode='instrumental'` the default. `runMS.py` does not set it, so the next MagE run will use a different LSF (effective R ≈ 9300–10400) with no code change in merlin [V].

4. **Several pipeline bugs.** The serious ones are:
   - Any non-`mage` catalogue fits the wrong stars: `getdata.py:23` always reads `mage_acat.fits`, and all 6 `rvs_acat` ACAT_IDs are stale [V].
   - 6 HIP standards are cross-matched to G = 18–20.5 neighbours [V].
   - Failed fits disappear silently. 11 stars are pinned at Vrad = ±500, 2 are non-converged with no record, and FLAG is always −1 [V].
   - Orbital circularities are off by 9–13% from a units mismatch [V].
   - Kinematics are drawn from a Gaussian approximation of the distance posterior instead of the samples.

5. **Headline recommendation: keep CPU dynesty but stratify in EEP.**
   - Run four fits per star, with EEP restricted to [100,454), [454,605), [605,707) and [707,808].
   - Combine them by evidence × prior width. This is exact for a uniform EEP prior.
   - Publish the per-mode weights and distances.
   - Pair this with:
     - the corrected LSF (`lsf_mode='instrumental'`, `res_fac = 1`, a calibrated Inst_R scale, Vrot fixed or tight);
     - an old-population age prior for halo targets;
     - spectral error inflation.
   - Validate on NGC 6397-field parallax stars, the H3 overlap, Jet BHBs vs giants, and repeat pairs before rolling out (§6).

---

## 1. Priority diagnosis: Jet stream distances (~50 kpc vs ~30 kpc)

### 1.1 The data

`mage_rcat_V0.08_MSG.fits` has 19 Jet rows (`tdb_selection=='jet'`): 12 unique stars, 18 fitted. Notes on the sample:
- All targets have G = 17.4–18.9 and ϖ ≈ 0 (ϖ/σ < 2.5), so **the parallax gives no distance information**.
- Spectral S/N is 11–42.

The two groups behave very differently [V].

**Blue (hot) stars** (Teff 7300–8000 K, BP−RP 0.1–0.3):

| star / night | Teff | logg | [Fe/H] | EEP | branch weight | d (kpc) |
|---|---|---|---|---|---|---|
| j0925m1858 2023_06_11 | 7659 | 3.06 | −3.12 | 662 | CHeB 1.00 | 32.7 |
| j0925m1858 b2026_02_07 | 7294 | 2.98 | −2.60 | 662 | CHeB 1.00 | 33.5 |
| j0925m1858 b2026_04_06 | 8021 | 4.11 | −2.30 | 441 | **MS 0.89** | **11.2** |
| j0931m1657 2023_06_11 | 7871 | 3.12 | −2.86 | 660 | CHeB 1.00 | 33.5 |
| j0931m1657 b2026_04_06 | 7938 | 3.14 | −2.41 | 659 | CHeB 1.00 | 30.4 (posterior collapsed to a point; errors 0) |
| j0923m1910 2023_06_11 | 7784 | 3.84 | −2.78 | 459 | MS 0.48 / CHeB 0.50 | 14.0 (median sits *between* the modes) |
| j0923m1910 b2026_04_06 | 7961 | 4.07 | −2.25 | 444 | **MS 0.95** | **12.0** |
| j0844m3130 b2024_03_30 | 7711 | 4.24 | −1.74 | 417 | MS 1.00 | 10.3 |
| j0954m1020 b2024_03_30 | 8019 | 4.36 | −3.24 | 400 | MS 1.00 | 9.7 (χ²_phot/band = 145; failed fit) |

**Red giants** (Teff 5000–5600 K):

| star / night | Teff | logg | [Fe/H] | EEP | branch weight | mass | age (Gyr) | d (kpc) |
|---|---|---|---|---|---|---|---|---|
| j0927m1744 2023_06_11 | 5163 | 2.02 | −2.41 | 728 | **AGB 0.99** | 0.94 | 6.5 | **54.6** |
| j0846m3053 b2026_02_07 | 4974 | 1.80 | −2.36 | 745 | **AGB 1.00** | 0.85 | 8.7 | **51.4** |
| j0849m2935 b2026_02_07 | 4998 | 2.08 | −2.36 | 542 | RGB 1.00 | 1.00 | 5.6 | **47.6** |
| j0926m1747 b2026_04_06 | 5054 | 1.89 | −2.13 | 740 | **AGB 1.00** | 0.95 | 6.3 | **42.6** |
| j0929m1650 2023_06_11 | 5091 | 2.39 | −0.96 | 665 | CHeB 1.00 | 0.97 | 6.7 | 39.3 ([Fe/H] suggests non-member) |
| j0849m2935 b2024_03_30 | 5569 | 2.42 | −1.93 | 688 | CHeB 1.00 | 0.90 | 7.3 | 35.8 (Teff 570 K hotter than the other epoch) |
| j0954m1020 b2026_02_07 | 5157 | 2.99 | −1.47 | 497 | RGB | 0.87 | 9.5 | 22.1 |
| j0930m1737 (2 epochs) | 5320–5375 | 3.25–3.39 | −1.2/−1.4 | 480–486 | RGB | | | 13–15 (RV-consistent; [Fe/H] suggests foreground/non-member) |

The median over all Jet fits is 31.6 kpc. The "~50 kpc" values are therefore **concentrated in the 4–5 red giants**. The BHBs, when they land on the HB, sit at the expected distance. When they land in the MS/blue-straggler mode they are biased *low*, at 10–14 kpc.

### 1.2 Candidate causes tested

| Candidate | Test | Result |
|---|---|---|
| Units or column error (pc/kpc, distance modulus, mkrcat) | Recomputed d from the rcat Teff/logg/Mass/Av with MINESweeper's photometric NN against the observed G/BP/RP | Recomputed distance = rcat Dist within 1–3% for all 18 fits. **Not a reporting bug** [V] |
| krieg distance-prior bug (n(d)²/d) | Read prior code; MagE `runMS.py:224,230` uses Dist `pv_uniform` and a Gaussian parallax; GAL/GALAGE are commented out (`runMS.py:244-252`) | The bug path (`advancedpriors.gal_ppf` + `prior.py:445-449`) is never entered. Instantiating `minesweeper.prior.prior` with MagE's priordict gives lnprior = −1.7 / −26.7 / −80.5 at d = 2.45 / 3.5 / 5.24 kpc for ϖ = 0.408 ± 0.017. **The parallax prior works and there is no double count** [V] |
| EEP/branch degeneracy | Per-branch analysis of the posterior samples; V0.07 vs V0.08 comparison | **Main driver** [V], see below |
| Age/mass prior | Fitted masses and ages vs a 12.5 Gyr MIST isochrone | Giants fit at 0.85–1.0 M☉ / 5.6–9 Gyr; the isochrone mass at [Fe/H] ≈ −2.3 is about 0.80 M☉. Since d ∝ √M at fixed Teff/logg/mags, this adds **+5–12%** [V] |
| LSF fudge → wrong logg | Re-optimised spectral χ² (Vrad, Vrot, 4 blaze coefficients) at the RGB-mode and AGB-mode labels under legacy×0.5+Vrot vs instrumental×1.0 with Vrot = 0 | Δχ²(RGB−AGB) is essentially unchanged between LSF treatments (j0846: +26 vs +32; j0849: −12 vs −15; j0926: +9 vs +18). **The LSF is not the distance driver**, though it causes the Vrot bias (§4.3) [V] |
| Av over-estimate | Fitted Av vs SFD prior | Giants have Av ≈ SFD within 0.1 mag, except j0849m2935 b2024 (0.74 vs 0.44 ± 0.07). A minor contributor at most [V] |
| Photometric floors letting one band dominate | χ²_phot/nbands for Jet giants is 0.36–1.5 | No band dominates. The 0.05 mag Gaia floors do weaken the colour-Teff constraint (§1.4) [S] |
| Wrong [Fe/H] for a metal-poor stream | Giants fit [Fe/H] = −2.1 to −2.4. MagE vs H3 shows Δ[Fe/H] = −0.14 (§4.4). NGC 6397-field stars fit −2.5 against a cluster value of about −2.0 | A metallicity bias that is low at fixed Teff makes the MIST RGB brighter, so stars come out farther. A plausible secondary contributor [S/V] |

### 1.3 Independent isochrone check

**Method.** For each Jet star, the RGB, HB and AGB loci of a 12.6–13.5 Gyr MIST track (`MIST_2.0_spot_EEPtrk_small.h5`, nearest grid [Fe/H], [α/Fe] = 0.2) were evaluated at the fitted Teff. The distance follows from the observed G/BP/RP and the fitted Av via MINESweeper's photometric NN.

| star | fitted d | RGB @ Teff: logg → d | AGB @ Teff: logg → d | logg needed for 30 kpc |
|---|---|---|---|---|
| j0927m1744 | 54.6 | 2.40 → **32.6** | 1.95 → 54.0 | 2.56 |
| j0926m1747 | 42.6 | 2.22 → **27.3** | 1.86 → 40.5 | 2.21 |
| j0846m3053 | 51.4 | 1.93 → 42.3 | 1.68 → 56.2 | 2.27 |
| j0849m2935 (b2026) | 47.6 | 1.98 → 48.7 | 1.72 → 64.6 | 2.50 |
| j0929m1650 | 39.3 | 2.52 → 31.6 | 2.02 → 54.7 | 2.64 |
| BHBs (HB locus) | 30–34 | | | HB → 29–32 kpc |

**Reading the table.**
- For three of the five giants, the RGB at the fitted Teff lands at 27–33 kpc, consistent with the stream. The adopted AGB solution lands at 40–56 kpc.
- j0846m3053 and j0849m2935 (b2026) stay far even on the RGB, because their fitted Teff (≈ 4980 K) is cool for [Fe/H] ≈ −2.4.
- **The logg needed for 30 kpc (2.2–2.6) is spectroscopically allowed.** For j0927m1744, the spectrum fits slightly *better* at (5163 K, logg 2.40) than at the adopted (5163 K, logg 2.02): legacy χ² 3094.9 vs 3098.6; instrumental 3096.1 vs 3100.1 [V]. MagE's 4800–5500 Å window at S/N ~ 15 has almost no logg leverage in this regime.

### 1.4 Mechanism and posterior structure

**Sampler collapse (j0927m1744).**
- The samples hold 16 319 AGB points (weight 0.989) against 3963 RGB points.
- The best RGB sample sits at Teff 4278 / logg 0.71. The RGB locus at the star's actual Teff (~5160 K) was **never explored**.
- V0.07 (same priors, sampler settings, data and acat; the only commits in between changed paths and `flushnum`) put the star on the RGB at 31.1 kpc.
- This is classic multi-modal nested-sampling collapse: once the live points leave one mode, rwalk with 25 walks never re-enters it.
- Other V0.07→V0.08 Jet flips: j0923m1910 went from 33.2 kpc (HB) to 14.0; j0930m1737 from 39.1 to 15.1.

**Spectral preference amplified by underestimated errors (j0846m3053, j0926m1747).**
- The AGB labels are preferred by Δχ² ≈ 10–30.
- The reduced spectral χ² is 1.5–2.1, so the per-pixel errors are underestimated by about √2. The spectrum's mode preference is over-weighted by ~1.5–2×.
- Agewgt penalises the AGB by only ~2 nats (ln Agewgt −13.4 vs −11.4).

**Young/massive drift.**
- The age prior N(10, 4) truncated to [4, 14] Gyr (`runMS.py:228`) plus a uniform initial mass lets halo giants take 0.85–1.0 M☉.
- This is worth +5–12% in distance and also widens the AGB volume.

**Teff-scale tension between the spectral NN and MIST.**
- This is clearest in the NGC 6397-field stars, which do have parallaxes:
  - TO/SGB stars: the spectrum prefers Teff ≈ 6000–6100 K / [Fe/H] ≈ −2.5. Forcing (6350 K, logg 4.05, [Fe/H] −2.1) costs Δχ² ≈ 130–220 [V].
  - At 6000 K, a 13 Gyr MIST isochrone offers only MS (d ≈ 1.1–1.7 kpc) or SGB (d ≈ 3.2–4.4 kpc). The parallax distance, 1.9–2.4 kpc, sits in the gap.
  - The fit takes the SGB, so distances come out 1.4–1.9× too large at 2.5–4.7σ parallax tension [V].
- For giants the analogous tension pushes metal-poor giants to the hotter AGB branch [S].

### 1.5 Verdict and fix

**Verdict.** The ~50 kpc Jet distances are an evolutionary-stage misassignment of the red giants (AGB/upper-RGB instead of the RGB), not a code or units error. Three things combine:
- dynesty mode collapse, which is not reproducible run to run;
- an over-confident spectral likelihood (no error inflation; a Teff/[Fe/H]/logg scale offset relative to MIST);
- an age prior that permits young, high-mass halo giants.

The BHBs on the HB give 30–34 kpc and should be taken as the stream distance anchor. Distance gradients along Jet are real, so compare at matched stream longitude.

**Fix, in order:**
1. **Now:** quote Jet distances from HB-mode BHBs. Flag giants with a non-negligible second-branch weight in the existing samples. Refit the 5 giants and 4 BHBs with EEP stratification and report RGB-mode and AGB-mode distances with weights (§5).
2. **Age prior for halo/stream targets:** TruncN(12.5, 1.5) on [8, 14] Gyr, replacing N(10, 4) on [4, 14].
3. **Spectral error inflation:** rescale ivar so the best-fit χ²_ν ≈ 1 (two-pass), or fit a fractional jitter.
4. **Fix the LSF** (§4.3) and **tighten the blaze priors** (§4.2). These remove a source of Teff/[Fe/H] drift.
5. **Validate on the NGC 6397-field parallax sample** (22 stars) before trusting any MagE giant distance. It is the cleanest available test of the Teff-scale/isochrone systematic.

**Caveat.** Two stars (j0929m1650 at [Fe/H] −0.96, and j0930m1737) are probably not Jet members, so the "stream distance" they imply is meaningless.

---

## 2. Pipeline comparison: MagE (merlin) vs krieg

krieg details come from its README/CLAUDE.md/MC.md/RUNNING.md, the speedup report and its code. krieg citations are as reported by the sub-audit; spot-check before quoting.

| Aspect | MagE (merlin) | krieg (SDSS-V) | Comment |
|---|---|---|---|
| MINESweeper version | Whatever is installed: today `dynesty3@69608ea`. V0.08 ran 2024-04 to 2026-09, before the 2026-10-13 commits, so with **legacy LSF**; galdist is irrelevant | Requires the fork ≥ 69608ea; sets `lsf_mode` and `galdist_fix` explicitly | MagE should pin the MINESweeper commit and set `lsf_mode` explicitly |
| Photometric bands | Gaia G/BP/RP, PS1 grizy, 2MASS JHK, unWISE W1/W2, SDSS ugriz from gall2 (`runMS.py:19-38`) | Same plus SkyMapper DR4 uvgriz; SDSS from a TAP crossmatch, because **gall2's SDSS columns are broken** (krieg README) | **MagE still uses gall2 SDSS** [S: check whether the same breakage affects MagE] |
| Photometric floors | Gaia 0.05; PS 0.02; 2MASS 0.05; WISE 0.05; SDSS 0.02 (u 0.05) (`runMS.py:116-152`) | Gaia 0.05; PS 0.03; 2MASS/WISE/SMSS/SDSS 0.05 (`photconfig.py`) | MagE's PS/SDSS floors are tighter. Neither tightens Gaia, which loses colour-Teff leverage (§1.4) |
| Saturation cuts | PS ≤ 14, 2MASS ≤ 5, WISE ≤ 8, SDSS ≤ 12 (`runMS.py:117,122,127,132`) | PS 14, 2MASS 5, WISE 8, SDSS 14, SMSS 14/15.5 | MagE's SDSS bright limit of 12 is too permissive; SDSS saturates near r ≈ 14 |
| Masked photometry | `acat.filled(99.0)` then the 5 < m < 90 cut (`getdata.py:24`, `runMS.py:107-111`) | Had a masked-h5 fill bug, fixed (MC.md) | MagE is OK because masked values become 99 and are cut [V by reading] |
| Spectrum window | 4800–5500 Å (`getdata.py:59-60`) | 4700–5500 Å | Similar. Both use 4450–5650 NN coverage |
| Pixel rejection | mask==0 → ivar = 0; finite flux; ivar > 0; 10σ outliers vs a 5-pixel median filter (`getdata.py:54-81`) | ivar > 0, wresl > 0; BOSS AND_MASK only in the coadd branch | Comparable |
| Normalisation | Divide by the median (`getdata.py:91-94`); cubic Chebyshev blaze, priors N(1, 0.5), N(0, 0.5), N(0, 0.5), N(0, 0.25), truncated at ±5σ (`runMS.py:232-234`) | Same structure, priors N(1.1, 0.10), N(0.05, 0.05), N(0, 0.05), N(0, 0.02) | krieg found wide blaze priors cause continuum–abundance degeneracy and under-convergence. **MagE's are 5–12× wider.** The observed V0.08 pc_1 IQR is −0.02 to 0.10 |
| Spectral errors | 1/√ivar, no floor or inflation (`runMS.py:167`); median χ²_ν = 2.1 (16–84%: 1.7–4.2) [V] | No floor; BOSS ivar is *over*-dispersed (χ²_ν ≈ 0.57) | **Opposite sign.** MagE's errors are underestimated, so posteriors are over-confident and modes over-separated |
| LSF | Arc-line σ(λ) linear fit (one order, 6 nights) × 0.5, passed as a per-pixel array; legacy smoothing ignores the NN native R; Vrot free (Beta(1.05, 1.5) on [0, 250]) | Calibrated per-pixel σ (κ ≈ 1.09–1.12 × WDISP), `lsf_mode='instrumental'`, Inst_R fixed at 1 (calibrated against a free scale whose median was 0.982), **Vrot fixed at 0** | See §4.3. krieg showed free Vrot absorbs LSF errors; MagE shows exactly this (Vrot ≈ 26 km/s) |
| Distance prior | U(max(1, 1000/(ϖ+10σ)), 250 kpc) in pc plus N(ϖ, σ) on 1000/d (`runMS.py:195-230`). No Galactic prior | GALAGE on, so the Dist transform is n(d) (fixed in `galdist_fix`), window ±4σ, plus parallax | **MagE does not have krieg's bug** [V]. MagE has no density/selection prior, which is defensible for a distant-halo-targeted sample but leaves the EEP modes un-arbitrated |
| Parallax | `GAIAEDR3_PARALLAX_CORRECTED` (gall2 zero point), no floor | Same column, no floor | Consider a 0.01–0.02 mas floor (H3 uses 0.02 per the krieg README) |
| Av prior | TruncN(μ = Av_SFD, σ = 0.15 Av_SFD) on [0, 3 Av_SFD], Av_SFD = 3.1 × 0.86 × E(B−V) (`runMS.py:96-97,225`) | TruncN(Av_SFD, max(0.1, 0.5 Av_SFD)) on [0, 2 Av_SFD]; U for Av ≥ 2 | MagE's σ is very tight (0.002 mag at E(B−V) = 0.005). It forces the full column on nearby dwarfs and makes hot-star fits violate the prior by 5–6σ (NGC 6397 BHBs: Av 0.02–0.09 vs prior 0.33–0.59) |
| Age prior | TruncN(10, 4) on [4, 14] Gyr, non-pv (applied in lnprior on the derived age) (`runMS.py:228`) | U[4, 17] plus GALAGE halo 8–14 N(12, 2); notes a 14 Gyr pile-up | MagE: 169 / 797 medians > 13.7 Gyr (pile-up at the wall) and 49 < 4.3 Gyr; young/massive bias for halo giants (§1) |
| EEP / mass | EEP U[100, 808], initial mass U[0.2, 3.0], [Fe/H]_init U[−4, 0.5], [α/Fe] U[−0.2, 0.6]; ageweight on, Kroupa IMF, mistdif on | Identical | 30 MagE medians sit at the EEP = 808 wall (cool luminous giants); 9 at [Fe/H] = −4; 68 at the [α/Fe] edges [V] |
| Vrad | U(−500, 500) (`runMS.py:87-88,235`) | ±50 km/s about the XCSAO RV, or ±500 | MagE: 11 fits pinned at ±500 (failed) [V]. Use a CCF prior estimate as krieg does |
| Sampler | Static, `multi`, `rwalk`, walks 25, nlive 500, bootstrap 0, dlogz 0.01, no seed (`runMS.py:203-213`; `fitstar.py:343-358`) | Dynamic, `multi`, `rwalk`, walks 64, nlive 128 (+10 batches of 64); or JAX SMC with EEP strata (100, 454, 605, 808) | krieg found static vs dynamic, nlive and dlogz did **not** fix mode choice; stratification did. MagE's Static path avoids the stale-weight bug in the Dynamic batch output |
| Posterior summary | Weighted 16/50/84 percentiles; drop Pr < 1e-10 (`calcpars.py:268-307`); χ² evaluated at **marginal medians** (`calcpars.py:120-127,194-211`) | Same, plus q05/q95, distance-bimodality KDE and stratum weights | MagE lacks bimodality diagnostics |
| Kinematics | 50 000 draws from a truncated Gaussian(Dist median, mean(lerr, uerr)) × Gaussian Vrad × astrometric MVN (`phaseafy.py:137-150`) | 1000 MC draws (krieg `calcpars.py:401`); details not audited | MagE ignores posterior shape and bimodality |
| Post-fit calibration | None; no RV zero point; spectral flexure skipped (`radagast.py:132`) | None applied for labels (APOGEE recalibration measured, not applied); recommended floors 6% distance, 0.07 [Fe/H], 0.06 [α/Fe]; RV wavelength zero point fixed | MagE vs H3 (61 clean stars): ΔTeff +51 K, Δlogg +0.02, Δ[Fe/H] −0.14, Δ[α/Fe] +0.03, ΔVrad +2.6 km/s, ΔVrot +26 km/s [V] |
| Flags | FLAG = −1 everywhere; duplicate logic commented out (`06_mkrcat.py:201-214,339-356`) | FLAG from 10 conditions, including χ² and convergence | — |

---

## 3. Bugs, ranked

Severity: **H** = corrupts science outputs now or on the next run; **M** = corrupts a subset or a derived product; **L** = latent or cosmetic.

### H1. LSF semantics changed underneath merlin, and the current LSF is already biased [V]

**Where:**
- `getdata.py:13,83-89`: σ_arc(λ) × 0.5.
- `runMS.py:168,188-193,239`: the per-pixel array is passed as fixed `Inst_R`, with no `lsf_mode`.
- MINESweeper `genmod.py:84-90` / `fitstar.py:83-84`: the default became `'instrumental'` in `69608ea` on 2026-10-13.

**Current state (legacy, V0.08):**
- The kernel σ_k = 0.5 σ_arc is convolved onto an R = 12k network (σ_nat = λ/28258).
- Effective σ = 0.258–0.271 Å, i.e. R ≈ 7900–8600, against the arc-measured 0.378–0.387 Å (R ≈ 5300–6200).
- The missing Gaussian σ is 14–18 km/s, and Vrot absorbs it. V0.08 medians:
  - science giants: Vrot 25.9 km/s (IQR 22.7–30.3);
  - science dwarfs: 33.6 km/s;
  - vs H3 for the same stars: +26.3 km/s (H3 median 1.5 km/s).
- A rotation kernel is not a Gaussian, so line *shapes* are misfit; this can bias [Fe/H] and Teff [S].
- The correct legacy-mode factor would have been 0.86–0.90, not 0.5.

**Next run (instrumental default):**
- σ_k² = (0.5 σ_arc)² + Δpix²/12 − σ_nat², giving effective R ≈ 9300–10400. That is even sharper, so Vrot inflates further.
- `calcpars.bfspec` builds `GenMod()` with the new default (`calcpars.py:50`), so even `--skipfit=1` reprocessing of V0.08 now computes χ²_spec with a different LSF from the one used in the fit.

**What a test shows:**
- With instrumental mode and the full σ_arc, the free Vrot goes to 0, and χ² is ~4–17 worse than legacy×0.5+Vrot (§1.2 test).
- So the *stellar* LSF is narrower than the arc LSF, probably because seeing is smaller than the slit, plus coadd resampling.
- The right scale is ≈ 0.85–0.9 of σ_arc in instrumental mode. It should be fitted, not guessed.

**Fix:**
- Set `inputdict['spec']['lsf_mode']='instrumental'` and `res_fac = 1.0`.
- Pass σ_arc as `inputdict['spec']['wresl_array']`.
- Fit `Inst_R` as a scale, TruncN(0.9, 0.1) on [0.6, 1.2], on calibration stars. Then fix it (per night if it varies) and fix Vrot = 0, or use a tight prior for giants.
- Pin the MINESweeper commit in the README/env.

### H2. EEP mode collapse, not reproducible run to run [V]

This is a methodological issue, not a code typo, but it is the largest error source. See §5.
- 567 refits: 21.5% branch flips, 9.2% with Δd > 30%.
- 36 repeat-epoch pairs: 7–8 disagree at > 3σ in distance.

### H3. `getdata` ignores the catalogue; sub-catalogue ACAT_IDs are stale [V]

**Where:**
- `getdata.py:23` always reads `catalogs/mage_acat.fits`.
- `04_runms_star.py:16-21` reads `catalogs/<catalog>_acat.fits`, takes row `ind`, and passes that row's `ACAT_ID` to `getdata`, `calcpars`, `compmod` and `corner`.

**Failure:**
- `rvs_acat.fits` (6 rows) carries ACAT_IDs 14, 42, 51–54 from an old numbering.
- After `03_merge_acat.py:42-44` re-sorted and renumbered on 2026-09-17, **all 6 now point at different stars** in `mage_acat`.
- Running `05_runms_cat.py --catalog=rvs` would fit the wrong stars and write `samples/rvs/...` named after them, with no error.
- `h3cal_acat.fits` (used by `nb/05_h3cal`) no longer exists on holystore.

**Fix:** pass the catalogue through to `getdata`, and look up by (GAIAEDR3_ID, date), never by ACAT_ID across catalogues. Regenerate the sub-catalogues from `mage_acat` with a selection column instead of copies.

### H4. Silent failures and missing fit-status flags [V]

**Silent drops in `calcpars.py`:**
- `calcpars.py:256-266` returns without writing anything when the sample file is unreadable or `delta(log(z))[-1] > 0.01`.
- 2 stars were dropped this way, with dlogz = 99.9 and 71.8:
  - hip108327 2022_12_18;
  - j0951m1114 b2024_03_30, from "Random walk sampling appears to be stuck" (`logs/mage/V0.08/573.err`).

**Silent drops in `06_mkrcat.py`:**
- `06_mkrcat.py:185-190` prints "failed!!!" and leaves NaNs.
- FLAG is always −1 (`06_mkrcat.py:298`), so users cannot tell "not fitted" from "fit failed" from "fine".

**Unfitted rows:**
- 24 acat rows have no `.pars`: the 17 b2024_03_31 duplicates, 2 non-converged, and 5 standards never sampled.
- The never-sampled standards are hip42011 / hip83541 b2024_03_30, hip66765 / hip96085 b2024_05_01 and hip51633 b2024_03_31.

**Pathological fits in the rcat with no flag:**
- 11 with Vrad pinned at the ±500 km/s wall.
- Posteriors collapsed to a point: j0931m1657 b2026_04_06 has all quantiles equal; j0954m1020 b2024_03_30 has Dist_lerr = 0.001 kpc.
- 30 at the EEP = 808 wall.
- 169 at the 14 Gyr age wall.
- 217 with χ²_phot/nbands > 5.

**Fix:**
- Write a status code to `.pars` on every exit path.
- Add a `MS_STATUS` column and fill FLAG along krieg's lines: Vrad within 20 km/s of the edge, EEP/[Fe/H]/age wall, χ² thresholds, RUWE, nbands, collapsed posterior (ESS or a zero-width IQR).

### M1. HIP standards matched to faint neighbours [V]

**Where:** `02_xmatch_gall.py:103-111`. `rvs`/`tell` targets (no tdb source_id) take the nearest gall2 source within 20″, with no magnitude sanity check.

**Effect:**
- 6 acat rows have G = 18.3–20.5 for 6th–7th-magnitude HIP stars: hip58345, hip83541 (×3), hip101997, hip72688.
- Their photometry and parallax belong to a background star, so their MINESweeper fits, used as RV standards, are meaningless.

**Fix:**
- Require the match source_id = `tdb_source_id` when available.
- Otherwise require |G_match − G_expected| < 1 mag, or choose the brightest source within 20″.

### M2. Circularity units mismatch [V]

**Where:** `phaseafy.py:42-52,274-278`.
- The `maxLcirc_arr` grid is built from `gp.MilkyWayPotential().energy(...).value`, i.e. kpc²/Myr², over E ∈ [−0.175, 0].
- It is then interpolated at E_tot/1e6 with E_tot in km²/s². 1 kpc²/Myr² = 9.56 × 10⁵ km²/s².
- L_max is in kpc·kpc/Myr but is divided as if in 10³ kpc km/s.

**Effect:** numerically, `circLz`/`circLtot` are **low by 8.6–13.2%** for E = −0.06 to −0.15 × 10⁶ km²/s² (pipeline 1.006 vs correct 1.159 at E = −1.5 × 10⁵).

**Fix:** convert E to kpc²/Myr² before interpolating, and L_max to kpc km/s (× 977.79).

### M3. Kinematics ignore the posterior shape [V by reading]

**Where:** `phaseafy.py:137-150`. Distance draws come from a truncated normal at the median with σ = mean(lerr, uerr), on [0, 200] kpc. Vrad draws are an independent Gaussian.

**Effect:**
- For bimodal posteriors (26% of stars have a second branch > 5%), E, L and their errors describe a fictitious unimodal star.
- For the j0923m1910 2023_06_11 case, the median (14 kpc) lies in the gap between the 11 and 33 kpc modes.

**Fix:** resample the dynesty samples (`resample_equal`) and push the joint (Dist, Vrad) draws, with astrometry, through gala. Report per-mode kinematics for multimodal stars.

### M4. Age prior wall and young-age pull [V]

**Where:** `runMS.py:228`.
- 169 medians > 13.7 Gyr and 187 with q84 > 13.9: piled up at the hard 14 Gyr truncation.
- Halo giants drift to 5–9 Gyr and 0.85–1.0 M☉, which inflates distances (§1).

**Fix:** use a population-appropriate prior (halo/stream TruncN(12.5, 1.5) on [8, 14]), and consider extending the wall to 14.5 for MIST metal-poor offsets.

### M5. Spectral χ² ignores model error [V]

- Median χ²_ν,spec = 2.12 (16–84%: 1.70–4.24), so the errors in `runMS.py:167` are underestimated.
- At high S/N, the spectrum overrides the parallax and Av priors by 5–12σ. This is seen in the NGC 6397 BHBs: Av 5.7σ below the prior, [Fe/H] pinned at −3.9 against the cluster's −2.0, d = 2× the parallax distance.

**Fix:**
- Pass 1: fit; pass 2: scale ivar by 1/χ²_ν (or fit a jitter term s, with σ² → σ² + (s·f)²).
- Add the empirical floors that krieg measured (or measure MagE's on the NGC 6397 field).

### M6. RV zero point [V/S]

- ΔVrad vs H3 is +2.58 km/s (MAD 1.7, n = 61).
- Spectral flexure is skipped (`radagast.py:132`), and arcs are taken after each science frame.

**Fix:** use the `rvs` standards (once the crossmatch is fixed) for a per-night zero point, or apply a sky-line flexure correction.

### L1. Stale-file delete is dead code [V]

- `04_runms_star.py:41` builds `{OUTDIR}{CATALOG}/{VER}/...` without `samples/`. The logs print `.../mage/mage/V0.08/..._samp.dat`.
- `os.path.exists` is never true, so the delete never runs.
- This is harmless because `fitstar._initoutput` opens with `'w'` (`fitstar.py:243`). It would matter if a partial gzipped sample (`calcpars.py:254-260` falls back to `.gz`) shadowed a new run.

### L2. Positional index vs ACAT_ID [V]

- `05_runms_cat.py:78-84` submits ACAT_ID *values* as array indices.
- `04_runms_star.py:17` uses them as *positional* row indices.
- They are equivalent only because `ACAT_ID == arange` today (verified) and the file is not re-sorted. Use `mattab[mattab['ACAT_ID']==ind]`.

### L3. Renumbering hazards beyond H3 [V]

- `03_merge_acat.py:44` renumbers on every run. The `.pars` files store the old ACAT_ID (written from `photcat` at `calcpars.py:290`).
- SLURM logs are named `%a` (= ACAT_ID): `slurm/runms_template.txt:9-10`. They are overwritten on resubmission and refer to different stars after renumbering. Only 131 V0.08 logs survive.
- Name logs by Gaia ID and date (e.g. `echo` to a per-star log), or by `%A_%a`.

### L4. χ² at marginal medians [V by reading]

- `calcpars.py:120-127,194-211` evaluates the model at per-parameter medians, which is not a self-consistent point and is meaningless for bimodal posteriors.
- Prefer the maximum-likelihood sample, or the posterior-mean χ² over 100 resampled draws.

### L5. Dead and NaN columns [V]

- `Inst_R` is all NaN in the rcat. It is an array, so it is written as `nan` to the samples (`fitstar.py:403-406`).
- `--sel` is parsed but unused (`05_runms_cat.py:24,35`).
- `runMS.py:332` declares `--npoints` as `type=str`, which would break `NestedSampler(nlive=…)` if run directly.
- `calcpars.py:219-220` calls `getdata(index=...)`, which does not exist.

### L6. Duplicate handling [V]

- `06_mkrcat.py:339-356` is commented out, `dup` is all 0, and the 17 b2024_03_31 duplicate rows sit in the rcat as NaN rows.
- The commented code also refers to `rcat['SNR']`, which does not exist; it should be `spec_snr`. Re-enabling it as written would crash.
- 64 Gaia IDs appear more than once, mostly genuine repeat epochs. They should be flagged and optionally combined.

### L7. Resolution calibration is thin [V by reading]

`nb/01_measure_res.ipynb` cell 12:
- Uses only `wv_fits[5]`, a single order, from the 6 nights then on scratch.
- Fits the arc line in native pixel space; coadd resampling is not included.
- Uses a hard clip of 0.2 < σ < 0.65 and a linear fit extrapolated across 4800–5500 Å.

Re-measure on all nights and the orders that cover the window, ideally from sky lines or telluric-free stellar lines in the coadds.

### L8. No RNG seed [V]

`fitstar.py:343-358` passes no `rstate`. Runs are not reproducible, so mode flips cannot be replayed. Pass `rstate=np.random.default_rng(seed)` and log the seed.

### L9. Av prior extremely tight at low E(B−V) [V]

- σ = 0.15 Av (`runMS.py:225`) means 0.002 mag at E(B−V) = 0.005. 8 stars have E(B−V) < 0.01.
- It also assumes the full SFD column for nearby dwarfs.
- Use σ = max(0.03, 0.3 Av) and a lower bound of 0.

---

## 4. Other quantitative findings

### 4.1 V0.08 posterior census (797 sample files) [V]

**Convergence and effective sample size:**
- ESS ≥ 1000 for all but 2 files (the 2 non-converged).
- Max single-sample weight ≤ 0.027.

**Branch structure:**

| Quantity | Count / value |
|---|---|
| Dominant branch | RGB 462 · CHeB 141 · AGB 110 · MS/SGB 84 |
| Second branch weight > 5% | 210 (26%) |
| Second branch weight > 20% | 100 |
| Second branch weight > 30% | 60 |

Pairs where the second branch carries > 5% weight:

| Pair | Count |
|---|---|
| RGB↔AGB | 121 |
| RGB↔CHeB | 67 |
| CHeB↔AGB | 7 |
| MS↔RGB | 12 |
| MS↔CHeB | 3 |

- Dwarf/giant split (logg 3.5) with 5–95% mixing: only 16.
- So **the dominant degeneracy is RGB vs CHeB vs AGB** at logg ≈ 1.5–2.5 (as in krieg), with MS/BHB-vs-HB for hot stars.

**Bimodality rate by selection:** highest in pscpl2/3 (0.65), d80 (0.50), h3 (0.39), d90 (0.36) and d100 (0.30).

### 4.2 Blaze coefficients

- Posterior medians: pc_1 IQR −0.019 to 0.096; pc_2 −0.007 to 0.017; pc_3 −0.009 to 0.013. Extremes reach ±0.5–1.2, which are pathological fits.
- Priors of N(0, 0.1), N(0, 0.05), N(0, 0.05) for pc_1–3 would contain 95% of the stars and cut the continuum–abundance degeneracy krieg found.

### 4.3 LSF numbers [V]

| λ (Å) | σ_arc (Å) | R_arc | σ_NN | eff. σ legacy×0.5 | eff. σ instrumental×0.5 | ideal legacy factor |
|---|---|---|---|---|---|---|
| 4800 | 0.387 | 5262 | 0.170 | 0.258 (R 7912) | 0.219 (R 9308) | 0.899 |
| 5150 | 0.383 | 5713 | 0.182 | 0.264 (R 8275) | 0.222 (R 9861) | 0.879 |
| 5500 | 0.378 | 6176 | 0.195 | 0.271 (R 8606) | 0.225 (R 10373) | 0.857 |

- The coadd pixel is 0.35–0.42 Å (22.5 km/s), so the LSF FWHM is about 2.3 px: marginally sampled. Pixel integration (Δpix²/12) is therefore not negligible.
- The arc σ was measured in native pixels, so instrumental mode adds integration a second time [S, small].

### 4.4 Comparison with H3 (rcat V4.0.5, 61 clean overlaps) [V]

| Label | MagE − H3 |
|---|---|
| Teff | +51 K (MAD 18) |
| logg | +0.02 (MAD 0.06) |
| [Fe/H] | −0.14 (MAD 0.08) |
| [α/Fe] | +0.03 |
| Vrad | +2.6 km/s |
| Vrot | +26 km/s |
| Av | +0.01 |

- Distance ratio median: 1.047.
- 12 / 61 (20%) differ by more than 30%. Catastrophic cases:
  - j0858m0132: MagE giant at 49 kpc vs H3 dwarf at 1.5 kpc;
  - j0436m0804: 3.2×;
  - j2135m1127: 0.27×;
  - j2138m0206: 0.46×.

### 4.5 Repeat-observation consistency (36 independent pairs) [V]

Pairs with > 3σ distance disagreement:

| Star | Distances |
|---|---|
| j2059p0305 | RGB 6.4 vs MS 2.1 kpc, Δlogg 0.88 (48σ) |
| j0925m1858 | CHeB 33 vs MS 11 kpc |
| j0954m1020 | MS 9.7 vs RGB 22 kpc |
| j1803m7231 | 39.6 vs 6.0 kpc |
| j0209p0517 | 41.8 vs 32.4 kpc, with Vrad at the wall in one epoch |
| j1954m6441 | 80 vs 45 kpc |

The fitted errors are too small to cover these differences, so the posteriors are over-confident.

### 4.6 Parallax test [V]

For stars with ϖ/σ > 5 and RUWE < 1.4:
- **rvs/tell standards** (n = 78; bright, nearby): median d·ϖ = 1.000, so they are unbiased.
- **Science stars** (n = 26, essentially the NGC 6397 field): median d·ϖ = 1.81, pull −5.0σ, and 88% have pull < −2. Split by logg:
  - giants: d·ϖ 2.14;
  - logg ≥ 3.5: d·ϖ 1.61.

This is the strongest available evidence that MagE distances for faint metal-poor stars are biased high, independent of Jet.

### 4.7 Globular-cluster fields [V, caveat]

The "ngc*" selections are spread over tens of degrees (extratidal or debris candidates), so cluster distances apply only approximately.

| Field | n | median d / Baumgardt distance |
|---|---|---|
| NGC 6397 | 22 | 1.80 |
| NGC 5904 | 17 | 1.59 |
| NGC 1851 | 5 | 1.37 |

- NGC 6397-field RVs (18–50 km/s) are consistent with debris.
- [Fe/H] medians are −2.54 / −1.63 / −1.76, against cluster values of about −2.0 / −1.3 / −1.2.
- That is a consistent **−0.3 to −0.6 dex [Fe/H] bias** that co-varies with a cool Teff (§1.4).

---

## 5. EEP degeneracy: diagnosis and recommended settings

### 5.1 Mechanism

1. **The multimodality is real, but it is a weakness of the data, not of the code.**
   - At fixed (Teff, [Fe/H]), MIST offers several (logg, L) solutions: MS/turnoff, SGB, lower RGB, RHB/HB (CHeB), upper RGB and AGB.
   - MagE's 4800–5500 Å spectrum at S/N 10–40 constrains logg weakly. The spectral χ² changes by fewer than 5 units over Δlogg = 0.4 for giants and turnoff stars (§1.3, §1.4).
   - The parallax is uninformative for most targets: 688 / 819 have ϖ/σ < 3.
   - So photometry plus the isochrone plus the priors set L, and L has several isochrone solutions.

2. **The modes are separated by valleys.** The Agewgt (evolutionary-speed) term creates deep troughs at the RGB tip and before the HB (krieg: EEP ~600–631). The modes are thin, curved ridges in (EEP, mass, [Fe/H], Dist) space.

3. **Dynesty with `multi` + `rwalk` has two failure points:**
   - Bounding ellipsoids are split on the live-point distribution. Once a mode holds 0–2 live points it is dropped from the bound.
   - rwalk with 25 steps cannot cross a valley, so the mode is never re-populated.
   - With nlive = 500 and a mode holding prior mass ~1e-3 of the prior volume at the time of the split, the expected occupancy is less than one point. The mode is lost at random, which is why V0.07 and V0.08 disagree for 21% of stars.

4. **Over-confident likelihoods make it worse.** χ²_ν ≈ 2 inflates every Δln L between modes by about 2×, so the posterior concentrates on whichever mode survives.

5. **krieg's evidence:**
   - static vs dynamic, more nlive, smaller dlogz and walks 64 did not stabilise the mode choice;
   - EEP stratification with evidence combination did (5% → <1% unstable; logg outliers 6.9% → 2.5%).

### 5.2 Recommended configuration (CPU dynesty)

**Primary: EEP-stratified fits.**
- For each star, run k = 4 independent dynesty fits with `priordict['EEP'] = {'pv_uniform': [a_k, b_k]}` over:
  - [100, 454) MS/turnoff/SGB;
  - [454, 605) RGB;
  - [605, 707) CHeB/HB;
  - [707, 808] AGB.
- Combine with weights W_k = Z_k · (b_k − a_k)/708, and resample each stratum's samples by W_k.
- This is exact because the EEP prior is uniform and all other priors are identical across strata. Agewgt is in the likelihood, so it is included in Z_k.
- Write `w_MS`, `w_RGB`, `w_CHeB`, `w_AGB` and per-stratum medians of Dist, logg and EEP to the `.pars` file.
- Cost: four unimodal fits at nlive 300 cost roughly the same as one bimodal nlive-1000 fit. V0.08 median runtime was about 2 h, so 800 stars come to roughly 4–6 k core-hours.
- Optionally skip a stratum when a 50-point pilot gives ln Z_k more than 15 below the best.

**Per-stratum sampler settings:**
- `samplertype='Static'`. This avoids the Dynamic stale-weight bug documented in krieg.
- `npoints = 300–400`.
- `samplerbounds='multi'`.
- `samplemethod='rslice'` with `slices = 3–5`. Slice sampling crosses the curved EEP–mass ridges far better than rwalk. If rwalk is kept, use `walks = 64` (krieg).
- `bootstrap = 0`, but keep dynesty's default `enlarge = 1.25`. Do not use `bootstrap > 0` with 12 dimensions; it is very slow and was not needed.
- `delta_logz_final = 0.1`. 0.01 only adds iterations in the tail and buys nothing for the posterior; it also has to agree with the convergence test in `calcpars.py:261`.
- `first_update = {'min_ncall': 5000, 'min_eff': 10}`. This stops early bounds from collapsing.
- Set `maxcall` to about 5e6 and set a seed.
- Uncomment and pass `update_interval` (`fitstar.py:351`) as about 0.6 × nlive per update for rslice.

**If stratification is not adopted (fallback):**
- nlive ≥ 1000, `rslice`.
- Run ≥ 2 seeds per star and flag disagreement.

**Priors to change at the same time:**

| Parameter | Current | Proposed | Why |
|---|---|---|---|
| Age (halo/stream selections d80/d90/d100/jet/psc*/h3/ngc*) | TruncN(10, 4) on [4, 14] | TruncN(12.5, 1.5) on [8, 14] (or 14.5) | Removes the young/massive drift (+5–12% d) and the AGB volume at young ages |
| Age (rvs/tell/hvs/kd6/ylgr) | same | U[1, 14] | Not old populations |
| Av | TruncN(Av, 0.15 Av) on [0, 3 Av] | TruncN(Av, max(0.03, 0.3 Av)) on [0, max(3 Av, 0.1)] | Too tight now; hot stars violate it |
| Vrad | U(±500) | U(v_CCF ± 150), with v_CCF from a quick CCF against a template | Removes 11 wall failures; ±600 for hvs |
| Vrot | Beta(1.05, 1.5) on [0, 250] | Fixed 0 for Teff < 6500 K; TruncN(0, 30) on [0, 300] for hotter stars | Stops Vrot from absorbing LSF error (krieg lesson) |
| Inst_R (scale on σ_arc) | fixed, × 0.5 | Calibrate a free TruncN(0.9, 0.1) on [0.6, 1.2], then fix | §4.3 |
| Blaze | N(1, .5), N(0, .5), N(0, .5), N(0, .25) | N(1, .2), N(0, .1), N(0, .05), N(0, .05) | §4.2 |
| Parallax | N(ϖ, σ) | N(ϖ, √(σ² + 0.015²)) | Guards the zero-point systematic |
| Spectral errors | raw | ivar /= χ²_ν(pass 1), floored at 1 | §3 M5 |
| EEP upper | 808 | Keep, but flag the wall | 30 stars sit at 808; check whether MIST TP-AGB coverage is needed |

**Diagnostics to add to `calcpars`:**
- stratum weights;
- q02/q98 for EEP, logg and Dist;
- a distance-bimodality KDE (krieg `calcpars.py:346-366`);
- Kish ESS.

---

## 6. Validation plan

**Test set** (about 160 fits; selection lists can be made from `mage_acat` + V0.08 `.pars`):

| Group | N | Truth / purpose |
|---|---|---|
| NGC 6397-field stars with ϖ/σ > 5 | 22 | Parallax distance: the d·ϖ = 1 test. Also [Fe/H] vs −2.0 for RV members |
| H3 overlap (clean) | 61 | R = 32k labels and distances |
| Jet stream | 9 unique (5 giants + 4 BHBs) | Giant distance vs BHB distance at matched stream longitude |
| V0.07 / V0.08 flip stars | 30 (the largest Δd) | Seed stability |
| Repeat-epoch pairs | 12 discordant + 12 concordant | Cross-epoch consistency |
| RV standards (after the crossmatch fix) | ~15 | RV zero point, Teff/logg of known HIP stars |

**Configurations** (3 seeds each, through `05_runms_cat.py --overwrite` with a new catalogue and version per configuration):
- **C0**: V0.08 baseline, with legacy `lsf_mode` set explicitly so it reproduces the old behaviour.
- **C1**: LSF fix (instrumental, res_fac = 1, Inst_R scale free, Vrot fixed or tight).
- **C2**: C1 + EEP stratification + rslice.
- **C3**: C2 + new age/Av/blaze priors + spectral error inflation.

**Pass criteria for adopting C3 as V0.09:**
1. Seed stability: branch agreement ≥ 95% across 3 seeds; per-stratum weights stable to ≤ 0.1; ≤ 2% of stars with Δd > 20% between seeds (C0 expectation: ~10%).
2. NGC 6397 field: median d·ϖ within 1.00 ± 0.10 and median pull within ±1σ (C0: 1.81, −5σ).
3. H3 overlap: distance-ratio median within 1.00 ± 0.05; > 30% outliers ≤ 5% (C0: 20%); Δ[Fe/H] and ΔTeff reported. Use these to decide whether a post-hoc calibration is needed.
4. Jet: giant RGB-mode (or mixture) distances agree with BHB distances at matched longitude within 15%.
5. Vrot for metal-poor giants (where free): median < 8 km/s. Fitted Inst_R scale consistent across nights; adopt per-night values if not.
6. Runtime: ≤ 3× C0 per star.

**Ablation:** if C2 alone passes 1 but not 2–4, the residual is the Teff-scale / [Fe/H] systematic (§1.4). Then try:
- tightening the Gaia floors to 0.02 (more colour-Teff leverage);
- a photometric Teff prior;
- extending the spectral window if the reduction allows.

---

## 7. Prioritised improvement plan

| # | Item | Effort | Impact |
|---|---|---|---|
| **Quick fixes (≤ 1 day each)** | | | |
| 1 | Set `lsf_mode` explicitly in `runMS.py` (and `calcpars.GenMod`) and pin the MINESweeper commit; until C1 is validated, keep `'legacy'` to reproduce V0.08 | 15 min | Prevents a silent change in all future fits and reprocessing |
| 2 | Status/FLAG: write `.pars` on every exit; flag Vrad walls, EEP/age/[Fe/H] walls, collapsed posteriors, χ² cuts; fix the dup logic (`spec_snr`) | 0.5 day | Users stop consuming 11+ failed fits and NaN rows blindly |
| 3 | `getdata(catalog=…)`, lookup by (Gaia ID, date); regenerate the `rvs` sub-catalogue; `04_runms_star` selects by ACAT_ID | 1 h | Removes the wrong-star hazard |
| 4 | Crossmatch: require a source_id match or a magnitude sanity check for rvs/tell | 1 h + rerun 02–03 | Fixes 6 standards |
| 5 | Fix circularity units; fix the sample path in `04_runms_star.py:41`; add a seed | 1 h | 9–13% correction to circLz/circLtot |
| 6 | Report Jet distances from HB-mode BHBs; caveat the giants (§1.5) | 1 h | Unblocks the collaborator |
| **Medium (days)** | | | |
| 7 | EEP stratification wrapper (4 fits + evidence combination + diagnostics) | 2–3 days | Removes the dominant random distance error (≈ 9% of stars off by > 30%) |
| 8 | LSF recalibration: re-measure σ(λ) on all nights and orders; fit the Inst_R scale on H3 + rvs stars; fix Vrot | 2 days | Removes the Vrot +26 km/s artefact; likely improves [Fe/H]/Teff |
| 9 | Prior update (age by selection, Av, Vrad from CCF, blaze) plus spectral error inflation | 1 day | Removes the young-age distance inflation and over-confidence |
| 10 | Kinematics from posterior samples; per-mode E/L | 1 day | Correct orbital errors for bimodal stars |
| 11 | Validation campaign (§6) | ~2 days of human time, ~5 k core-hours | Go/no-go evidence for V0.09 |
| **Larger (weeks)** | | | |
| 12 | Teff/[Fe/H] scale vs MIST: calibrate on the NGC 6397 field + H3 + any GC members; decide between a post-hoc calibration (krieg-style, measured and then optionally applied) and a photometric Teff prior | 1–2 weeks | Addresses the systematic d·ϖ = 1.6–2.1 bias that stratification alone will not fix |
| 13 | RV zero point per night from standards, or sky-line flexure | 3 days | Removes the +2.6 km/s offset |
| 14 | Wider spectral window or bluer orders (krieg: most Fisher information is at 3800–4500 Å; Ca H&K for [α/Fe]); needs an NN trained to cover it | weeks | Better logg/[Fe/H]; may break the degeneracies at the source |
| 15 | Optional: port krieg's stratified SMC (CPU, ~45 core-min per star) if dynesty stratification is too slow | 1 week | Reproducible mixtures |

---

## 8. Open questions

1. **Expected Jet distance.** Is "~30 kpc" a single number, or the BHB distance at the observed stream longitudes? The Jet has a distance gradient. The MagE BHBs give 30–34 kpc at RA ≈ 140°.
2. **gall2 SDSS photometry.** krieg found the gall2 SDSS columns broken and dropped them. MagE still uses them (`runMS.py:33-37`). Is the breakage the same? [S] Check against SDSS DR13 for a few MagE stars.
3. **What are the "ngc6397" targets?** Extratidal or debris candidates? This determines whether they can serve as a distance-truth sample beyond the parallax test.
4. **Why is the stellar LSF narrower than the arcs?** Seeing vs slit width, or coadd resampling? Is it night-dependent? This decides between a global Inst_R scale and a per-night one.
5. **Teff scale.** Is the cool-Teff / low-[Fe/H] preference for turnoff stars a NN (C3K) systematic, a MagE flux-calibration or blaze-stitch artefact near Hβ (4800–4900 Å sits at an order overlap), or a MIST turnoff-temperature offset? Refit the NGC 6397 TO stars with Hβ masked (`getdata(mask_hbeta=True)` exists but is a no-op in merlin) as a quick test.
6. **217 stars with χ²_phot/nbands > 5.** These are mostly calibrators and hot stars, but about 100 are science stars. Which band drives it? This is worth a per-band residual table.
7. **Unfitted standards.** Five b2024_03_30/03_31/05_01 standards were never sampled and have no logs on disk. Were they submitted at all?
8. **Coadd mtimes.** Two coadds in `data/reduced/v0/` carry an mtime of today (2026-10-15). Something touched them during this audit window, presumably another process. Worth confirming they were not regenerated unexpectedly.
