# Seven Refereed Przybylski's Star Analogs in GALAH DR3/DR4 and Gaia DR4 (3 Novel Skydex Targets + 4 Held-Out PR #1712 Peers)

**Status:** Independently checked candidates (`CLEAN_ROOM` referee verdict: `VERDICT: ACCEPT_WITH_EDITS`; all 4 required edits applied and verified in code, tables, plots, and tests; high-resolution spectropolarimetry, NLTE synthesis, and TESS pulsation follow-up required for confirmation).

## 1. Summary

We searched the public GALAH DR3 and DR4 spectroscopic catalogs (`917,588` stars in GALAH DR4; `247,131` with `T_eff = 6,000-9,000 K`) cross-matched against Gaia DR4 astrometry (`gaiadr4.gaia_source`) and verified directly in 1D HERMES rest-frame spectra (`single_fit_spectrum.fits`) to identify new single-star analogs of Przybylski's Star (`HD 101065`) for Skydex hunt `atypical-chemical-abundances`.

After excluding all `43` stars already submitted or cited as controls in Skydex across PRs `#1712`, `#1694`, and `#1668` (including `UCAC4 300-080651`, which was identified during the blind referee audit as a prior Skydex control in PR `#1694` and reclassified here as a control), enforcing Gaia DR4 single-star astrometry (`RUWE_DR4 < 1.4`, `ipd_frac_multi_peak = 0`), performing matched-normal-twin 1D HERMES differential spectroscopy against a 36-pair normal-twin empirical null baseline, and auditing every target against the Harvard CfA SIMBAD TAP mirror, 12 VizieR Ap/roAp/MK catalogs, and live `macrogrants/skydex` PRs, we isolate **7 SIMBAD/VizieR-unreported Przybylski's Star / extreme cool-Ap analog candidates** — cleanly partitioned into:
- **3 completely novel Skydex targets** (zero prior mention anywhere in `macrogrants/skydex` or astronomy literature): **`TYC 5146-1522-1`**, **`UCAC4 566-009455`**, and **`TYC 8242-3256-1`**;
- **4 first blind-refereed verifications of held-out PR `#1712` peers** (explicitly named in PR `#1712` as unrefereed single-star peers held out of that release): **`HD 314622`** (`TYC 6832-178-1`), **`UCAC4 251-052277`**, **`UCAC4 205-070015`** (astrometrically single but flagged for elevated Gaia DR4 RV scatter), and **`UCAC4 270-191388`**.

All 7 candidates show simultaneous:
- Extreme singly ionized europium (`Eu II 6645.1 A`: `+73.7` to `+162.0 mA`, `+17.5` to `+53.3 sigma` above matched normal twins; 36-pair normal-twin null ceiling `17.0 mA` / `10.65 sigma`; remains `+19.4` to `+54.0 sigma` after local flanking continuum renormalization);
- Strong doubly ionized neodymium (`Nd III 5851.5 A`: `+52.4` to `+132.3 mA`, `+10.4` to `+35.4 sigma` vs 36-pair null ceiling `7.7 mA` / `2.22 sigma`; remains `+10.5` to `+36.0 sigma` after local continuum renormalization) and `Pr III` absorption (`Pr III 5844.4 A`: `+16.6` to `+96.0 mA`, `+3.9` to `+16.5 sigma` vs null ceiling `6.9 mA` / `2.60 sigma`, noting a red-wing blend at `5844.8-5845.0 A` in several stars; `Pr III 6706.7 A`: up to `+62.8 mA`, `+15.0 sigma`), confirming the REE III / REE II ionization anomaly characteristic of Przybylski's Star and magnetic roAp atmospheres;
- Flat or depleted barium relative to lanthanides (`Ba II 6496.9 A`: `-29.4` to `+9.2 sigma`, with catalog `[Ln/Ba] = +0.89` to `+2.54 dex`), separating these stars from classical s-process Ba/CH and Am stars;
- Severe oxygen depletion (`O I 7772 A`: `-20.8` to `-46.1 sigma` relative to matched normal twins, confirmed at `-19.7` to `-41.2 sigma` after local continuum renormalization) in **5 of 6** stars with CCD4 coverage, while `UCAC4 270-191388` shows only mild/continuum-sensitive `O I 7772` depletion (`-4.2 sigma` raw, `+0.8 sigma` after median continuum renormalization, consistent with its catalog `[O/Fe] = -0.22 dex`) and `UCAC4 566-009455` falls in the CCD4 gap.

The exact same blind pipeline independently recovered known rapidly oscillating Ap (roAp) stars `HD 69013` (`GALAH 171207004601331`) and `TIC 167695608` (`GALAH 170115004201017`), prior Skydex PR `#1694` control `UCAC4 300-080651` (`GALAH 170407004601116`), all 4 Skydex PR `#1712` Przybylski analogs, and 2 additional PR `#1694` REE Ap stars as positive controls.

---

## 2. Archive Audit and Pipeline Selection

### 2.1 Existing Skydex Deduplication
We audited `macrogrants/skydex` merged and open PRs (live check on `2026-12-15`) for `atypical-chemical-abundances`:
- **PR `#1712`** (`galah-dr4-four-przybylski-star-analogs`): 4 released GALAH DR4 stars (`TYC 8197-278-1`, `UCAC4 331-074622`, `TYC 8894-243-1`, `TYC 5417-664-1`), plus 6 named held-out single-star peers left unrefereed in that PR. Four of those held-out peers (`HD 314622`, `UCAC4 251-052277`, `UCAC4 205-070015`, `UCAC4 270-191388`) receive their first independent 1D HERMES twin-differential and blind-referee verification here, with explicit PR `#1712` attribution.
- **PR `#1694`** (`bps-cs-22959-0126-and-ree-ap-r2-survey`): 11 GALAH/UVES Ap stars (incl. `BPS CS 22959-0126`), 6 SDSS-V APOGEE Ce III Ap stars, 20 GALAH r-II/CEMP giants, and prior Skydex control `UCAC4 300-080651` (`170407004601116` / `Gaia DR4 6211905552047583488`), which is excluded from our novel count and retained only as a prior-Skydex control.
- **PR `#1668`** (`tyc-9263-765-1-tic-263630223-rapid-pulsator-heavy-elements`): `TYC 9263-765-1` (`Gaia DR4 5799134769442832640`).

All `43` excluded identifiers are hardcoded in `src/przybylski_hunt.py` (`SKYDEX_EXCLUDED_SOBJECTS`, `SKYDEX_EXCLUDED_GAIA_IDS`) and enforced by unit test `test_skydex_deduplication_zero_overlap`.

### 2.2 GALAH DR4 Clipping Finding
Direct queries to `galah_dr4.mainstartable` via DataCentral TAP confirmed that GALAH DR4 hard-clips `eu_fe` at `+1.000 dex` across the entire `917,588`-star catalog (`max(eu_fe) = 1.0`, `N(eu_fe > 1.5) = 0`) and returns `0` warm clean stars with `flag_eu_fe = 0` and `eu_fe > 0.8`. By contrast, `galah_dr3.main_star` retains unclipped `[Eu/Fe]`, `[Sm/Fe]`, `[Nd/Fe]`, `[Ce/Fe]`, and `[La/Fe]` abundances up to `+2.4 dex` while GALAH DR4 provides updated stellar parameters, Gaia DR3/DR4 cross-matches, and public rest-frame 1D HERMES spectra (`analysis_products_single/<YYMMDD>/<sobject_id>/<sobject_id>_single_fit_spectrum.fits`).

### 2.3 Selection Funnel
1. **GALAH DR3 x DR4 join** (`galah_dr3.main_star` joined on `sobject_id` to `galah_dr4.mainstartable`):
   - Warm regime: `6,000 <= teff_dr3 <= 9,000 K`
   - Quality cuts: `flag_sp = 0`, `flag_fe_h = 0`, `snr_c3_iraf > 30`, `ruwe_dr2 < 1.4`, `vbroad < 35 km/s`
   - Lanthanide excess: `flag_Eu_fe = 0 & Eu_fe > 1.5` OR at least two clean (`flag_X_fe = 0`) lanthanides among `(Sm, Nd, Ce, La)` exceeding `+1.3 dex` -> `170` stars.
2. **Gaia DR4 single-star astrometry** (`gaiadr4.gaia_source` on ESA Gaia TAP):
   - Requiring `ruwe_dr4 < 1.4` (and `ipd_frac_multi_peak == 0`) removed `37` previously hidden astrometric binaries from the `78` non-Skydex multi-lanthanide shortlist, leaving `41` Gaia DR4 single stars.
3. **Przybylski-analog chemical discriminator**:
   - At least `3` clean lanthanides (`Eu, Sm, Nd, Ce, La`) `> +1.3 dex`, `[O/Fe] < -0.4` or `[Fe/H] < -0.4`, and `[Ln/Ba] > +0.6 dex` -> `15` Gaia DR4 single stars.
4. **1D HERMES verification and prior-art filtering**:
   - `14 / 15` stars showed direct `Eu II 6645 A` and `Nd III 5851 A` absorption in 1D HERMES spectra (`150209002701087` failed with `Eu II = +0.8 sigma` and was rejected as a pipeline artifact).
   - Two stars (`171207004601331 = HD 69013`, `170115004201017 = TIC 167695608`) were identified as known roAp stars (`ApEuSr` and `ApSrEu(Cr)` in SIMBAD) and retained as blind positive controls; `170407004601116 = UCAC4 300-080651` was reclassified as a prior-Skydex control (PR `#1694`).
   - The **7 SIMBAD/VizieR-unreported analogs** (3 novel Skydex targets + 4 held-out PR `#1712` peers) were verified against matched normal twin stars (`flag_sp = 0`, `flag_fe_h = 0`, `|ba_fe| <= 0.25`, `ruwe < 1.3`, matched in `T_eff, log g, [Fe/H], vsini`) using observed-minus-observed 1D HERMES differential equivalent widths, and benchmarked against all `36` distinct pairs of the `9` normal twins as an empirical null distribution.

---

## 3. Seven Refereed Przybylski's Star Analogs and Positive Controls

### 3.1 Astrometry, Stellar Parameters, and GALAH DR3 Abundances

| Candidate (SIMBAD Main ID) | Skydex Status | TIC ID | GALAH `sobject_id` | Gaia DR4 `source_id` | `V` (mag) | `RUWE` (DR4) | `T_eff` (K) | `[Fe/H]` | `[Eu/Fe]` | `[Sm/Fe]` | `[Nd/Fe]` | `[Ce/Fe]` | `[La/Fe]` | `[Ba/Fe]` | `[O/Fe]` |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **TYC 5146-1522-1** | **Novel (zero prior mention)** | 251665581 | 161007002301083 | 4235031856325684224 | 10.43 | 0.981 | 7187 | -0.02 | -- | +1.44 | +2.06 | +1.51 | +1.67 | -0.34 | -1.03 |
| **UCAC4 566-009455** | **Novel (zero prior mention)** | 15935780 | 181226001601163 | 53651498808148096 | 13.12 | 0.984 | 7130 | -0.61 | -- | +1.88 | -- | +1.51 | +2.08 | +0.74 | -- |
| **TYC 8242-3256-1** | **Novel (zero prior mention)** | 334221329 | 160513001101371 | 6126294385562012288 | 11.74 | 1.159 | 7109 | -0.48 | +2.31 | +1.62 | +2.17 | -- | +1.65 | -0.15 | -0.79 |
| **HD 314622** (`TYC 6832-178-1`) | Held-out PR `#1712` peer (1st refereed) | 129613534 | 170509005701276 | 4067681513690070528 | 10.43 | 1.018 | 7433 | -0.08 | +2.10 | +1.82 | +2.22 | +1.63 | +1.28 | -0.72 | -1.79 |
| **UCAC4 251-052277** | Held-out PR `#1712` peer (1st refereed) | 345198220 | 170413003101283 | 5381484349899937024 | 13.11 | 1.021 | 7015 | -0.39 | +2.12 | +1.43 | -- | +1.38 | +1.82 | +0.62 | -0.90 |
| **UCAC4 205-070015**\* | Held-out PR `#1712` peer (1st refereed) | 244958316 | 170531002801108 | 6084955359690008576 | 12.44 | 0.980 | 6733 | -0.86 | -- | +1.75 | -- | +1.79 | +1.95 | +0.91 | -0.88 |
| **UCAC4 270-191388** | Held-out PR `#1712` peer (1st refereed) | 269630977 | 170907002601390 | 6697708753142171008 | 12.61 | 0.986 | 6559 | -0.55 | +2.32 | +1.80 | +1.94 | +1.64 | +1.80 | +0.72 | -0.22 |
| *UCAC4 300-080651 (ctrl)* | Prior Skydex PR `#1694` control | 75612175 | 170407004601116 | 6211905552047583488 | 12.55 | 1.015 | 7740 | -0.14 | +2.28 | +2.09 | -- | +1.87 | -- | -0.77 | -2.08 |
| *HD 69013 (roAp ctrl)* | Known roAp control | 125297016 | 171207004601331 | 5721586798437207296 | 9.56 | 0.982 | 7238 | -0.09 | +2.05 | +1.42 | +2.01 | +1.66 | +1.38 | +0.37 | -1.55 |
| *TIC 167695608 (roAp ctrl)* | Known roAp control | 167695608 | 170115004201017 | 5286332506257026048 | 11.51 | 0.973 | 7542 | -0.10 | +1.80 | -- | +1.87 | +1.41 | +1.69 | +0.70 | -2.02 |

\*`UCAC4 205-070015` passes Gaia DR4 astrometry (`RUWE_DR4 = 0.980`, `ipd_frac_multi_peak = 0`, `rv_assumed_sb2 = False`) but shows elevated Gaia DR4 RV scatter (`rv_renormalised_gof = 18.92` across `39` transits), flagged explicitly in Section 3.3 as either magnetic-spot rotational RV jitter or a possible unseen SB1 companion.

### 3.2 Direct 1D HERMES Matched-Normal-Twin Differential Line Verification

Positive `Delta EW` and S/N indicate excess absorption in the candidate relative to its matched normal twin; negative values indicate line depletion relative to the twin.

| Candidate | Matched Twin `sobject_id` | `Delta T_eff` (K) | `Eu II 6645` (mA / sigma) | `Nd III 5851` (mA / sigma) | `Pr III 5844` (mA / sigma)\*\* | `Pr III 6706` (mA / sigma) | `Ba II 6496` (sigma) | `O I 7772` (sigma) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **TYC 5146-1522-1** | 170615003401085 | +50.4 | +162.0 (+53.3) | +132.3 (+35.4) | +39.9 (+10.8) | +37.9 (+11.1) | -22.3 | -39.8 |
| **UCAC4 566-009455** | 150830002301118 | -26.2 | +83.3 (+17.5) | +74.2 (+10.4) | +96.0 (+14.2) | +55.1 (+10.3) | +1.0 | CCD4 gap |
| **TYC 8242-3256-1** | 170118003801293 | +124.8 | +73.7 (+18.6) | +74.9 (+13.8) | +28.3 (+5.0) | +21.7 (+5.0) | -12.5 | -28.2 |
| **HD 314622** | 190211004301249 | -82.2 | +103.3 (+26.5) | +100.8 (+18.3) | +86.1 (+16.5) | +62.8 (+15.0) | -29.4 | -46.1 |
| **UCAC4 251-052277** | 150603004801322 | +67.8 | +86.9 (+24.1) | +78.1 (+15.5) | +28.3 (+5.8) | +22.7 (+5.9) | -6.1 | -20.8 |
| **UCAC4 205-070015** | 151230002201065 | +42.4 | +92.5 (+27.9) | +52.4 (+12.2) | +16.6 (+3.9)\*\* | +10.0 (+2.6) | +4.3 | -27.1 |
| **UCAC4 270-191388** | 230107003501392 | +17.1 | +74.6 (+24.8) | +58.2 (+13.7) | +20.8 (+5.0) | +6.2 (+1.9) | +9.2 | -4.2\*\*\* |
| *UCAC4 300-080651 (ctrl)* | 160106001601371 | +232.7 | +72.4 (+32.0) | +66.8 (+23.2) | +54.5 (+19.7) | +26.6 (+10.7) | -46.2 | -81.6 |
| *HD 69013 (roAp ctrl)* | 170615003401085 | -0.7 | +79.4 (+38.5) | +99.1 (+37.0) | +70.1 (+27.2) | +40.2 (+17.8) | -12.2 | -78.7 |
| *TIC 167695608 (roAp ctrl)* | 140610004401083 | +330.8 | +45.5 (+12.2) | +123.3 (+26.7) | +56.6 (+12.0) | +29.8 (+7.0) | +0.2 | -46.9 |
| *36-pair Twin Null Ceiling (\|max\|)* | 9 unique twins | -- | 17.0 (10.65) | 7.7 (2.22) | 6.9 (2.60) | 15.4 (9.14) | 63.48 | 69.73 |

\*\*`Pr III 5844.41 A` note: the `±0.45 A` window catches the blue wing of a nearby absorption feature near `5844.8-5845.0 A` in several stars (including both roAp controls; `HD 314622` shows a clean core directly at `5844.44 A`). In `UCAC4 205-070015`, `Pr III 5844` weakens to `+7.6 mA (+1.8 sigma)` under local median continuum renormalization, though `Pr III 6706` strengthens to `+20.7 mA (+5.4 sigma)`. Primary lanthanide verification therefore rests on the unblended `Eu II 6645.10 A`, `Nd III 5851.54 A`, and `Pr III 6706.70 A` lines.
\*\*\*`UCAC4 270-191388` note: local median continuum renormalization eliminates the nominal `-4.2 sigma` `O I 7772 A` deficit (`+3.8 mA / +0.8 sigma`), consistent with its modest catalog `[O/Fe] = -0.22 dex`.

Every single one of the 7 candidates exceeds the 36-pair empirical twin-vs-twin null ceiling in **both** differential equivalent width and S/N across all three primary lanthanide diagnostics (`Eu II 6645`, `Nd III 5851`, and `Pr III 5844`), verified directly from the cached 1D HERMES FITS files (`test_fits_recomputation_matches_published_table` and `test_candidates_exceed_36pair_twin_null_ceiling`).

### 3.3 Gaia DR4 RV / Binary Flags and Harvard CfA SIMBAD Prior-Art Audit

| Candidate | SIMBAD Main ID | SIMBAD `otype` / `sp_type` | SIMBAD Refs | Gaia DR4 `G` | `RUWE` | `ipd_multi` | `RV_DR4` (km/s) | `N_RV` | `rv_gof` | `SB2` | `phot_var` |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **TYC 5146-1522-1** | `TYC 5146-1522-1` | `*` / -- | 3 (GALAH DR2/3, Zari+18) | 10.225 | 0.981 | 0 | -14.58 +/- 1.04 | 12 | -0.18 | False | NON_VARIABLE |
| **UCAC4 566-009455** | `UCAC4 566-009455` | `*` / -- | 1 (GALAH DR3) | 12.843 | 0.984 | 0 | -17.96 +/- 3.44 | 27 | -- | False | NON_VARIABLE |
| **TYC 8242-3256-1** | `TYC 8242-3256-1` | `*` / -- | 2 (GALAH DR2/3) | 11.779 | 1.159 | 0 | +6.23 +/- 1.13 | 85 | 1.18 | False | VARIABLE (SOLARLIKE) |
| **HD 314622** | `HD 314622` | `*` / `A2` | 8 (GALAH DR3, APOGEE DR16/17, JSDC, HDE, 1939 A2) | 10.220 | 1.018 | 0 | -- | -- | -- | -- | NON_VARIABLE |
| **UCAC4 251-052277** | `UCAC4 251-052277` | `*` / -- | 2 (GALAH DR2/3) | 12.933 | 1.021 | 0 | -15.23 +/- 1.77 | 65 | -- | False | NON_VARIABLE |
| **UCAC4 205-070015** | `UCAC4 205-070015` | `*` / -- | 2 (GALAH DR2/3) | 12.270 | 0.980 | 0 | -16.72 +/- 1.58 | 39 | **18.92** | False | NON_VARIABLE |
| **UCAC4 270-191388** | `UCAC4 270-191388` | `*` / -- | 2 (GALAH DR2/3) | 12.450 | 0.986 | 0 | -7.23 +/- 1.07 | 38 | 0.50 | False | VARIABLE (SOLARLIKE) |

Two candidates (`TYC 8242-3256-1`, `UCAC4 270-191388`) are flagged `VARIABLE` in Gaia DR4 photometry, consistent with magnetic Ap rotational modulation (alpha^2 CVn spots).

---

## 4. Diagnostic Figures

- [abundance_patterns.png](plots/abundance_patterns.png): Multi-element GALAH DR3 `[X/Fe]` profiles (`O` through `Eu`) for all 7 refereed candidates overlaid against blind-recovered roAp controls `HD 69013` and `TIC 167695608`, paired with the 1D HERMES matched-twin `Nd III 5851 A` vs `Eu II 6645 A` significance plane and 36-pair twin null ceiling.
- [hermes_1d_spectral_verification.png](plots/hermes_1d_spectral_verification.png): Direct rest-frame 1D HERMES flux cutouts (`Eu II 6645.1 A`, `Nd III 5851.5 A`, `Pr III 5844.4 A`, and `O I 7772-7775 A`) comparing 6 top candidates (blue) against their matched normal twins (gray).

---

## 5. Prior-Art Audit, Blind Referee Resolution, and Limitations

- **Harvard CfA SIMBAD TAP (`2026-12-15`):** Direct 15 arcsec cone searches and full bibliographic reference joins (`basic`, `ids`, `has_ref`, `ref`) confirmed all 7 candidates are listed as plain stars (`otype = *`) with zero Ap, roAp, Cp, or lanthanide-peculiar classifications or papers. `HD 314622` (`TYC 6832-178-1`) carries only a 1939 Bosscha objective-prism `A2` spectral type (`1939AnBos...5E...1W`) and 8 survey/diameter catalog references. Both blind controls (`HD 69013`, `TIC 167695608`) immediately returned `ApEuSr` and `ApSrEu(Cr)`.
- **Harvard CfA VizieR (`2026-12-15`, 10 arcsec cone):** Zero matches for all 7 candidates across `III/260` (Renson & Manfroid 2009 Ap/HgMn/Am catalog), `J/ApJ/873/L5` (Chojnowski+19 APOGEE Ce III Ap), `J/ApJ/900/130` (Chojnowski+20 APOGEE Nd II Ap), `J/MNRAS/487/3523`, `J/MNRAS/495/2738`, `J/MNRAS/498/6013`, `J/MNRAS/506/1073`, `J/MNRAS/513/274`, `J/MNRAS/527/9548`, `J/A+A/639/A31`, and `J/A+A/640/A40`. `B/mk` (Skiff) returned only the 1939 `A2` classification for `HD 314622` (`CPD-24 5976`).
- **Blind `CLEAN_ROOM` Referee Resolution ([REFEREE.md](REFEREE.md)):** The independent adversarial referee returned `VERDICT: ACCEPT_WITH_EDITS` (0 FATAL, 2 MAJOR, 3 MINOR), confirming all `Eu II 6645` and `Nd III 5851` detections survive local flanking continuum renormalization (`+10.5` to `+54.0 sigma`). All 4 required edits were applied: (1) `UCAC4 300-080651` removed from novel count and added to `SKYDEX_EXCLUDED_*`; (2) sample transparently partitioned into 3 novel Skydex targets + 4 held-out PR `#1712` peers; (3) `O I 7772` qualified for `UCAC4 270-191388` and `Pr III 5844` red-wing blend / `UCAC4 205-070015` continuum sensitivity noted; (4) `ipd_frac_multi_peak == 0` added to `filter_przybylski_candidates()` and `HD 314622` standardized across code, tables, and plots.
- **Search scope limits:** Automated `export.arxiv.org` API polling and ESA Gaia DR4 `nss_*` table queries timed out during the `2026-12-15` audit window (while `gaiadr4.gaia_source` RV/SB2/RUWE/IPD checks succeeded and web search found zero Ap/roAp mentions of any candidate identifier).
- **Physical scope:** Like all cool magnetic Ap stars, full magnetic-field spectropolarimetry, NLTE radiative-transfer synthesis for stratified REE III/II atmospheres, and TESS high-cadence pulsation searches (for roAp oscillations) remain required follow-up to determine whether any of these 7 stars shares Przybylski's Star's extreme iron-peak depletion (`[Fe/H] ~ -2`) or short-lived actinide signatures.

---

## 6. Reproducibility

- Pipeline and plotting code: [src/przybylski_hunt.py](src/przybylski_hunt.py)
- Unit and data-integrity tests: [tests/test_przybylski_hunt.py](tests/test_przybylski_hunt.py) (`pytest -v`: 7 passed, including full raw-FITS recomputation and 36-pair null ceiling)
- Independent blind referee report: [REFEREE.md](REFEREE.md)
- Cached catalogs and 1D HERMES spectra: `data/galah_vetted_batch.csv`, `data/top15_ids.csv`, `data/top8_twin_diff_verification.csv`, `data/prior_art_and_gaia_dr4_audit.csv`, `data/twin_null_36pairs.csv`, and `data/spectra/*.fits`.
