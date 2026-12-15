# Independent CLEAN_ROOM Referee Report

**Target Bundle:** `03_przybylski_analogs` (`REPORT.md`, `src/przybylski_hunt.py`, `tests/test_przybylski_hunt.py`, `data/*.csv`, `data/spectra/*.fits`)
**Audit Date:** 2026-12-15
**Verdict:** `VERDICT: ACCEPT_WITH_EDITS`

---

## 1. Executive Summary

An independent `CLEAN_ROOM` adversarial audit was performed on the candidate Przybylski's Star analog bundle, covering:
1. Full execution of the test suite (`pytest -v`: **7/7 passed** in 1.04 s).
2. Independent re-integration of `Eu II 6645.10 A`, `Nd III 5851.54 A`, `Pr III 5844.41 A`, `Pr III 6706.70 A`, `Ba II 6496.90 A`, and `O I 7771.94 A` directly from the cached 1D HERMES rest-frame FITS spectra (`data/spectra/*.fits`) using independent trapezoid integration (`np.trapezoid`) and local continuum renormalization from flanking windows (`±1.5–3.0 A`, both median and 80th-percentile flux).
3. Direct live verification of all 8 candidates against the Harvard CfA SIMBAD TAP mirror (`https://simbad.cfa.harvard.edu/simbad/sim-tap/sync`).
4. Direct live deduplication audit against merged and open findings in `macrogrants/skydex` (PRs `#1694`, `#1712`, `#1668`, and the full `findings/` index).

**Key Finding:** The underlying astrophysical detections in 1D HERMES spectra are **real, reproducible, and not continuum normalization artifacts** — especially the `Eu II 6645.10 A` and `Nd III 5851.54 A` absorption excesses, which remain at `+10.5` to `+54.0 sigma` across all 8 stars even after local flanking continuum renormalization. SIMBAD TAP independently confirms that all 8 stars are unclassified plain stars (`otype = *`) with zero Ap/roAp/Cp designations.

**However, the audit uncovered a critical Skydex prior-art overlap (MAJOR) and one spectroscopic overstatement (MAJOR) that must be corrected before public release or Skydex submission:**
- **`UCAC4 300-080651`** (`GALAH 170407004601116`, `Gaia DR4 6211905552047583488`) is already cited as a **prior Skydex finding** and calibration control in merged PR `#1694` (`findings/bps-cs-22959-0126-and-ree-ap-r2-survey.md`) and also named in PR `#1712`. It must be removed from the unreported candidate list.
- **Four additional candidates** (`HD 314622`, `UCAC4 251-052277`, `UCAC4 205-070015`, `UCAC4 270-191388`) are explicitly named in merged PR `#1712` (`findings/galah-dr4-four-przybylski-star-analogs.md`, line 128) as held-out, unrefereed single-star peers. Claiming "zero overlap with PRs #1712, #1694, #1668" is factually inaccurate. Only **3 stars** (`TYC 5146-1522-1`, `UCAC4 566-009455`, `TYC 8242-3256-1`) have zero prior mention anywhere in `macrogrants/skydex`.
- The claim of "severe oxygen depletion ... in all 7 stars with CCD4 coverage" overstates `UCAC4 270-191388`, whose nominal `-4.2 sigma` `O I 7772 A` signal disappears (`+0.8 sigma`) under local median continuum renormalization and corresponds to `[O/Fe] = -0.22 dex`.

---

## 2. Independent Verification Results

### 2.1 Test Suite
Running `pytest -v` passed all 7 unit and data-integrity tests (`test_differential_ew_synthetic_absorption_and_depletion`, `test_skydex_deduplication_zero_overlap`, `test_positive_controls_recovered`, `test_top8_hermes_twin_verification_thresholds`, `test_fits_recomputation_matches_published_table`, `test_candidates_exceed_36pair_twin_null_ceiling`, `test_prior_art_and_gaia_dr4_audit_integrity`).

### 2.2 Independent 1D HERMES FITS Integration & Local Continuum Audit
For every candidate and its matched twin, flanking continuum levels were measured over `[lam0 - 3.0, lam0 - 1.5] U [lam0 + 1.5, lam0 + 3.0] A` (median and 80th percentile), and differential equivalent widths (`Delta EW`, target minus twin) were recomputed with `np.trapezoid` both raw and after dividing each spectrum by its local flanking continuum.

| Star | `Eu II 6645` Raw / Med-Renorm (mA, sigma) | `Nd III 5851` Raw / Med-Renorm (mA, sigma) | `Pr III 5844` Raw / Med-Renorm (mA, sigma) | `O I 7772` Raw / Med-Renorm (mA, sigma) | Flanking `Delta cont` (`Eu II` / `Nd III`) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **TYC 5146-1522-1** | +155.4 (+51.1) / **+164.2 (+54.0)** | +130.7 (+34.9) / **+134.6 (+36.0)** | +36.2 (+9.8) / +25.8 (+7.0) | -181.1 (-39.8) / **-187.4 (-41.2)** | +0.009 / +0.004 |
| **HD 314622** (`TYC 6832-178-1`) | +102.4 (+26.3) / **+101.5 (+26.1)** | +104.3 (+18.9) / **+120.4 (+21.8)** | +84.6 (+16.2) / +51.1 (+9.8) | -256.9 (-44.8) / **-223.5 (-39.0)** | -0.002 / +0.018 |
| **UCAC4 300-080651** *(prior Skydex)* | +73.2 (+32.3) / **+85.9 (+37.9)** | +71.1 (+24.6) / **+107.9 (+37.4)** | +54.2 (+19.6) / +37.3 (+13.5) | -271.5 (-79.1) / **-223.8 (-65.2)** | +0.016 / +0.047 |
| **UCAC4 566-009455** | +82.5 (+17.4) / **+92.0 (+19.4)** | +68.5 (+9.6) / **+75.1 (+10.5)** | +87.7 (+13.0) / +77.0 (+11.4) | CCD4 gap | +0.011 / +0.008 |
| **UCAC4 251-052277** | +85.7 (+23.8) / **+81.6 (+22.6)** | +78.4 (+15.5) / **+83.1 (+16.4)** | +27.7 (+5.7) / +22.4 (+4.6) | -108.2 (-20.4) / **-104.5 (-19.7)** | -0.006 / +0.005 |
| **TYC 8242-3256-1** | +68.1 (+17.2) / **+76.8 (+19.4)** | +72.8 (+13.4) / **+64.6 (+11.9)** | +26.3 (+4.7) / +22.7 (+4.0) | -172.4 (-28.0) / **-183.3 (-29.8)** | +0.011 / -0.012 |
| **UCAC4 205-070015** | +92.9 (+28.0) / **+93.2 (+28.1)** | +54.0 (+12.5) / **+54.6 (+12.7)** | +15.8 (+3.7) / **+7.6 (+1.8)** | -129.5 (-26.8) / **-119.0 (-24.7)** | -0.001 / +0.000 |
| **UCAC4 270-191388** | +73.9 (+24.5) / **+71.5 (+23.7)** | +59.4 (+13.9) / **+74.9 (+17.6)** | +18.7 (+4.5) / **+10.7 (+2.6)** | -15.8 (-3.3) / **+3.8 (+0.8)** | -0.003 / +0.017 |

**Continuum Assessment:**
- `Eu II 6645.10 A` and `Nd III 5851.54 A` are unambiguously real absorption lines (core depths `0.68–0.88` vs twin `0.96–0.99`, flanking continuum offsets typically `< 2%`). Re-normalizing by either median or 80th-percentile flanking continuum leaves every `Eu II 6645` and `Nd III 5851` detection strongly intact (`+10.5` to `+54.0 sigma`).
- For `UCAC4 205-070015`, `Pr III 5844.41 A` weakens to `+7.6 mA (+1.8 sigma)` under median renormalization (though 80th-percentile renormalization yields `+13.8 mA` and `Pr III 6706.70 A` strengthens to `+20.7 mA / +5.4 sigma`).
- For `UCAC4 270-191388`, `O I 7771.94 A` vanishes to `+3.8 mA (+0.8 sigma)` under median renormalization (matching its modest catalog `[O/Fe] = -0.22 dex` and nearly identical core depth `0.89` vs twin `0.91`), and `Ba II 6496.90 A` is enhanced (`+25.6 mA / +9.2 sigma`, rising to `+64.3 mA` after median renormalization).

### 2.3 Direct Harvard CfA SIMBAD TAP Audit
All 8 candidates were queried independently via ADQL 15 arcsec cone searches on `https://simbad.cfa.harvard.edu/simbad/sim-tap/sync`:
- `TYC 5146-1522-1`: `otype = *`, `sp_type = None`, `nbref = 3` (sep `0.06"`).
- `HD 314622`: `otype = *`, `sp_type = A2`, `nbref = 8` (sep `0.11"`).
- `UCAC4 300-080651`: `otype = *`, `sp_type = None`, `nbref = 2` (sep `0.06"`).
- `UCAC4 566-009455`: `otype = *`, `sp_type = None`, `nbref = 1` (sep `0.06"`).
- `UCAC4 251-052277`: `otype = *`, `sp_type = None`, `nbref = 2` (sep `0.07"`).
- `TYC 8242-3256-1`: `otype = *`, `sp_type = None`, `nbref = 2` (sep `0.01"`).
- `UCAC4 205-070015`: `otype = *`, `sp_type = None`, `nbref = 2` (sep `0.02"`).
- `UCAC4 270-191388`: `otype = *`, `sp_type = None`, `nbref = 2` (sep `0.06"`).

This independently confirms the bundle's SIMBAD prior-art table with zero discrepancies: none of the 8 stars is classified as Ap, roAp, or Cp in SIMBAD.

---

## 3. Issues Classified by Severity

### FATAL
- None. The spectroscopic detections of extreme `Eu II` + `Nd III` absorption in GALAH 1D HERMES spectra are real, reproducible, and not continuum artifacts, and the strongest target (`TYC 5146-1522-1`) plus two additional single-star targets (`UCAC4 566-009455`, `TYC 8242-3256-1`) are completely novel in both SIMBAD/VizieR and Skydex.

### MAJOR
1. **Unflagged Skydex Prior-Art Overlap (`UCAC4 300-080651` and 4 held-out PR `#1712` peers):**
   - `UCAC4 300-080651` (`GALAH 170407004601116`, `Gaia DR4 6211905552047583488`) is explicitly documented as a prior Skydex finding and calibration control in merged PR `#1694` (`findings/bps-cs-22959-0126-and-ree-ap-r2-survey.md` and `results.json`) and also listed in PR `#1712`.
   - `HD 314622`, `UCAC4 251-052277`, `UCAC4 205-070015`, and `UCAC4 270-191388` are explicitly named in merged PR `#1712` (`findings/galah-dr4-four-przybylski-star-analogs.md`, line 128) as held-out, unrefereed single-star peers.
   - `REPORT.md` currently claims "8 unreported" analogs and "zero overlap with PRs #1712, #1694, #1668, or any other submission", and `data/prior_art_and_gaia_dr4_audit.csv` marks `in_skydex_prior_prs = False` for all 8.
2. **Overstated Oxygen Depletion Claim for `UCAC4 270-191388`:**
   - `REPORT.md` Section 1 claims *"Severe oxygen depletion (`O I 7772 A`: `-4.2` to `-81.6 sigma` relative to matched normal twins in all 7 stars with CCD4 coverage)."*
   - For `UCAC4 270-191388`, local median continuum renormalization eliminates the `O I 7772 A` deficit (`+3.8 mA / +0.8 sigma`), matching its weak catalog `[O/Fe] = -0.22 dex`. Only 6 of 7 stars with CCD4 coverage show severe oxygen depletion (`-20.8` to `-81.6 sigma`).

### MINOR
1. **`Pr III 5844.41 A` Window Red-Wing Blend:** The `±0.45 A` window (`5843.96–5844.86 A`) catches the blue wing of a nearby absorption feature near `5844.8–5845.0 A` (which forms the deepest pixel inside the window for `TYC 5146-1522-1`, `UCAC4 566-009455`, `TYC 8242-3256-1`, and both roAp controls). Note this blend explicitly and rely primarily on `Eu II 6645.10 A`, `Nd III 5851.54 A`, and `Pr III 6706.70 A` (while noting that `HD 314622` also shows a clean core directly at `5844.44 A`).
2. **Code-vs-Prose Astrometry Filter (`ipd_frac_multi_peak == 0`):** `REPORT.md` states `ipd_frac_multi_peak = 0` is enforced in the selection pipeline, but `filter_przybylski_candidates()` in `src/przybylski_hunt.py` only enforces `ruwe_dr4 < ruwe_max` (all top candidates do satisfy `ipd_frac_multi_peak == 0`). Add `(out["ipd_frac_multi_peak"] == 0)` to `filter_przybylski_candidates()`.
3. **Identifier Consistency:** Standardize `TYC 6832-178-1` -> `HD 314622` in `src/przybylski_hunt.py` (`TOP8_CANDIDATES` and plots) and `data/top8_twin_diff_verification.csv` to match `REPORT.md` and SIMBAD `main_id`.

---

## 4. Required Edits for Acceptance

1. **Remove `UCAC4 300-080651` (`170407004601116` / `6211905552047583488`)** from the unreported candidate list, add it to `SKYDEX_EXCLUDED_SOBJECTS` and `SKYDEX_EXCLUDED_GAIA_IDS` in `src/przybylski_hunt.py`, and reclassify it as a prior-Skydex control (if retained for reference) or drop it from the discovery count.
2. **Correct the Skydex novelty framing in `REPORT.md` and `data/prior_art_and_gaia_dr4_audit.csv`:**
   - Clearly distinguish the **3 completely novel targets** with zero prior Skydex mention (`TYC 5146-1522-1`, `UCAC4 566-009455`, `TYC 8242-3256-1`) from the **4 held-out PR `#1712` peers** (`HD 314622`, `UCAC4 251-052277`, `UCAC4 205-070015`, `UCAC4 270-191388`) that receive their first independent 1D HERMES twin-differential and blind-referee verification here (or submit a clean 7-star / 3+4-star breakdown with explicit PR `#1712` attribution).
3. **Qualify the `O I 7772 A` and `Pr III 5844 A` claims in `REPORT.md`:**
   - State that **6 of 7** (or **5 of 6** after removing `UCAC4 300-080651`) stars with CCD4 coverage show severe oxygen depletion (`-20.8` to `-46.1 sigma`), while `UCAC4 270-191388` shows only mild/continuum-sensitive `O I 7772` depletion (`-4.2 sigma`, `[O/Fe] = -0.22 dex`).
   - Note the `5844.8–5845.0 A` red-wing blend in the `Pr III 5844` window and the continuum sensitivity of `Pr III 5844` in `UCAC4 205-070015` (`+1.8 sigma` under median renormalization, though `Pr III 6706` is `+5.4 sigma`).
4. **Enforce `ipd_frac_multi_peak == 0`** in `filter_przybylski_candidates()` in `src/przybylski_hunt.py`, standardize `HD 314622` across code/tables/plots, and re-run `pytest -v` to confirm all tests pass after updating the candidate table.
