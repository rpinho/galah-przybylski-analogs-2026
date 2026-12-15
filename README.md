# Seven Refereed Przybylski's Star Analogs in GALAH DR3/DR4 & Gaia DR4 (2026)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25245136.svg)](https://doi.org/10.5281/zenodo.25245136)

**Status:** Independently checked candidates (`CLEAN_ROOM` referee verdict: `VERDICT: ACCEPT_WITH_EDITS`; all 4 required edits applied and verified; spectropolarimetry, NLTE synthesis, and TESS pulsation follow-up required for confirmation).

This repository contains the reproducible code, vetted catalog tables, cached 1D HERMES rest-frame FITS spectra, diagnostic figures, full technical report ([REPORT.md](REPORT.md)), and independent blind referee audit ([REFEREE.md](REFEREE.md)) for **7 SIMBAD/VizieR-unreported Przybylski's Star (`HD 101065`) / extreme cool-Ap analog candidates** verified by matched-normal-twin 1D HERMES differential spectroscopy against a 36-pair normal-twin empirical null ceiling:

- **3 completely novel Skydex targets** (zero prior mention anywhere in `macrogrants/skydex` or astronomy literature): **`TYC 5146-1522-1`**, **`UCAC4 566-009455`**, and **`TYC 8242-3256-1`**.
- **4 first blind-refereed verifications of held-out PR `#1712` peers** (named in Skydex PR `#1712` as unrefereed single-star peers held out of that release): **`HD 314622`** (`TYC 6832-178-1`), **`UCAC4 251-052277`**, **`UCAC4 205-070015`**, and **`UCAC4 270-191388`**.

## Candidate Summary

| Candidate | Skydex Status | GALAH `sobject_id` | Gaia DR4 `source_id` | `V` (mag) | `RUWE` (DR4) | `T_eff` (K) | `Eu II 6645` (mÅ / σ) | `Nd III 5851` (mÅ / σ) | `Pr III 6706` (mÅ / σ) | `O I 7772` (σ) |
| :--- | :--- | :---: | :---: | ---: | ---: | ---: | :---: | :---: | :---: | :---: |
| **TYC 5146-1522-1** | **Novel** | `161007002301083` | `4235031856325684224` | 10.43 | 0.981 | 7187 | +162.0 (+53.3σ) | +132.3 (+35.4σ) | +37.9 (+11.1σ) | -39.8σ |
| **UCAC4 566-009455** | **Novel** | `181226001601163` | `53651498808148096` | 13.12 | 0.984 | 7130 | +83.3 (+17.5σ) | +74.2 (+10.4σ) | +55.1 (+10.3σ) | CCD4 gap |
| **TYC 8242-3256-1** | **Novel** | `160513001101371` | `6126294385562012288` | 11.74 | 1.159 | 7109 | +73.7 (+18.6σ) | +74.9 (+13.8σ) | +21.7 (+5.0σ) | -28.2σ |
| **HD 314622** | PR `#1712` peer (1st refereed) | `170509005701276` | `4067681513690070528` | 10.43 | 1.018 | 7433 | +103.3 (+26.5σ) | +100.8 (+18.3σ) | +62.8 (+15.0σ) | -46.1σ |
| **UCAC4 251-052277** | PR `#1712` peer (1st refereed) | `170413003101283` | `5381484349899937024` | 13.11 | 1.021 | 7015 | +86.9 (+24.1σ) | +78.1 (+15.5σ) | +22.7 (+5.9σ) | -20.8σ |
| **UCAC4 205-070015**\* | PR `#1712` peer (1st refereed) | `170531002801108` | `6084955359690008576` | 12.44 | 0.980 | 6733 | +92.5 (+27.9σ) | +52.4 (+12.2σ) | +10.0 (+2.6σ) | -27.1σ |
| **UCAC4 270-191388** | PR `#1712` peer (1st refereed) | `170907002601390` | `6697708753142171008` | 12.61 | 0.986 | 6559 | +74.6 (+24.8σ) | +58.2 (+13.7σ) | +6.2 (+1.9σ) | -4.2σ\*\* |

- \*`UCAC4 205-070015` has `RUWE_DR4 = 0.980` and `ipd_frac_multi_peak = 0` but elevated Gaia DR4 RV scatter (`rv_renormalised_gof = 18.92` over 39 transits), flagged as possible magnetic-spot RV jitter or an unseen SB1 companion.
- \*\*`UCAC4 270-191388` shows only mild/continuum-sensitive `O I 7772` depletion (`+0.8σ` after local median continuum renormalization, `[O/Fe] = -0.22 dex`); the other 5 CCD4-covered candidates show severe `O I 7772` depletion (`-19.7σ` to `-41.2σ` after local continuum renormalization).
- **36-Pair Normal-Twin Null Ceiling:** `|ΔEW|` max = `17.0 mÅ` (`10.65σ`) for `Eu II 6645`, `7.7 mÅ` (`2.22σ`) for `Nd III 5851`, and `6.9 mÅ` (`2.60σ`) for `Pr III 5844`. All 7 candidates exceed the null ceiling in both EW and S/N across all three lines.
- **Prior-Art Audit:** All 7 stars are plain `otype = *` in SIMBAD (Harvard CfA TAP) with zero Ap/roAp/Cp classifications (`HD 314622` has only a 1939 Bosscha objective-prism `A2` type) and zero matches across 11 VizieR Ap/roAp/CP catalogs including Renson & Manfroid (`III/260`). The same pipeline blindly recovered known roAp controls `HD 69013` and `TIC 167695608` plus prior Skydex PR `#1694` control `UCAC4 300-080651`.

## Diagnostic Figures

![GALAH DR3 abundance patterns and 1D HERMES verification](plots/abundance_patterns.png)

![1D HERMES spectral cutouts vs matched normal twins](plots/hermes_1d_spectral_verification.png)

## Reproduction

All differential equivalent widths, 36-pair null ceilings, prior-art invariants, and plots reproduce offline from the bundled 1D HERMES FITS files and CSV tables:

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install astropy matplotlib numpy pandas pytest
pytest -v
python src/przybylski_hunt.py
```

## Citation

> Pinho, R. (2026). *Seven Refereed Przybylski's Star Analogs in GALAH DR3/DR4 1D HERMES Spectra and Gaia DR4 (3 Novel Skydex Targets + 4 Held-Out PR #1712 Peers)* (v1.0.0) [Data set]. Zenodo. https://doi.org/10.5281/zenodo.25245136 (Concept DOI: https://doi.org/10.5281/zenodo.25245135)

## AI-Assistance Disclosure

Ricardo Pinho directed the research scope, target selection criteria, verification gates, and public release. AI coding and analysis agents executed the live GALAH/Gaia/SIMBAD/VizieR TAP queries, 1D HERMES differential spectroscopy, plotting, and independent `CLEAN_ROOM` referee audit (`REFEREE.md`); all numerical results are reproducible offline via the bundled scripts and unit tests (`pytest`).

## License

Code is released under the [MIT License](LICENSE). Data tables, documentation, and figures are released under [CC-BY-4.0](https://creativecommons.org/licenses/by/4.0/).
