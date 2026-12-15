"""Unit and data-integrity tests for the Przybylski's Star analog hunt."""

from pathlib import Path
import numpy as np
import pandas as pd
import pytest

import sys
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))

from przybylski_hunt import (
    DIAGNOSTIC_LINES,
    HELD_OUT_PR1712_PEERS,
    NOVEL_SKYDEX_CANDIDATES,
    ROAP_CONTROLS,
    SKYDEX_EXCLUDED_GAIA_IDS,
    SKYDEX_EXCLUDED_SOBJECTS,
    TOP7_CANDIDATES,
    compute_twin_null_pairs,
    filter_przybylski_candidates,
    measure_differential_ew,
    recompute_twin_verification,
)

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "data"


def test_differential_ew_synthetic_absorption_and_depletion():
    wave = np.linspace(6642.0, 6648.0, 601)  # 0.01 A spacing
    f_twin = np.ones_like(wave)
    # Inject Gaussian absorption line of exact area = 100 mA (0.10 A)
    sigma = 0.12
    depth = 0.10 / (sigma * np.sqrt(2.0 * np.pi))
    f_target = 1.0 - depth * np.exp(-0.5 * ((wave - 6645.10) / sigma) ** 2)
    err = np.full_like(wave, 0.01)

    dew, snr = measure_differential_ew(wave, f_target, err, wave, f_twin, err, 6645.10, 0.45)
    assert abs(dew - 100.0) < 1.0
    assert snr > 50.0

    # Swap target and twin -> should give negative (depletion)
    dew_dep, snr_dep = measure_differential_ew(wave, f_twin, err, wave, f_target, err, 6645.10, 0.45)
    assert abs(dew_dep + 100.0) < 1.0
    assert snr_dep < -50.0


def test_skydex_deduplication_zero_overlap():
    df = pd.read_csv(DATA_DIR / "galah_vetted_batch.csv")
    filtered = filter_przybylski_candidates(df, exclude_skydex=True)
    assert not filtered["sobject_id"].isin(SKYDEX_EXCLUDED_SOBJECTS).any()
    assert not filtered["gaiadr3_source_id"].isin(SKYDEX_EXCLUDED_GAIA_IDS).any()
    # Explicitly confirm UCAC4 300-080651 (prior Skydex PR #1694 control) is excluded
    assert 170407004601116 not in set(filtered["sobject_id"].astype(int))
    assert len(NOVEL_SKYDEX_CANDIDATES) == 3
    assert len(HELD_OUT_PR1712_PEERS) == 4
    for _, sid in TOP7_CANDIDATES:
        assert sid not in SKYDEX_EXCLUDED_SOBJECTS


def test_positive_controls_recovered():
    df = pd.read_csv(DATA_DIR / "galah_vetted_batch.csv")
    filtered = filter_przybylski_candidates(df, exclude_skydex=True)
    recovered_sids = set(filtered["sobject_id"].astype(int))
    for cname, csid in ROAP_CONTROLS:
        assert csid in recovered_sids, f"Known roAp control {cname} not recovered"


def test_top7_hermes_twin_verification_thresholds():
    twin_df = pd.read_csv(DATA_DIR / "top8_twin_diff_verification.csv")
    vetted = pd.read_csv(DATA_DIR / "galah_vetted_batch.csv")

    for name, sid in TOP7_CANDIDATES:
        row_t = twin_df[twin_df["sobject_id"] == sid]
        assert len(row_t) == 1, f"Missing twin verification for {name}"
        r = row_t.iloc[0]
        assert r["EuII_6645_snr"] > 15.0, f"{name} Eu II 6645 S/N too low: {r['EuII_6645_snr']}"
        assert r["NdIII_5851_snr"] > 10.0, f"{name} Nd III 5851 S/N too low: {r['NdIII_5851_snr']}"
        assert r["PrIII_5844_snr"] > 3.5, f"{name} Pr III 5844 S/N too low: {r['PrIII_5844_snr']}"

        row_v = vetted[vetted["sobject_id"] == sid].iloc[0]
        assert row_v["ruwe_dr4"] < 1.4, f"{name} failed Gaia DR4 RUWE < 1.4"
        assert 6000.0 <= row_v["teff_dr3"] <= 9000.0


def test_fits_recomputation_matches_published_table():
    ref = pd.read_csv(DATA_DIR / "top8_twin_diff_verification.csv")
    recomp = recompute_twin_verification(DATA_DIR)
    assert len(recomp) == len(ref) == 10
    for line in DIAGNOSTIC_LINES:
        for suffix in ("dew", "snr"):
            col = f"{line}_{suffix}"
            both = ref[col].notna() & recomp[col].notna()
            assert np.allclose(ref.loc[both, col], recomp.loc[both, col], atol=0.11), f"Mismatch in {col}"


def test_candidates_exceed_36pair_twin_null_ceiling():
    ref = pd.read_csv(DATA_DIR / "top8_twin_diff_verification.csv")
    cands = ref[~ref["is_ctrl"]]
    null_df = compute_twin_null_pairs(DATA_DIR)
    assert len(null_df) == 36
    for line in ("EuII_6645", "NdIII_5851", "PrIII_5844"):
        null_max_dew = float(null_df[f"{line}_dew"].abs().max())
        null_max_snr = float(null_df[f"{line}_snr"].abs().max())
        assert (cands[f"{line}_dew"] > null_max_dew).all(), f"Candidate below null EW ceiling in {line}"
        assert (cands[f"{line}_snr"] > null_max_snr).all(), f"Candidate below null SNR ceiling in {line}"


def test_prior_art_and_gaia_dr4_audit_integrity():
    audit = pd.read_csv(DATA_DIR / "prior_art_and_gaia_dr4_audit.csv")
    assert len(audit) == 7
    assert (audit["ruwe_dr4"] < 1.4).all()
    assert (audit["ipd_frac_multi_peak"] == 0).all()
    assert (~audit["in_renson_manfroid_III_260"]).all()
    assert (~audit["in_vizier_ap_roap_catalogs"]).all()
    assert (audit["skydex_status"] == "novel_skydex").sum() == 3
    assert (audit["skydex_status"] == "held_out_pr1712_peer_first_refereed").sum() == 4
    assert (audit["simbad_otype"] == "*").all()
    # Confirm no Ap/roAp/Cp classification in SIMBAD
    sp_vals = audit["simbad_sp_type"].fillna("").astype(str)
    assert not sp_vals.str.contains(r"Ap|Cp|roAp|Eu|Sr|Cr", case=False, regex=True).any()
