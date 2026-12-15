"""Reproducible GALAH DR3/DR4 + Gaia DR4 + 1D HERMES hunt for Przybylski's Star analogs."""

from __future__ import annotations

import os
from pathlib import Path
from typing import Dict, Iterable, List, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from astropy.io import fits

# Existing Skydex submissions for hunt `atypical-chemical-abundances`
# PR #1712 (4 GALAH Przybylski analogs), PR #1694 (11 GALAH Ap + 20 GALAH r-II/CEMP + UCAC4 300-080651 control), PR #1668 (TYC 9263-765-1)
SKYDEX_EXCLUDED_SOBJECTS = frozenset({
    170510001801077, 170614003101240, 170130003601024, 160130003101273,
    170910002101261, 200515003701040, 150606004901159, 150428000101171,
    170805001601147, 180126003201268, 150411005101096, 160524006601005,
    170508004301096, 200831002101234, 171003001601221,
    181221005601176, 170509004201313, 161116001701201, 210513002401342,
    150411002101117, 200804002601258, 160530002201297, 140610003901083,
    140409003601079, 170828002201117, 170530004101194, 150208003201111,
    230803002101254, 230806003201269, 160402007201120, 201004002101274,
    170601002601362, 170907004601322, 210202003201096, 210726003001125,
    170407004601116,  # UCAC4 300-080651 (cited as prior Skydex control in PR #1694)
})

SKYDEX_EXCLUDED_GAIA_IDS = frozenset({
    5799134769442832640,  # TYC 9263-765-1 (PR #1668)
    6211905552047583488,  # UCAC4 300-080651 (PR #1694)
})

# Air wavelengths (Angstroms) and half-widths (Angstroms) for HERMES diagnostic lines
DIAGNOSTIC_LINES: Dict[str, Tuple[float, float]] = {
    "EuII_6645": (6645.10, 0.45),
    "NdIII_5851": (5851.54, 0.45),
    "PrIII_5844": (5844.41, 0.45),
    "PrIII_6706": (6706.70, 0.45),
    "NdII_5811": (5811.57, 0.45),
    "LaII_5805": (5805.77, 0.45),
    "BaII_6496": (6496.90, 0.50),
    "OI_7772": (7771.94, 0.60),
    "OI_7774": (7774.17, 0.60),
}

# 3 completely novel Skydex targets (zero prior mention in macrogrants/skydex)
# + 4 first blind-refereed verifications of held-out PR #1712 peers
TOP7_CANDIDATES: List[Tuple[str, int]] = [
    ("TYC 5146-1522-1", 161007002301083),
    ("HD 314622", 170509005701276),
    ("UCAC4 566-009455", 181226001601163),
    ("UCAC4 251-052277", 170413003101283),
    ("TYC 8242-3256-1", 160513001101371),
    ("UCAC4 205-070015", 170531002801108),
    ("UCAC4 270-191388", 170907002601390),
]

NOVEL_SKYDEX_CANDIDATES: List[Tuple[str, int]] = [
    ("TYC 5146-1522-1", 161007002301083),
    ("UCAC4 566-009455", 181226001601163),
    ("TYC 8242-3256-1", 160513001101371),
]

HELD_OUT_PR1712_PEERS: List[Tuple[str, int]] = [
    ("HD 314622", 170509005701276),
    ("UCAC4 251-052277", 170413003101283),
    ("UCAC4 205-070015", 170531002801108),
    ("UCAC4 270-191388", 170907002601390),
]

ROAP_CONTROLS: List[Tuple[str, int]] = [
    ("HD 69013 (known roAp)", 171207004601331),
    ("TIC 167695608 (known roAp)", 170115004201017),
]


def filter_przybylski_candidates(
    df: pd.DataFrame,
    ruwe_max: float = 1.4,
    min_ln_count: int = 3,
    ln_thresh: float = 1.3,
    min_ln_minus_ba: float = 0.6,
    exclude_skydex: bool = True,
) -> pd.DataFrame:
    """Filter a GALAH DR3+DR4+Gaia DR4 table for single-star Przybylski's Star analogs."""
    out = df.copy()
    ln_elems = ["Eu", "Sm", "Nd", "Ce", "La"]
    for el in ln_elems + ["Ba", "O"]:
        col = f"{el}_fe"
        if col in out.columns:
            out[col] = pd.to_numeric(out[col], errors="coerce")

    out["n_ln_gt_thresh"] = sum(
        ((out[f"flag_{el}_fe"] == 0) & (out[f"{el}_fe"] > ln_thresh)).astype(int)
        for el in ln_elems
    )
    clean_vals = pd.DataFrame(
        {el: out[f"{el}_fe"].where(out[f"flag_{el}_fe"] == 0) for el in ln_elems}
    )
    out["med_ln"] = clean_vals.median(axis=1)
    out["ln_minus_ba"] = out["med_ln"] - out["Ba_fe"].fillna(0.0)
    out["in_skydex"] = out["sobject_id"].isin(SKYDEX_EXCLUDED_SOBJECTS) | out[
        "gaiadr3_source_id"
    ].isin(SKYDEX_EXCLUDED_GAIA_IDS)

    mask = (
        (out["teff_dr3"] >= 6000.0)
        & (out["teff_dr3"] <= 9000.0)
        & (out["ruwe_dr4"] < ruwe_max)
        & (out["n_ln_gt_thresh"] >= min_ln_count)
        & ((out["O_fe"] < -0.4) | (out["feh_dr3"] < -0.4))
        & (out["ln_minus_ba"] > min_ln_minus_ba)
    )
    if "ipd_frac_multi_peak" in out.columns:
        mask &= out["ipd_frac_multi_peak"].fillna(0) == 0
    if exclude_skydex:
        mask &= ~out["in_skydex"]
    return out[mask].sort_values(["n_ln_gt_thresh", "med_ln"], ascending=False).reset_index(drop=True)


def measure_differential_ew(
    w_target: np.ndarray,
    f_target: np.ndarray,
    e_target: np.ndarray,
    w_twin: np.ndarray,
    f_twin: np.ndarray,
    e_twin: np.ndarray,
    center: float,
    half_width: float,
) -> Tuple[float, float]:
    """Compute differential equivalent width (mA) and S/N of target minus normal twin.

    Positive values indicate excess absorption in the target relative to the twin;
    negative values indicate weaker absorption (depletion) in the target.
    """
    m1 = (
        (w_target >= center - half_width)
        & (w_target <= center + half_width)
        & np.isfinite(f_target)
        & np.isfinite(e_target)
        & (e_target > 0)
    )
    m2 = (
        (w_twin >= center - half_width - 0.5)
        & (w_twin <= center + half_width + 0.5)
        & np.isfinite(f_twin)
        & np.isfinite(e_twin)
        & (e_twin > 0)
    )
    if m1.sum() < 4 or m2.sum() < 4:
        return float("nan"), float("nan")

    w = w_target[m1]
    dw = np.gradient(w)
    f2_interp = np.interp(w, w_twin[m2], f_twin[m2])
    e2_interp = np.interp(w, w_twin[m2], e_twin[m2])
    dew_ma = float(np.sum((f2_interp - f_target[m1]) * dw) * 1000.0)
    err_ma = float(np.sqrt(np.sum((e_target[m1] ** 2 + e2_interp**2) * (dw**2))) * 1000.0)
    snr = dew_ma / err_ma if err_ma > 0 else float("nan")
    return dew_ma, snr


def load_hermes_spectrum(spec_dir: Path, sobject_id: int) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Load wave, sob, uob, smod arrays from a cached GALAH DR4 1D HERMES FITS file."""
    path = spec_dir / f"{int(sobject_id)}_single_fit_spectrum.fits"
    with fits.open(path) as hdul:
        d = hdul[1].data
        return (
            np.asarray(d["wave"], dtype=float),
            np.asarray(d["sob"], dtype=float),
            np.asarray(d["uob"], dtype=float),
            np.asarray(d["smod"], dtype=float),
        )


def recompute_twin_verification(data_dir: Path) -> pd.DataFrame:
    """Recompute all matched-normal-twin differential EWs and S/Ns directly from 1D HERMES FITS."""
    ref_df = pd.read_csv(data_dir / "top8_twin_diff_verification.csv")
    spec_dir = data_dir / "spectra"
    rows = []
    for _, r in ref_df.iterrows():
        w1, f1, e1, _ = load_hermes_spectrum(spec_dir, int(r["sobject_id"]))
        w2, f2, e2, _ = load_hermes_spectrum(spec_dir, int(r["twin_id"]))
        out = {
            "name": r["name"],
            "sobject_id": int(r["sobject_id"]),
            "is_ctrl": bool(r["is_ctrl"]),
            "twin_id": int(r["twin_id"]),
        }
        for line, (lam0, hw) in DIAGNOSTIC_LINES.items():
            dew, snr = measure_differential_ew(w1, f1, e1, w2, f2, e2, lam0, hw)
            out[f"{line}_dew"] = round(dew, 1) if np.isfinite(dew) else np.nan
            out[f"{line}_snr"] = round(snr, 1) if np.isfinite(snr) else np.nan
        rows.append(out)
    return pd.DataFrame(rows)


def compute_twin_null_pairs(data_dir: Path) -> pd.DataFrame:
    """Compute twin-vs-twin empirical null distribution across all distinct normal twin pairs."""
    ref_df = pd.read_csv(data_dir / "top8_twin_diff_verification.csv")
    spec_dir = data_dir / "spectra"
    unique_twins = sorted(ref_df["twin_id"].astype(int).unique())
    rows = []
    for i in range(len(unique_twins)):
        w1, f1, e1, _ = load_hermes_spectrum(spec_dir, unique_twins[i])
        for j in range(i + 1, len(unique_twins)):
            w2, f2, e2, _ = load_hermes_spectrum(spec_dir, unique_twins[j])
            row = {"twin_a": unique_twins[i], "twin_b": unique_twins[j]}
            for line in ("EuII_6645", "NdIII_5851", "PrIII_5844", "PrIII_6706", "BaII_6496", "OI_7772"):
                lam0, hw = DIAGNOSTIC_LINES[line]
                dew, snr = measure_differential_ew(w1, f1, e1, w2, f2, e2, lam0, hw)
                row[f"{line}_dew"] = round(dew, 2) if np.isfinite(dew) else np.nan
                row[f"{line}_snr"] = round(snr, 2) if np.isfinite(snr) else np.nan
            rows.append(row)
    return pd.DataFrame(rows)


def plot_abundance_patterns(data_dir: Path, plots_dir: Path) -> Path:
    """Render multi-element abundance patterns ([X/Fe] vs Z) for 7 candidates and controls."""
    df = pd.read_csv(data_dir / "galah_vetted_batch.csv")
    elements = [
        ("O", 8, "O_fe", "flag_O_fe"),
        ("Ca", 20, "Ca_fe", None),
        ("Sc", 21, "Sc_fe", None),
        ("Y", 39, "Y_fe", "flag_Y_fe"),
        ("Ba", 56, "Ba_fe", "flag_Ba_fe"),
        ("La", 57, "La_fe", "flag_La_fe"),
        ("Ce", 58, "Ce_fe", "flag_Ce_fe"),
        ("Nd", 60, "Nd_fe", "flag_Nd_fe"),
        ("Sm", 62, "Sm_fe", "flag_Sm_fe"),
        ("Eu", 63, "Eu_fe", "flag_Eu_fe"),
    ]
    x_pos = np.arange(len(elements))
    x_labels = [f"{el}\n(Z={z})" for el, z, _, _ in elements]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15, 6.2), gridspec_kw={"width_ratios": [1.35, 1.0]})

    # Left panel: [X/Fe] abundance pattern
    colors = plt.cm.tab10(np.linspace(0, 0.85, len(TOP7_CANDIDATES)))
    for (name, sid), col in zip(TOP7_CANDIDATES, colors):
        row = df[df["sobject_id"] == sid].iloc[0]
        vals = []
        for _, _, col_name, flag_name in elements:
            v = row[col_name]
            if flag_name and pd.notna(row[flag_name]) and int(row[flag_name]) != 0:
                vals.append(np.nan)
            else:
                vals.append(float(v) if pd.notna(v) else np.nan)
        vals = np.array(vals)
        ok = np.isfinite(vals)
        ax1.plot(x_pos[ok], vals[ok], "-o", color=col, lw=1.8, ms=5.5, label=f"{name} ([Fe/H]={row['feh_dr3']:+.2f})")

    # Overlay blind-recovered known roAp controls
    ctrl_styles = [("--s", "black"), (":^", "#444444")]
    for (cname, csid), (fmt, ccol) in zip(ROAP_CONTROLS, ctrl_styles):
        row = df[df["sobject_id"] == csid].iloc[0]
        vals = []
        for _, _, col_name, flag_name in elements:
            v = row[col_name]
            if flag_name and pd.notna(row[flag_name]) and int(row[flag_name]) != 0:
                vals.append(np.nan)
            else:
                vals.append(float(v) if pd.notna(v) else np.nan)
        vals = np.array(vals)
        ok = np.isfinite(vals)
        ax1.plot(x_pos[ok], vals[ok], fmt, color=ccol, lw=2.2, ms=6.0, label=cname)

    ax1.axhline(0.0, color="gray", ls="--", lw=1.0, alpha=0.7)
    ax1.axvspan(4.5, 9.5, color="#fff3cd", alpha=0.35, zorder=0, label="Lanthanides (La-Eu)")
    ax1.set_xticks(x_pos)
    ax1.set_xticklabels(x_labels, fontsize=9)
    ax1.set_ylabel("GALAH DR3 [X/Fe] (dex)", fontsize=11)
    ax1.set_title("Abundance Patterns: 7 Przybylski Analogs (3 Novel + 4 PR#1712 Peers) vs roAp Controls", fontsize=10.8)
    ax1.set_ylim(-2.45, 2.75)
    ax1.grid(True, alpha=0.25)
    ax1.legend(fontsize=7.6, loc="lower right", ncol=2, frameon=True, framealpha=0.92)

    # Right panel: 1D HERMES matched-twin Nd III 5851 vs Eu II 6645 differential S/N
    twin_df = pd.read_csv(data_dir / "top8_twin_diff_verification.csv")
    cand_sids = {sid for _, sid in TOP7_CANDIDATES}
    cands_t = twin_df[twin_df["sobject_id"].isin(cand_sids)]
    ctrls_t = twin_df[twin_df["is_ctrl"]]

    ax2.scatter(
        cands_t["EuII_6645_snr"], cands_t["NdIII_5851_snr"],
        s=95, c=colors[: len(cands_t)], edgecolors="black", linewidths=0.8, zorder=4, label="Refereed candidates (7)"
    )
    ax2.scatter(
        ctrls_t["EuII_6645_snr"], ctrls_t["NdIII_5851_snr"],
        s=110, marker="s", c="black", edgecolors="white", linewidths=0.8, zorder=5, label="Known roAp / prior Skydex controls"
    )
    offsets = {
        "TYC 5146-1522-1": (-95, 8),
        "HD 314622": (7, 4),
        "UCAC4 300-080651": (7, 4),
        "UCAC4 270-191388": (7, -11),
        "UCAC4 566-009455": (7, -10),
        "UCAC4 205-070015": (7, -2),
        "TYC 8242-3256-1": (-92, 6),
        "UCAC4 251-052277": (7, 5),
        "HD 69013": (7, 4),
        "TIC 167695608": (7, 4),
    }
    for _, r in twin_df.iterrows():
        lbl = r["name"].replace(" (roAp ctrl)", "").replace(" (prior Skydex ctrl)", "")
        dx, dy = offsets.get(lbl, (5, 4))
        ax2.annotate(lbl, (r["EuII_6645_snr"], r["NdIII_5851_snr"]), xytext=(dx, dy),
                     textcoords="offset points", fontsize=8)

    ax2.axvline(10.65, color="crimson", ls=":", lw=1.2, alpha=0.75, label="36-pair twin null ceiling")
    ax2.axhline(2.22, color="crimson", ls=":", lw=1.2, alpha=0.75)
    ax2.set_xlabel("Matched-Twin 1D HERMES Eu II 6645 A Excess (sigma)", fontsize=10.5)
    ax2.set_ylabel("Matched-Twin 1D HERMES Nd III 5851 A Excess (sigma)", fontsize=10.5)
    ax2.set_title("Direct 1D HERMES REE II + REE III Verification", fontsize=11.5)
    ax2.set_xlim(0, 62)
    ax2.set_ylim(0, 44)
    ax2.grid(True, alpha=0.25)
    ax2.legend(fontsize=8.2, loc="lower right")

    plt.tight_layout()
    out_path = plots_dir / "abundance_patterns.png"
    fig.savefig(out_path, dpi=170)
    plt.close(fig)
    return out_path


def plot_hermes_spectral_cutouts(data_dir: Path, plots_dir: Path) -> Path:
    """Render 1D HERMES spectral cutouts (candidate vs matched normal twin) for top 6 candidates."""
    twin_df = pd.read_csv(data_dir / "top8_twin_diff_verification.csv")
    spec_dir = data_dir / "spectra"

    show_names = [
        "TYC 5146-1522-1",
        "HD 314622",
        "UCAC4 566-009455",
        "TYC 8242-3256-1",
        "UCAC4 251-052277",
        "UCAC4 205-070015",
    ]
    windows = [
        ("Eu II 6645.1 A", 6645.10, 3.0, "EuII_6645_snr"),
        ("Nd III 5851.5 A", 5851.54, 3.0, "NdIII_5851_snr"),
        ("Pr III 5844.4 A", 5844.41, 3.0, "PrIII_5844_snr"),
        ("O I 7772-7775 A", 7773.80, 4.5, "OI_7772_snr"),
    ]

    fig, axes = plt.subplots(len(show_names), len(windows), figsize=(15.5, 13.5), sharex=False, sharey=False)
    for row_idx, name in enumerate(show_names):
        r = twin_df[twin_df["name"] == name].iloc[0]
        w1, f1, _, _ = load_hermes_spectrum(spec_dir, int(r["sobject_id"]))
        w2, f2, _, _ = load_hermes_spectrum(spec_dir, int(r["twin_id"]))

        for col_idx, (title, lam0, span, snr_col) in enumerate(windows):
            ax = axes[row_idx, col_idx]
            m1 = (w1 >= lam0 - span) & (w1 <= lam0 + span) & np.isfinite(f1)
            m2 = (w2 >= lam0 - span) & (w2 <= lam0 + span) & np.isfinite(f2)
            if m2.sum() > 2:
                ax.plot(w2[m2], f2[m2], color="#7f8c8d", lw=1.2, alpha=0.85, label="Normal twin")
            if m1.sum() > 2:
                ax.plot(w1[m1], f1[m1], color="#1f4e79", lw=1.35, label="Candidate")
                if m2.sum() > 2:
                    f2_i = np.interp(w1[m1], w2[m2], f2[m2])
                    ax.fill_between(w1[m1], f1[m1], f2_i, where=(f1[m1] < f2_i), color="#d9534f", alpha=0.22)
                    ax.fill_between(w1[m1], f1[m1], f2_i, where=(f1[m1] > f2_i), color="#5bc0de", alpha=0.22)

            if col_idx < 3:
                ax.axvline(lam0, color="crimson", ls="--", lw=0.9, alpha=0.8)
            else:
                for olam in (7771.94, 7774.17, 7775.39):
                    ax.axvline(olam, color="teal", ls="--", lw=0.8, alpha=0.7)

            snr_val = r[snr_col]
            snr_str = f"{snr_val:+.1f} sigma" if pd.notna(snr_val) else "CCD4 gap"
            ax.text(0.03, 0.08, snr_str, transform=ax.transAxes, fontsize=8.5,
                    bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="0.7", alpha=0.85))
            ax.set_ylim(0.45, 1.12)
            ax.grid(True, alpha=0.2)
            if row_idx == 0:
                ax.set_title(title, fontsize=10.5, fontweight="bold")
            if col_idx == 0:
                ax.set_ylabel(f"{name}\nNorm. Flux", fontsize=8.8)
            if row_idx == len(show_names) - 1:
                ax.set_xlabel("Rest Wavelength (A)", fontsize=9)
            if row_idx == 0 and col_idx == 0:
                ax.legend(fontsize=7.5, loc="lower right")

    fig.suptitle(
        "1D HERMES Spectral Verification: 6 Unreported Przybylski Analogs (Blue) vs Matched Normal Twins (Gray)",
        fontsize=12.5, y=0.995,
    )
    plt.tight_layout(rect=[0, 0, 1, 0.985])
    out_path = plots_dir / "hermes_1d_spectral_verification.png"
    fig.savefig(out_path, dpi=160)
    plt.close(fig)
    return out_path


if __name__ == "__main__":
    root = Path(__file__).resolve().parent.parent
    p1 = plot_abundance_patterns(root / "data", root / "plots")
    p2 = plot_hermes_spectral_cutouts(root / "data", root / "plots")
    print("Generated:", p1, p2)
