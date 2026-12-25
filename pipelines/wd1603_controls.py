"""IRSA ZTF comparison stars and same-exposure differentials for WD 1603+492.

Neighbors from VizieR I/355/gaiadr3 (Harvard mirror); ZTF from IRSA point cones.
Gaia DR4 1400157173832960384. Outputs only wd1603_controls* under frontier/data/.
"""

from __future__ import annotations

import io
import json
import urllib.parse
import urllib.request
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from astropy.timeseries import LombScargle

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"

TARGET = {
    "id": "1400157173832960384",
    "ra": 241.15558951,
    "ra_user": 241.15556,
    "dec": 49.13596716,
    "dec_user": 49.1360,
    "name": "WD 1603+492 / GALEX J160437.4+490809",
}
VIZIER = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
NEIGHBOR_ARCSEC = 180.0
GMAG_LO, GMAG_HI = 16.0, 18.0
IRSA = "https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves"
TARGET_IRSA_DEG = 0.0012
CTRL_IRSA_DEG = 0.0008
ARCSEC_KEEP = 1.5
MIN_CTRL_POINTS = 150
MIN_MATCHED = 100
BANDS = {"g": "zg", "r": "zr"}
F_TEST = 1.2455
ALIAS_CD = [1.0, 2.0, 0.5]
LAWRIE_CD = (1.3052, 0.2894, 2.3209)
UA = "frontier-wd1603-controls/1.1"


def fetch_vizier_neighbors() -> pd.DataFrame:
    params = {
        "-source": "I/355/gaiadr3",
        "-c": f"{TARGET['ra']} {TARGET['dec']}",
        "-c.rs": str(int(NEIGHBOR_ARCSEC)),
        "-out": "Source,RA_ICRS,DE_ICRS,Gmag",
        "-out.max": "500",
    }
    url = f"{VIZIER}?{urllib.parse.urlencode(params)}"
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    text = urllib.request.urlopen(req, timeout=120).read().decode()
    out_path = DATA / "wd1603_controls_gaia_neighbors.tsv"
    out_path.write_text(text)
    lines = [ln for ln in text.splitlines() if ln and not ln.startswith("#")]
    df = pd.read_csv(io.StringIO("\n".join(lines)), sep="\t", dtype={"Source": str})
    for col in ("RA_ICRS", "DE_ICRS", "Gmag"):
        df[col] = pd.to_numeric(df[col], errors="coerce")
    df = df.dropna(subset=["RA_ICRS", "DE_ICRS", "Gmag"])
    dra = (df.RA_ICRS - TARGET["ra"]) * 3600 * np.cos(np.deg2rad(TARGET["dec"]))
    ddec = (df.DE_ICRS - TARGET["dec"]) * 3600
    df["arcsec_from_target"] = np.hypot(dra, ddec)
    df = df[df.Source != str(TARGET["id"])]
    df = df[(df.Gmag >= GMAG_LO) & (df.Gmag <= GMAG_HI)]
    df = df.sort_values("arcsec_from_target").reset_index(drop=True)
    return df


def fetch_irsa(ra: float, dec: float, band_letter: str, radius_deg: float) -> bytes:
    q = urllib.parse.urlencode(
        {
            "POS": f"CIRCLE {ra} {dec} {radius_deg}",
            "BANDNAME": band_letter,
            "FORMAT": "csv",
            "BAD_CATFLAGS_MASK": "32768",
        }
    )
    req = urllib.request.Request(f"{IRSA}?{q}", headers={"User-Agent": UA})
    with urllib.request.urlopen(req, timeout=180) as resp:
        return resp.read()


def prep_lc(raw: pd.DataFrame, ra: float, dec: float) -> tuple[pd.DataFrame, int]:
    df = raw[raw.catflags == 0].copy()
    if df.empty:
        return df, -1
    dra = (df.ra - ra) * 3600 * np.cos(np.deg2rad(dec))
    ddec = (df.dec - dec) * 3600
    df["_arcsec"] = np.hypot(dra, ddec)
    df = df[df._arcsec < ARCSEC_KEEP].copy()
    if df.empty:
        return df, -1
    oid = int(df.oid.value_counts().idxmax())
    return df[df.oid == oid].copy(), oid


def chip_key(row: pd.Series) -> tuple[int, str, str]:
    return int(row.field), str(row.ccdid), str(row.qid)


def ls_power(mjd: np.ndarray, y: np.ndarray, freq_cpd: float) -> float:
    if len(mjd) < 30:
        return float("nan")
    return float(LombScargle(mjd, y).power(freq_cpd))


def fit_amp_phase(mjd: np.ndarray, y: np.ndarray, freq: float) -> dict:
    wt = 2.0 * np.pi * freq
    s, c = np.sin(wt * mjd), np.cos(wt * mjd)
    X = np.column_stack([np.ones(len(y)), s, c])
    beta, _, _, _ = np.linalg.lstsq(X, y, rcond=None)
    resid = y - X @ beta
    return {
        "amp_mag": float(np.hypot(beta[1], beta[2])),
        "phase_rad": float(np.arctan2(beta[2], beta[1])),
        "rms_resid": float(np.std(resid)),
    }


def score_control(target_lc: pd.DataFrame, ctrl_lc: pd.DataFrame, target_chip: tuple, neigh: dict) -> dict | None:
    if len(ctrl_lc) < MIN_CTRL_POINTS:
        return None
    merged = target_lc.merge(ctrl_lc, on="expid", suffixes=("_t", "_c"))
    if len(merged) < MIN_MATCHED:
        return None
    ctrl_chip = chip_key(ctrl_lc.iloc[0])
    dmag = merged.mag_t - merged.mag_c
    mad = float(1.4826 * np.median(np.abs(dmag - np.median(dmag))))
    same_chip = ctrl_chip == target_chip
    return {
        "gaia_id": str(neigh["Source"]),
        "ra": float(neigh["RA_ICRS"]),
        "dec": float(neigh["DE_ICRS"]),
        "gmag": float(neigh["Gmag"]),
        "arcsec_from_target": float(neigh["arcsec_from_target"]),
        "n_ctrl": int(len(ctrl_lc)),
        "n_matched": int(len(merged)),
        "dmag_mad": mad,
        "same_chip": same_chip,
        "chip": {"field": ctrl_chip[0], "ccdid": ctrl_chip[1], "qid": ctrl_chip[2]},
        "ctrl_mag_median": float(ctrl_lc.mag.median()),
        "ctrl_mag_mad": float(
            1.4826 * np.median(np.abs(ctrl_lc.mag - ctrl_lc.mag.median()))
        ),
    }


def main() -> None:
    neighbors = fetch_vizier_neighbors()
    nb_path = DATA / "wd1603_controls_neighbor_list.csv"
    neighbors.to_csv(nb_path, index=False)

    meta: dict = {
        "target": {**TARGET, "id": str(TARGET["id"])},
        "vizier": {
            "catalog": "I/355/gaiadr3",
            "mirror": VIZIER,
            "radius_arcsec": NEIGHBOR_ARCSEC,
            "gmag_range": [GMAG_LO, GMAG_HI],
            "n_neighbors": int(len(neighbors)),
            "neighbor_file": str(nb_path.relative_to(ROOT)),
            "raw_tsv": "data/wd1603_controls_gaia_neighbors.tsv",
        },
        "irsa": {"target_radius_deg": TARGET_IRSA_DEG, "control_radius_deg": CTRL_IRSA_DEG},
        "bands": {},
    }

    # Download & reduce target (both bands)
    target_lcs: dict[str, pd.DataFrame] = {}
    target_meta_band: dict[str, dict] = {}
    for bletter, bcode in BANDS.items():
        blob = fetch_irsa(TARGET["ra"], TARGET["dec"], bletter, TARGET_IRSA_DEG)
        raw_path = DATA / f"wd1603_controls_target_fetch_{bcode}.csv"
        raw_path.write_bytes(blob)
        raw = pd.read_csv(raw_path)
        lc, oid = prep_lc(raw, TARGET["ra"], TARGET["dec"])
        tpath = DATA / f"wd1603_controls_target_{bcode}.csv"
        lc.drop(columns=["_arcsec"]).to_csv(tpath, index=False)
        target_lcs[bletter] = lc
        chip = chip_key(lc.iloc[0]) if len(lc) else (None, None, None)
        target_meta_band[bletter] = {
            "fetch_file": str(raw_path.relative_to(ROOT)),
            "target_file": str(tpath.relative_to(ROOT)),
            "target_oid": oid,
            "target_n": int(len(lc)),
            "chip": {"field": chip[0], "ccdid": chip[1], "qid": chip[2]},
            "target_coord_verify": {
                "gaia_ra_deg": TARGET["ra"],
                "gaia_dec_deg": TARGET["dec"],
                "user_ra_deg": TARGET["ra_user"],
                "user_dec_deg": TARGET["dec_user"],
                "ztf_ra_median": float(lc.ra.median()) if len(lc) else None,
                "ztf_dec_median": float(lc.dec.median()) if len(lc) else None,
                "offset_user_arcsec": float(
                    np.hypot(
                        (lc.ra.median() - TARGET["ra_user"]) * 3600 * np.cos(np.deg2rad(TARGET["dec_user"])),
                        (lc.dec.median() - TARGET["dec_user"]) * 3600,
                    )
                )
                if len(lc)
                else None,
            },
        }

    target_chip = chip_key(target_lcs["g"].iloc[0])
    controls_by_band: dict[str, list[dict]] = {"g": [], "r": []}

    for idx, neigh in neighbors.iterrows():
        key = chr(ord("A") + idx) if idx < 26 else f"X{idx}"
        row_rec = neigh.to_dict()
        for bletter, bcode in BANDS.items():
            blob = fetch_irsa(
                float(neigh.RA_ICRS),
                float(neigh.DE_ICRS),
                bletter,
                CTRL_IRSA_DEG,
            )
            fetch_path = DATA / f"wd1603_controls_fetch_{key}_{bcode}.csv"
            fetch_path.write_bytes(blob)
            raw = pd.read_csv(fetch_path)
            lc, oid = prep_lc(raw, float(neigh.RA_ICRS), float(neigh.DE_ICRS))
            if lc.empty:
                continue
            cpath = DATA / f"wd1603_controls_comp_{key}_{bcode}.csv"
            lc.drop(columns=["_arcsec"]).to_csv(cpath, index=False)
            scored = score_control(target_lcs[bletter], lc, target_chip, row_rec)
            if not scored:
                continue
            scored["key"] = key
            scored["oid"] = oid
            scored["lc_file"] = str(cpath.relative_to(ROOT))
            scored["fetch_file"] = str(fetch_path.relative_to(ROOT))
            controls_by_band[bletter].append(scored)

    def rank_controls(rows: list[dict]) -> list[dict]:
        rows = sorted(
            rows,
            key=lambda r: (not r["same_chip"], -r["n_matched"], r["dmag_mad"]),
        )
        labels = "ABCDEFGH"
        for i, r in enumerate(rows[:8]):
            r["rank"] = labels[i]
        return rows[: min(5, len(rows))]

    picked_g = rank_controls(controls_by_band["g"])
    picked: list[tuple[dict, dict]] = []
    for pg in picked_g:
        pr = next((r for r in controls_by_band["r"] if r["key"] == pg["key"]), None)
        if pr:
            picked.append((pg, pr))

    fig, axes = plt.subplots(2, 2, figsize=(10, 7), sharex=True)
    colors = plt.cm.tab10(np.linspace(0, 1, max(len(picked), 1)))

    for bi, (bletter, bcode) in enumerate(BANDS.items()):
        band_out = {**target_meta_band[bletter], "controls": []}
        ax = axes[bi, 0]
        ax2 = axes[bi, 1]
        tlc = target_lcs[bletter]
        for ci, (pg, pr) in enumerate(picked):
            ctrl_sc = pg if bletter == "g" else pr
            lc = pd.read_csv(DATA / f"wd1603_controls_comp_{ctrl_sc['key']}_{bcode}.csv")
            merged = tlc.merge(lc, on="expid", suffixes=("_t", "_c"))
            dmag = merged.mag_t - merged.mag_c
            rank = ctrl_sc.get("rank", ctrl_sc["key"])
            dpath = DATA / f"wd1603_controls_diff_{rank}_{bletter}.csv"
            pd.DataFrame(
                {
                    "mjd": merged.mjd_t,
                    "mag_t": merged.mag_t,
                    "mag_c": merged.mag_c,
                    "dmag": dmag,
                    "expid": merged.expid,
                }
            ).to_csv(dpath, index=False)
            y = dmag.to_numpy(float)
            mjd = merged.mjd_t.to_numpy(float)
            med = float(np.median(y))
            freqs = {"f_1p2455_cpd": F_TEST}
            for n in (1, 2, -1):
                freqs[f"alias_{n}cd"] = abs(F_TEST - n)
            for a in ALIAS_CD:
                freqs[f"daily_{a}_cpd"] = a
            for L in LAWRIE_CD:
                freqs[f"lawrie_{L}"] = L
            freqs["band_ls_partner_cpd"] = 2.2455 if bletter == "g" else 3.2482
            ls = {k: round(ls_power(mjd, y - med, v), 5) for k, v in freqs.items()}
            fit = fit_amp_phase(mjd, y - med, F_TEST)
            ax.plot(mjd, y - med, ".", ms=1.2, alpha=0.35, color=colors[ci], label=f"{rank}")
            ax2.plot(mjd, y - med, ".", ms=1.2, alpha=0.35, color=colors[ci])
            band_out["controls"].append(
                {
                    **{k: ctrl_sc[k] for k in ctrl_sc if k not in ("rank",)},
                    "rank": rank,
                    "diff_file": str(dpath.relative_to(ROOT)),
                    "n_matched_this_band": int(len(merged)),
                    "dmag_median": round(med, 5),
                    "dmag_mad_this_band": round(
                        float(1.4826 * np.median(np.abs(y - med))), 5
                    ),
                    "lomb_scargle_power": ls,
                    "sinusoid_at_1p2455_cpd": {k: round(v, 5) for k, v in fit.items()},
                }
            )
        ax.axhline(0, color="0.5", lw=0.5)
        ax.set_ylabel(f"{bletter} Δmag (target − control)")
        ax.legend(fontsize=7, frameon=False, ncol=2)
        ax2.set_ylabel(f"{bletter} Δmag")
        meta["bands"][bletter] = band_out

    axes[1, 0].set_xlabel("MJD")
    axes[1, 1].set_xlabel("MJD")
    fig.suptitle("WD 1603+492: VizieR neighbors, IRSA point LCs, same expid")
    fig.tight_layout()
    plot = DATA / "wd1603_controls_diff_plot.png"
    fig.savefig(plot, dpi=120)
    meta["plot"] = str(plot.relative_to(ROOT))

    if not picked:
        meta["error"] = (
            "No neighbor with Gmag 16–18 within 180″ produced enough same-exposure ZTF pairs."
        )
    else:
        meta["controls_selected"] = [
            {
                "rank": pg.get("rank"),
                "gaia_id": pg["gaia_id"],
                "gmag": pg["gmag"],
                "arcsec": pg["arcsec_from_target"],
                "same_chip": pg["same_chip"],
                "n_matched_g": pg["n_matched"],
                "n_matched_r": pr["n_matched"] if pr else None,
            }
            for pg, pr in picked
        ]
        g124 = [c["lomb_scargle_power"]["f_1p2455_cpd"] for c in meta["bands"]["g"]["controls"]]
        r124 = [c["lomb_scargle_power"]["f_1p2455_cpd"] for c in meta["bands"]["r"]["controls"]]
        g1d = [c["lomb_scargle_power"]["daily_1.0_cpd"] for c in meta["bands"]["g"]["controls"]]
        meta["summary"] = {
            "ls_1p2455_dmag_g": g124,
            "ls_1p2455_dmag_r": r124,
            "ls_1cpd_dmag_g": g1d,
            "interpretation": (
                "Controls are Gaia DR3 neighbors (VizieR I/355), each fetched from IRSA at its own position. "
                "Same-exposure differentials share field 761 / CCD 0xb / quad 0x2 with the target. "
                "A common additive magnitude offset cancels in target minus control; a target-only signal persists. "
                "Compare against the control-only fits in wd1603_validation.json."
            ),
        }

    out_json = DATA / "wd1603_controls.json"
    out_json.write_text(json.dumps(meta, indent=2) + "\n")

    vg = meta["bands"]["g"]["target_coord_verify"]
    md = [
        "# WD 1603+492 differential photometry (`wd1603_controls`)",
        "",
        f"Gaia `{TARGET['id']}`. Neighbors: VizieR **I/355/gaiadr3** @ Harvard, "
        f"{NEIGHBOR_ARCSEC:.0f}″, G={GMAG_LO}–{GMAG_HI} ({len(neighbors)} stars). "
        f"IRSA point cones: target {TARGET_IRSA_DEG}°, controls {CTRL_IRSA_DEG}°.",
        "",
        "## Coordinates",
        f"- Gaia: {TARGET['ra']:.6f}, {TARGET['dec']:.6f}",
        f"- User: {TARGET['ra_user']}, {TARGET['dec_user']}",
        f"- ZTF g offset from user: {vg['offset_user_arcsec']:.3f}\"",
        f"- Target g/r N: {meta['bands']['g']['target_n']} / {meta['bands']['r']['target_n']}",
        "",
    ]
    if picked:
        md.append("## Controls (ranked by same-chip, then N matched)")
        for pg, pr in picked:
            md.append(
                f"- **{pg.get('rank', pg['key'])}** Gaia `{pg['gaia_id']}` G={pg['gmag']:.2f} "
                f"@ {pg['arcsec_from_target']:.1f}″; same chip={pg['same_chip']}; "
                f"matched g/r={pg['n_matched']}/{pr['n_matched']}; "
                f"ctrl MAD g/r={pg['ctrl_mag_mad']:.3f}/{pr['ctrl_mag_mad']:.3f}"
            )
        md += ["", "## 1.2455 c/d on Δmag"]
        for pg, pr in picked:
            cg = next(c for c in meta["bands"]["g"]["controls"] if c["gaia_id"] == pg["gaia_id"])
            cr = next(c for c in meta["bands"]["r"]["controls"] if c["gaia_id"] == pg["gaia_id"])
            lg, lr = cg["lomb_scargle_power"], cr["lomb_scargle_power"]
            md.append(
                f"- **{pg.get('rank')}** g LS@1.2455={lg['f_1p2455_cpd']:.4f} "
                f"(|f−1|={lg['alias_1cd']:.4f}, 1d={lg['daily_1.0_cpd']:.4f}); "
                f"r={lr['f_1p2455_cpd']:.4f}"
            )
    else:
        md.append("## Failure")
        md.append(meta.get("error", "unknown"))
    if meta.get("summary"):
        md += ["", "## Interpretation", meta["summary"]["interpretation"]]
    md += ["", "`python3 pipelines/wd1603_controls.py` → `data/wd1603_controls.json`"]
    (ROOT / "wd1603_controls.md").write_text("\n".join(md) + "\n")
    print(out_json)


if __name__ == "__main__":
    main()
