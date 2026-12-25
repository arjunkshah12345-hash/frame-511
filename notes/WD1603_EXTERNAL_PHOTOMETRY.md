# WD 1603+492 external photometry (`1400157173832960384`)

Generated UTC: 2026-12-14T18:47:20Z

## ZTF reference (not independent)

- Target frequency **1.2455 c/d** → **19.27 h** from `pipelines/wd1603_joint_chi2.py` (joint Δχ²≈2833 on 1583 g + 1629 r ZTF points).
- This script does **not** re-fit ZTF; it only compares other surveys to the same frequency and aliases.

## Pan-STARRS DR2 detections (independent)

- **93** PSF magnitudes from **93** detection rows, MJD 55249.6–56846.4 (~1597 d).
- Bands: `{'g': 17, 'i': 26, 'r': 16, 'y': 17, 'z': 17}`. Query: MAST `detection.csv`, radius 1.8″.
- Magnitudes: AB from `psfFlux` (Jy), **m = −2.5 log₁₀ F + 8.9** (STScI; not per-row `zp`).
- Raw detections: `data/wd1603_external_panstarrs_detections_raw.csv`.

| band | n | top LS peak (c/d, h) | LS@1.2455 | best alias LS | semi amp @1.2455 (mag) |
|------|---|----------------------|-----------|---------------|------------------------|
| g | 17 | 0.403, 59.5 | 0.497 | f_minus_1_cd 0.456 | 0.051 |
| i | 26 | 0.174, 137.6 | 0.182 | f_minus_1_cd 0.182 | 0.027 |
| r | 16 | 0.469, 51.2 | 0.652 | f_plus_1_cd 0.688 | 0.036 |
| y | 17 | 0.392, 61.2 | 0.275 | two_f_minus_1_cd 0.360 | 0.055 |
| z | 17 | 0.249, 96.4 | 0.068 | two_f_minus_1_cd 0.213 | 0.006 |

**Readout:** Pan-STARRS is sparse (16–26 epochs per band). After AB calibration (F in Jy, ZP=8.90), mean mags are g≈17.93, r≈17.94, i≈18.02 (consistent with a G≈17.7 WD). **r** LS peak 0.47 c/d (51 h); LS@1.2455=0.65. No band’s highest peak sits at 19.27 h; semi-amplitudes at 1.2455 c/d are 0.006–0.055 mag. Not an independent confirmation of the ZTF 19.27 h modulation.

## Blockers (no light curve retrieved)

- **gaia_epoch:** https://gea.esac.esa.int/tap-server/tap/sync — HTML 'Temporarily unavailable' on 2026-12-14
- **tess:** no_timeseries_downloaded
- **atlas_forced:** blocked_no_api_token
- **crts:** blocked_dns
- **asassn_sky_patrol:** blocked_dns
- **ztf:** local_cache_exists_not_used_as_independent

## Reproduce

```bash
python3 pipelines/wd1603_external_photometry.py
```

Outputs: `data/wd1603_external_surveys.json`, `data/wd1603_external_lightcurves.json`,
`data/wd1603_external_panstarrs_detections_raw.csv`.
