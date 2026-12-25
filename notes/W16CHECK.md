# WD 1603+492 color phase lag check (`w16check`)

Fixed **1.24550725** c/d (**19.26926** h) from `PERIOD_CANDIDATES.md`; two-harmonic WLS per band.
Times: CSV **`hjd`** → HJD−2459600 in fits.

## Matched nights only

- **687** HJD nights with both g and r (1290 g / 1295 r points).
- g−r lag **0.0519** cycles (0.999 h); **g reaches maximum fundamental magnitude later than r**.
- All-epoch shape reference: **0.0450** [0.0257, 0.0645] (`wd1603_shape.json`, per-band night bootstrap).

## Independent: dense-grid fundamental maximum magnitude

- Steps **360000**: lag **0.0519** cycles (arctan2 **0.0519**, Δ **1.65e-06**).
- **g reaches maximum fundamental magnitude later than r**.

## Closest g/r pairs (≤60 min, closest per night)

- **385** / **687** nights qualify; median closest Δt **34.93** min.
- Lag on qualifying nights (one pair per night): **0.0626** cycles; **g reaches maximum fundamental magnitude later than r**.
- Paired bootstrap (**2000** draws, **385** nights): median **0.0622**, 95% **[0.0263, 0.1018]**; bootstrap share with lag>0 **1.000** (resample fraction, not a probability).

## Independent time splits (matched nights within each half)

- Early (HJD−2459600 < 0.0): **0.0634** cycles on **447** paired nights.
- Late (≥ 0.0): **0.0219** on **240** nights.

## Paired night bootstrap (whole nights, g and r together)

- **2000** resamples of **687** nights: median **0.0520**, 95% **[0.0303, 0.0724]**; bootstrap share with lag>0 **1.000** (resample fraction, not a probability).

## Cadence null: zero-lag injection at actual times

- **2000** trials, shared φ₀, band amplitudes from matched fit: median lag **-0.0002**, 95% **[-0.0192, 0.0197]**, σ **0.0100** cycles.

## Limits

Positive lag means the g-band fundamental reaches maximum magnitude later than r, not an earlier g turnover. Matched-night lag (~0.052 cycles, ~1.0 h) matches dense-grid phase and survives restricting to nights with a g/r exposure within 60 min (one closest pair counted per night). Paired bootstrap 95% interval excludes 0 on full and close-pair subsets. Zero-lag injection at real timestamps centers near 0. Conditional on fixed frequency and two-harmonic WLS; not light-travel or polarimetry.

`python3 pipelines/w16check.py` → `data/w16check.json`
