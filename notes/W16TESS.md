# WD 1603+492 (TIC 1200962683): independent TESS confirmation of the 19.27 h cycle

December 16, 2026. Seven TESSCut FFI sectors (23, 24, 25, 50, 51, 77, 78), 15x15 px, hourly bins.

Score fixed before looking: ZTF-r two-harmonic waveform at 1.24550725 c/d, phase and shape frozen, one gain per sector, inverse-variance stack. Detrending: cubic per segment + 4 principal components from pixels >3 px away; the template is projected through the same basis.

- Stack gain 12.42 +/- 1.23 e/s per unit fractional flux, **z = 10.1**. Expected from Tmag 17.768: 11.72 e/s, so ratio 1.06: the signal has the size expected if all of it belongs to this star.
- All seven sectors positive (2.4 to 5.0 sigma each).
- Null, 942 trials of the same waveform at other frequencies/phases: std 1.01, largest |z| 3.36.
- Blind TESS-only sinusoid search 0.4-5 c/d: highest peak 1.2456 c/d, chi2 gain 86.3; next 23.0.
- Daily aliases (+/-1, +/-1.002738 c/d, refit to ZTF): |z| < 0.9. Ruled out.
- Map peak 0" E, 7" N of the star (grid 7", TESS pixel 21"). Unresolved blends within a few arcsec not excluded.
- 38.54 h double-hump test on ZTF (`w16half.py`): odd harmonics dchi2 4.9 g / 2.9 r, at the null median. No evidence for unequal humps; equal humps remain possible.

Flux scale: nominal TESS zero point 20.44, Gaussian PSF sigma 0.85 px; neither calibrated here, so the ratio is approximate.

Reproduce: `python3 pipelines/w16tess.py`, `python3 pipelines/w16half.py`. Output `data/w16tess.json`.
