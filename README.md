# Frame 511

[![Frame 511: two flashes, six false alarms](site/assets/og.png)](https://arjunkshah12345-hash.github.io/frame-511/)

A re-check of brief X-ray flashes in the public Chandra archive.

**Website:** https://arjunkshah12345-hash.github.io/frame-511/ · **Research note:** [note/note.pdf](note/note.pdf)

This work is not peer reviewed. "New" means no earlier report was found in catalogues, alerts or papers; one may have been missed.

## Findings

| Finding | Status |
|---|---|
| **XRT 250408** (ObsID 30892): 37 photons in 27 minutes, 0.7 expected | New fast X-ray transient candidate |
| **XRT 221220** (ObsID 25452): 39 photons in 55 minutes, 1.5 expected | New fast X-ray transient candidate |
| **XRT 161125, XT 160625, XT 161125, XT 181213b** | Published events explained by ACIS-S4 streak noise |
| **XT 071113, XT 080114** | Published events confined to one detector row; cause unknown |
| **XT 061120** | Published event, partly streak noise; a weak excess remains |
| **WD 1603+492** | Known magnetic white dwarf; photometric period 19.269 h, seen in ZTF and TESS |

The published events come from [Quirola-Vásquez et al. 2023](https://arxiv.org/abs/2304.13795) (XRT 161125) and [Saathoff & Larsson 2026](https://arxiv.org/abs/2603.21791) (the rest). S4 streak noise itself has been [documented since 2000](https://space.mit.edu/ASC/docs/s4_streak_algorithm_000801.pdf).

## Verify

```sh
pip install -r requirements.txt
python3 verify/verify_xray.py     # downloads about 110 MB from the Chandra archive
python3 verify/verify_wd1603.py   # downloads ZTF photometry from IRSA
python3 verify/export_site.py     # rebuilds the website's figure data
python3 verify/render_fields.py   # redraws the website's X-ray pictures
```

These scripts share no code with the search. Saved results are in `verify/*.json`.

## What is where

- `verify/`: independent re-derivation of the headline numbers
- `pipelines/`: the search and test code as it was run. Some scripts expect large intermediate files that are not included.
- `notes/`: working notes with checks, non-detections and caveats
- `note/`: draft research note
- `site/`: the website

## Not re-verified here

- CIAO `destreak` counts in the note were run once with CIAO 4.19. The independent script reproduces the row test, not `destreak`.
- Spectral fits used an approximate instrument response. Treat fluxes as uncertain by a factor of about 1.5.
- The gamma-ray and alert-stream non-detections in `notes/` were not repeated.

## Credit

Arjun Shah, independent researcher. Analysis, code and text were produced with an AI assistant (Claude). Data: Chandra Data Archive, ZTF/IRSA, TESS/MAST. Code is MIT licensed; photographs are by NASA; the Schibsted Grotesk font is under the SIL Open Font License.
