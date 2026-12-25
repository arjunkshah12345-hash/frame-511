# Published Chandra "fast transients" that are ACIS-S4 streak noise (Dec 25 2026)

## Claims
1. **XRT 161125** (FXT 18, Quirola-Vasquez+2023, A&A 675 A44; obs 19310; 36.71489 -1.08317) is streak noise.
2. **XT 160625** (CuDiDi, Saathoff & Larsson 2026, arXiv:2603.21791; obs 18131), featured there as the most extreme of four
   "T90=0 s" transients, with detector origin called unlikely, is streak noise.
3. CuDiDi **XT 161125** (obs 19310, a different position; golden) and **XT 181213b** (obs 21990; start_or_end flag only) are too.
4. CuDiDi **XT 061120** (obs 7921, golden) is partly streaks; a weak excess is left.
5. **XT 071113** (obs 8129, ccd 2, frame 412) and **XT 080114** (obs 9380, ccd 0, frame 2566), both golden, are single-row detector events off S4:
   13 photons in row 575 over columns 69-152, and 13 in row 572 over columns 518-600 (whole-row counts). No PSF is one pixel high and ~80 wide.
   The mechanism (cosmic ray or streak) is not established.

## Evidence
CIAO 4.19 `destreak` (defaults, filter=yes) on archive evt2, 0.3-7 keV counts in aperture vs local background:
| event | obs | before | after |
|---|---|---|---|
| XRT 161125 (12") | 19310 | 19 vs 2.0 | 3 vs 1.5 (p=0.18) |
| XT 161125 (12") | 19310 | 18 vs 2.4 | 3 vs 1.7 (p=0.23) |
| XT 160625 (12") | 18131 | 21 vs 2.7 | 4 vs 1.9 (p=0.13) |
| XT 181213b (12") | 21990 | 12 vs 2.0 | 3 vs 1.1 (p=0.10) |
| XT 061120 (12") | 7921 | 236 vs 120 | 133 vs 100 (p=8e-4) |
| XT 071113 (12", ccd 2) | 8129 | 13 vs 2.1 | 5 vs 2.1 (p=0.07) |
| control XT 170421 (11.2") | 19437 | 10 vs 2.6 | 10 vs 2.5 |
| control XT 211119 (9.5") | 26208 | 22 vs 4.5 | 22 vs 4.1 |
| control XRT 200515 (14") | 23022 | 192 vs 22.8 | 179 vs 18.4 |
- XT 160625: 21 of the 22 S4 events in frame 511 sit in 7 rows (chipy 525-538) at repeating columns.
- **Same columns in different observations** (571, 577, 581, 583, 590 ...). Cross-overlap of streak-event column histograms at
  zero shift vs shifts of +-1..30 columns: 8.1-13.4 sigma for all six pairs of 19310, 18131, 21990, 23022 (`pipelines/cols.py`).
- **Limits of the row test / destreak for XT 160625**: 19 of its photons are in one frame, so a real compact flash could trip the rule
  by chance (Gaussian Monte Carlo p=0.02, `pipelines/sf_test.py`). destreak is therefore not decisive for this event alone. The columns are:
- **Template from other observations only** (`pipelines/col_template.py`): burst photons on top-25% streak columns: XT 160625 19/19
  (shifted by +-1..30 columns: mean 5.2, max 15), XRT 161125 21/22 (6.2, 17), XT 181213b 9/9 (2.6, 6), XT 161125 15/15 (4.0, 9).
  Zero shift ranks 1st of 61 for every event, so p<=1/61 each from this null (shifts are not independent).
- Row test (>=3 events, same frame/node/row) on all 934 CuDiDi events with no flag other than start_or_end
  (`pipelines/streak_all.py`, `data/fxt/streak_golden.jsonl`): S4 4/6 streak-heavy; other chips 2/928.
- Seven other QV2023 FXTs: zero streak events. Our XRT 250408 and XRT 221220: zero.
- XRT 161125 is the QV2023 spectral outlier (Gamma >~ 6.5); XT 160625 spectrum is likewise very soft.

## Why they got through
- Archive processing ran destreak on level 1 with filter=no; residual streaks remain in public evt2 (394 more S4 events flagged in 19310).
- QV2023 checked glvary, spread over many pixels, afterglows; CuDiDi checked *readout* streaks (bright-source trails), edges, afterglows.
  S4 horizontal streak noise is a different thing; neither text mentions it (keyword search only).
- QV2023's 6.1 ks for 19310 = TSTOP-TSTART (6,078 s); usable exposure 3.9 ks.

## Caveats
- Counts of 934/928 use an early Zenodo version with duplicates; the current one (record 19160904) gives 931/925, same seven events (used in note/).
- S4 streaks themselves are long documented (Houck 2000, MIT memo); only their presence in these catalogues is new.
- Novelty: keyword/web search only. The row rule was defined after seeing XRT 161125, then fixed for everything else.
- Not contacted anyone. A short research note (RNAAS) + email to both author teams is the natural outlet.
