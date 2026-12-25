"""Retrospective temporal prediction, fitting only the dominant ZTF field."""
import json
from pathlib import Path

import numpy as np
from astropy.timeseries import LombScargle
from scipy.optimize import minimize_scalar

ROOT = Path(__file__).resolve().parents[1]


def read_band(band):
    path = ROOT / f'data/ztf/1400157173832960384_z{band}.csv'
    rows = np.genfromtxt(path, delimiter=',', skip_header=1, usecols=(2, 4, 5, 6, 13))
    sample = rows[(rows[:, 3] == 0) & (rows[:, 4] == 761), :3]
    sample[:, 0] -= 2459600
    return sample


def design(time, frequency, order):
    columns = [np.ones_like(time)]
    for harmonic in range(1, order + 1):
        phase = 2 * np.pi * harmonic * frequency * time
        columns.extend([np.cos(phase), np.sin(phase)])
    return np.column_stack(columns)


def fit(rows, frequency, order=1):
    time, mag, error = rows.T
    matrix = design(time, frequency, order)
    coef = np.linalg.lstsq(matrix / error[:, None], mag / error, rcond=None)[0]
    return coef, np.sum(((mag - matrix @ coef) / error) ** 2)


def optimize(samples, peak):
    def objective(freq):
        return sum(fit(rows, freq)[1] for rows in samples)
    return minimize_scalar(objective, bounds=(peak - 0.00015, peak + 0.00015),
                           method='bounded', options={'xatol': 1e-11}).x


def predict(rows, freq, order):
    early, late = rows[rows[:, 0] < 0], rows[rows[:, 0] >= 0]
    coef, _ = fit(early, freq, order)
    baseline = fit(early, freq, 0)[0][0]
    time, mag, error = late.T
    model = design(time, freq, order) @ coef
    gain = ((mag - baseline) ** 2 - (mag - model) ** 2) / error ** 2
    return dict(train=len(early), test=len(late), test_gain=gain.sum(),
                rms_constant=np.std(mag - baseline), rms_model=np.std(mag - model),
                correlation=np.corrcoef(model, mag)[0, 1])


def main():
    bands = {band: read_band(band) for band in 'gr'}
    early = [rows[rows[:, 0] < 0] for rows in bands.values()]
    grid = np.arange(0.1, 20, 1 / (10 * np.ptp(np.concatenate(early)[:, 0])))
    power = sum(LombScargle(*rows.T).power(grid, normalization='psd', method='fast')
                for rows in early)
    peak = optimize(early, grid[np.argmax(power)])
    full = optimize(list(bands.values()), peak)
    results = dict(train_frequency=peak, full_frequency=full, hours=24 / full, models={})
    for label, freq, order in [('winner', peak, 1), ('long', peak / 2, 2),
                               ('harmonic', peak, 2), ('minus', peak - 1.002738, 1),
                               ('plus', peak + 1, 1), ('plus_sidereal', peak + 1.002738, 1)]:
        if label in ('minus', 'plus', 'plus_sidereal'):
            freq = optimize(early, freq)
        results['models'][label] = {band: predict(rows, freq, order) for band, rows in bands.items()}
    for band, rows in bands.items():
        coef, chi = fit(rows, full)
        results[band] = dict(amplitude=np.hypot(*coef[1:]),
                             phase=np.arctan2(coef[2], coef[1]) / (2 * np.pi),
                             subharmonic_gain=chi - fit(rows, full / 2, 2)[1],
                             harmonic_gain=chi - fit(rows, full, 2)[1])
    (ROOT / 'data/wd1603_predict.json').write_text(json.dumps(results, indent=2) + '\n')
    print(peak, full, 24 / full, results['g'], results['r'])
    for label, scores in results['models'].items():
        print(label, [(row['test'], round(row['test_gain'], 2), round(row['correlation'], 3))
                      for row in scores.values()])


if __name__ == '__main__':
    main()
