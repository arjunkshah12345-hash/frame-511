"""Check inter-band phase lag and waveform using paired night resampling."""
import json
import numpy as np
from wd1603_predict import ROOT, fit, read_band, design


def summarize(coefs):
    phases = np.arctan2(coefs[:, 2], coefs[:, 1]) / (2 * np.pi)
    return np.array([phases[0] - phases[1], *np.hypot(coefs[:, 1], coefs[:, 2]),
                     *np.hypot(coefs[:, 3], coefs[:, 4])])


def main():
    freq = json.loads((ROOT / 'data/wd1603_predict.json').read_text())['full_frequency']
    samples = [read_band(band) for band in 'gr']
    nights = np.unique(np.floor(np.concatenate(samples)[:, 0]))
    normal = np.zeros((2, len(nights), 5, 6))
    for index, rows in enumerate(samples):
        time, mag, error = rows.T
        matrix = design(time, freq, 2)
        products = matrix[:, :, None] * np.column_stack((matrix, mag))[:, None, :]
        np.add.at(normal[index], np.searchsorted(nights, np.floor(time)), products / error[:, None, None] ** 2)

    def solve(weights):
        system = np.einsum('bnij,n->bij', normal, weights)
        return summarize(np.linalg.solve(system[:, :, :5], system[:, :, 5:])[:, :, 0])

    random = np.random.default_rng(1603)
    draws = [solve(np.bincount(random.integers(len(nights), size=len(nights)), minlength=len(nights)))
             for _ in range(2000)]
    result = dict(fields=['g_minus_r_cycles', 'g_amp', 'r_amp', 'g_second_amp', 'r_second_amp'],
                  nights=len(nights), full=solve(np.ones(len(nights))).tolist(),
                  bounds95=np.percentile(draws, [2.5, 97.5], axis=0).tolist(), seasons={})
    for year in range(2018, 2026):
        group = [rows[2018 + np.floor((rows[:, 0] + 1480) / 365.25) == year] for rows in samples]
        if min(map(len, group)) >= 25:
            result['seasons'][year] = summarize(np.array([fit(rows, freq, 2)[0] for rows in group])).tolist()
    (ROOT / 'data/wd1603_shape.json').write_text(json.dumps(result, indent=2) + '\n')
    print(result['nights'], np.round([result['full'], *result['bounds95']], 5))
    print({year: round(values[0], 4) for year, values in result['seasons'].items()})


if __name__ == '__main__':
    main()
