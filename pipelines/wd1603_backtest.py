"""Compare fixed ZTF g/r templates with earlier PS1 nights, allowing only band offsets."""
import json
import numpy as np
from astropy import units
from astropy.coordinates import SkyCoord, EarthLocation
from astropy.time import Time
from astropy.utils import iers
from wd1603_predict import ROOT, fit, design, read_band, optimize

iers.conf.auto_download = False
target = SkyCoord(241.15559, 49.13597, unit='deg')
site = EarthLocation.from_geodetic(-156.257, 20.708, 3055)
source = ROOT / 'data/wd1603_external_panstarrs_detections_raw.csv'
data = np.genfromtxt(source, delimiter=',', names=True, dtype=None, encoding='utf8')
frequency = json.loads((ROOT / 'data/wd1603_predict.json').read_text())['full_frequency']
random = np.random.default_rng(1603)
results = {}
bands = [read_band(band) for band in 'gr']
alternatives = [optimize(bands, peak) for peak in (0.2428, 0.7572, 2.2455, 3.2482)]
total_null = np.zeros(50000)
for index, band in enumerate('gr', start=1):
    rows = data[(data['filterID'] == index) & (data['psfFlux'] > 0)]
    dates = Time(rows['obsTime'], format='mjd', scale='utc', location=site)
    time = dates.jd + dates.light_travel_time(target, 'heliocentric').to_value(units.day) - 2459600
    mags = 8.90 - 2.5 * np.log10(rows['psfFlux'])
    coef = fit(read_band(band), frequency, 2)[0]
    predicted = design(time, frequency, 2) @ coef
    night = np.floor(rows['obsTime'])
    values, model = np.array([[np.mean(series[night == key]) for key in np.unique(night)]
                              for series in (mags, predicted)])
    values -= values.mean()
    model -= model.mean()
    gain = 2 * values @ model - model @ model
    alias_scores = {}
    for alias in alternatives:
        curve = design(time, alias, 2) @ fit(bands[index - 1], alias, 2)[0]
        means = np.array([curve[night == key].mean() for key in np.unique(night)])
        alias_scores[str(alias)] = np.std(values - means)
    shuffled = random.permuted(np.tile(values, (len(total_null), 1)), axis=1)
    null = 2 * (shuffled @ model) - model @ model
    total_null += null
    gains = []
    for skip in range(len(values)):
        kept = np.arange(len(values)) != skip
        gains.append(np.var(values[kept]) - np.var((values - model)[kept]))
    results[band] = dict(count=len(time), nights=len(values), gain=gain,
                         alias_rms=alias_scores,
                         leave_one_out_min_variance_gain=min(gains),
                         correlation=np.corrcoef(model, values)[0, 1],
                         rms_constant=np.std(values), rms_predicted=np.std(values - model),
                         permutation_p=(1 + np.sum(null >= gain)) / (len(null) + 1))
total = sum(row['gain'] for row in results.values())
results['joint_p'] = (1 + np.sum(total_null >= total)) / (len(total_null) + 1)
print(results)
(ROOT / 'data/wd1603_backtest.json').write_text(json.dumps(results, indent=2) + '\n')
