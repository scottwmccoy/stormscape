"""Kdp must survive non-meteorological PhiDP noise ahead of the rain (2026-12-10).

Regression for the Pine Nut finding: unfiltered kdp_maesaka flattened Kdp to ~0
in a real core at ~100 km because clear-air gates with random PhiDP preceded it
along the ray. Synthetic version: random PhiDP (rhoHV 0.5, low Z) for the first
part of each ray, then a rain segment where PhiDP rises at a known 1.0 deg/km.
"""
import numpy as np
import pytest

pyart = pytest.importorskip("pyart")

from stormscape import nexrad as N


def _radar(true_kdp=1.0, gate_m=250.0, ngates=400, nrays=4, seed=0):
    rng = np.random.default_rng(seed)
    r = pyart.testing.make_empty_ppi_radar(ngates, nrays, 1)
    r.range["data"] = np.arange(ngates) * gate_m + gate_m / 2
    rkm = r.range["data"] / 1000.0
    z = np.full((nrays, ngates), 5.0)
    rho = np.full((nrays, ngates), 0.5)
    phi = rng.uniform(0, 360, (nrays, ngates))            # clear air: random phase
    rain = (rkm > 60) & (rkm < 80)
    z[:, rain] = 45.0
    rho[:, rain] = 0.99
    phi0 = 70.0
    prof = phi0 + 2 * true_kdp * np.clip(rkm - 60, 0, 20)  # PhiDP rises 2*Kdp per km
    phi[:, rain] = prof[rain] + rng.normal(0, 2, (nrays, rain.sum()))
    for name, data in [("reflectivity", z), ("cross_correlation_ratio", rho),
                       ("differential_phase", phi)]:
        r.add_field(name, {"data": np.ma.masked_invalid(data)}, replace_existing=True)
    return r, rain


def test_gatefilter_excludes_clear_air():
    r, rain = _radar()
    gf = N._kdp_gatefilter(r)
    assert gf.gate_excluded[:, ~rain].all()          # all noise gates removed
    assert (~gf.gate_excluded[:, rain]).mean() > 0.9  # rain kept


def test_filtered_kdp_recovers_rain_core():
    r, rain = _radar(true_kdp=1.0)
    kd = N._maesaka_kdp(r)["data"]
    core = rain.copy()
    core[np.where(rain)[0][:8]] = False               # skip edge gates
    core[np.where(rain)[0][-8:]] = False
    med = float(np.median(np.asarray(kd)[:, core]))
    assert 0.6 < med < 1.4, med                        # ~1 deg/km, not ~0
    assert np.all(np.asarray(kd) >= 0) and np.all(np.asarray(kd) <= N._KDP_CLIP[1])
