"""Rainshaft: drop-by-drop sub-beam evaporation, gates, and the rate-correction wrapper."""
from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from stormscape import rainshaft as rs


def _prof(rh, t0=20.0, lapse=0.0):
    z = np.arange(0, 6000, 50.0)
    return pd.DataFrame(dict(z_m=z, t_c=t0 - lapse * z, rh=rh, p_hpa=850 * np.exp(-z / 8000)))


def test_dsd_reproduces_reflectivity():
    n, dm = rs.dsd(45.0, 1.5)
    z_lin = np.sum(n * rs.DB ** 6 * rs.DD)
    assert 10 * np.log10(z_lin) == pytest.approx(45.0, abs=1e-6)
    assert 1.0 < dm < 3.0


def test_larger_zdr_means_larger_drops():
    assert rs.dm_from_zdr(0.5) < rs.dm_from_zdr(1.5) < rs.dm_from_zdr(2.5)


def test_saturated_air_loses_nothing():
    f = rs.survive(45, 1.5, _prof(1.0), 0, 1500)[2]
    assert f == pytest.approx(1.0, abs=1e-9)


def test_drier_air_loses_more():
    f_dry = rs.survive(45, 1.5, _prof(0.3), 0, 1500)[2]
    f_moist = rs.survive(45, 1.5, _prof(0.7), 0, 1500)[2]
    assert f_dry < f_moist < 1.0


def test_drop_size_not_reflectivity_sets_survival():
    """Same Z, bigger drops survive; same ZDR, Z barely matters."""
    small = rs.survive(45, 0.5, _prof(0.5), 0, 1500)[2]
    big = rs.survive(45, 2.5, _prof(0.5), 0, 1500)[2]
    assert big > small + 0.2
    a = rs.survive(40, 1.5, _prof(0.5), 0, 1500)[2]
    b = rs.survive(50, 1.5, _prof(0.5), 0, 1500)[2]
    assert abs(a - b) < 0.02


def test_deeper_fall_loses_more():
    assert rs.survive(45, 1.0, _prof(0.4), 0, 2500)[2] < rs.survive(45, 1.0, _prof(0.4), 0, 800)[2]


def test_downdraft_shortens_evaporation():
    still = rs.survive(45, 1.0, _prof(0.4), 0, 2000)[2]
    down = rs.survive(45, 1.0, _prof(0.4), 0, 2000, w=3.0)[2]
    assert down > still


def test_beam_at_or_below_ground_is_identity():
    assert rs.survive(45, 1.0, _prof(0.2), 1500, 1500)[2] == 1.0


def test_freezing_level_and_cloud_base():
    p = _prof(0.5, t0=20.0, lapse=0.008)                    # 0 C at 2500 m
    assert rs.freezing_level(p) == pytest.approx(2500, abs=1)
    p.loc[p.z_m >= 1200, "rh"] = 0.95
    assert rs.cloud_base(p, 0) == pytest.approx(1200)
    assert np.isnan(rs.cloud_base(_prof(0.5), 0))


def test_gate_saturates_above_cloud_base():
    p = _prof(0.4, lapse=0.006)
    p.loc[p.z_m >= 1000, "rh"] = 0.95
    gp, ok = rs.gated_profile(p, 0, 2000)
    assert ok and (gp.loc[gp.z_m >= 1000, "rh"] == 1.0).all()
    # evaporation now only below 1000 m -> more survives than the bare model
    assert rs.survival(45, 1.0, p, 0, 2000, gate=True) > rs.survival(45, 1.0, p, 0, 2000)


def test_gate_skips_ice_beams():
    p = _prof(0.3, lapse=0.008)                              # 0 C at 2500 m
    assert rs.survival(45, 0.3, p, 0, 3200, gate=True) == 1.0  # 700 m above 0 C
    assert rs.survival(45, 0.3, p, 0, 2900, gate=True) < 1.0            # 400 m above: still applied


def test_survival_handles_missing_inputs():
    assert rs.survival(np.nan, 1.0, _prof(0.3), 0, 2000) == 1.0
    assert rs.survival(2.0, 1.0, _prof(0.3), 0, 2000) == 1.0
    assert 0 < rs.survival(45, np.nan, _prof(0.3), 0, 2000) < 1


def test_correct_rates_matches_scalar_and_caches():
    p = _prof(0.4)
    rates = np.array([10.0, 20.0, 0.0, 30.0])
    z = np.array([40.0, 45.0, np.nan, 45.0])
    zdr = np.array([1.0, 1.5, np.nan, 1.5])
    out = rs.correct_rates(rates, z, zdr, p, 0.0, 1500.0)
    assert out[2] == 0.0
    assert out[1] / 20.0 == pytest.approx(out[3] / 30.0)
    assert out[0] == pytest.approx(10.0 * rs.survival(40, 1.0, p, 0, 1500))


def test_profile_missing_columns_raises():
    with pytest.raises(ValueError):
        rs.survive(45, 1.0, pd.DataFrame(dict(z_m=[0, 1000], rh=[0.5, 0.5])), 0, 900)
