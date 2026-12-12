"""Gauge QC verdicts, the storm-zero check, error bars, and the fairer radar-vs-gauge scores."""
from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from stormscape import compare as C
from stormscape import gaugeqc as Q
from stormscape.gauges import INT_VAR

YEARS = (2024, 2025)
STORM = ("2025-08-10 18:00", "2025-08-11 02:00")


def _record(scale=1.0, seed=0, dead_years=(), cadence=10):
    """Warm-season 10-min record: a 20 mm storm (2 h) on the 10th of each month."""
    rng = np.random.default_rng(seed)
    out = []
    for y in YEARS:
        t = pd.date_range(f"{y}-06-01", f"{y}-09-30 23:50", freq=f"{cadence}min")
        p = np.zeros(len(t))
        for mo in (6, 7, 8, 9):
            i = np.searchsorted(t, pd.Timestamp(f"{y}-{mo:02d}-10 20:00"))
            n = 120 // cadence
            p[i:i + n] = 20.0 / n * (1 + 0.1 * rng.standard_normal(n))
        if y in dead_years:
            p[:] = 0.0
        out.append(pd.DataFrame({"date_time": t.strftime("%Y-%m-%dT%H:%M:%SZ"),
                                 INT_VAR: np.clip(p * scale, 0, None)}))
    return pd.concat(out, ignore_index=True)


@pytest.fixture(scope="module")
def network():
    hist = {f"N{i}": _record(seed=i) for i in range(4)}
    hist["GOOD"] = _record(seed=9)
    hist["DEAD"] = _record(dead_years=(2025,))
    nb = pd.DataFrame(dict(station_id=[f"N{i}" for i in range(4)], dist_km=[2.0, 4.0, 6.0, 8.0]))
    return hist, nb


def test_healthy_gauge_is_ok(network):
    hist, nb = network
    r = Q.qc_gauge("GOOD", hist, nb, STORM)
    assert r["verdict"] == "OK", r["reasons"]
    assert r["cadence_min"] == pytest.approx(10)
    assert 0.8 < r["catch"] < 1.25


def test_dead_gauge_is_excluded(network):
    hist, nb = network
    r = Q.qc_gauge("DEAD", hist, nb, STORM)
    assert r["verdict"] == "EXCLUDE"
    assert "zero in storm" in r["reasons"] and "season" in r["reasons"]


def test_no_history_is_unverified(network):
    hist, nb = network
    assert Q.qc_gauge("NOPE", hist, nb, STORM)["verdict"] == "UNVERIFIED"


def test_storm_zero_check_flags_only_gauges_with_wet_neighbours():
    t = pd.DataFrame(dict(station_id=["A", "B", "C", "D"],
                          lat=[39.5, 39.51, 39.9, 39.502], lon=[-119.8, -119.8, -119.8, -119.8],
                          gauge_total=[0.0, 8.0, 0.0, 0.0], radar_total=[9.0, 9.0, 9.0, 1.0]))
    out = Q.storm_zero_check(t)
    assert out.storm_zero.tolist() == [True, False, False, False]
    assert "B" in out.storm_zero_reason[0]


def test_error_bounds_are_lopsided_and_grow_with_interval():
    lo, ce, hi = Q.error_bounds(20.0, "i15", cadence_min=5)
    assert lo < 20.0 < ce < hi
    assert (hi - 20) > 3 * (20 - lo)                       # gauges read low
    hi15 = Q.error_bounds(20.0, "i15", cadence_min=15)[2]
    hi20 = Q.error_bounds(20.0, "i15", cadence_min=20)[2]
    assert hi < hi15 < hi20
    assert np.isnan(Q.error_bounds(20.0, "i15", cadence_min=60.5)[0])
    tlo, tce, thi = Q.error_bounds(10.0, "total", cadence_min=60)
    assert tlo < 10 < thi and thi < hi15                   # totals: no cadence term


def test_radar_on_gauge_clock_smooths_a_burst():
    t = pd.date_range("2025-08-10 20:00", periods=120, freq="1min")
    r = pd.Series(0.0, index=t)
    r.iloc[50:58] = 60.0                                   # 8 mm in 8 min
    reps = t[::15]
    out = C.radar_on_gauge_clock(r, reps)
    assert out["total_mm"] == pytest.approx(8.0)
    assert out["clock_i15"] < out["native_i15"]
    same = C.radar_on_gauge_clock(r, t)                    # 1-min "gauge" = native
    assert same["clock_i15"] == pytest.approx(same["native_i15"])


def test_report_times_recovered_from_interpolated_cumulative():
    t = pd.date_range("2025-08-10 20:00", periods=61, freq="1min")
    knots = t[::10]
    vals = np.array([0, 0, 1, 4, 4, 6, 6], dtype=float)
    cum = pd.Series(np.interp(t.asi8, knots.asi8, vals), index=t)
    got = C.report_times_from_cumulative(cum)
    assert set(got) <= set(knots) and len(got) >= 3


def test_skill_scores_offset_ratio_tames_small_values():
    s = C.skill_scores([2.0, 30.0], [1.0, 30.0])
    assert s["ratio_miss"] > s["offset_miss"]
    assert s["offset_bias"] == pytest.approx(2 ** np.median([np.log2(7 / 6), 0]))


def test_skill_scores_contingency_and_auc():
    R = np.array([25, 15, 5, 12, 1])
    G = np.array([30, 5, 22, 15, 0])
    s = C.skill_scores(R, G, thresholds=(10,))
    assert (s["t10_hit"], s["t10_miss"], s["t10_fa"], s["t10_cn"]) == (2, 1, 1, 1)
    assert s["t10_CSI"] == pytest.approx(0.5)
    assert C.roc_auc([1, 2, 3, 4], [0, 0, 1, 1]) == 1.0
    assert C.roc_auc([1, 2, 3, 4], [1, 1, 0, 0]) == 0.0


def test_calibration_by_radar_sees_no_bias_in_an_unbiased_noisy_radar():
    rng = np.random.default_rng(1)
    truth = rng.lognormal(2.0, 0.8, 4000)
    radar = truth * rng.lognormal(0, 0.6, truth.size) / np.exp(0.18)   # median-unbiased
    gauge = truth
    cal = C.calibration_by_radar(radar, gauge, bins=(0, 5, 10, 20, np.inf))
    # by gauge class the top bin would look low; by radar class it doesn't collapse
    top_by_gauge = np.median(radar[gauge >= 20] / gauge[gauge >= 20])
    assert top_by_gauge < 0.8
    assert cal.gauge_over_radar.iloc[-1] < 1.2


# --------------------------------------------------------------------------- radar decides
def _radar_for(hist, sid, scale=2.0, kill=()):
    """Hourly 'radar' at a gauge: its own hourly totals x scale (radars here read ~2x)."""
    x = Q.prepare(hist[sid])
    h = x.set_index("t").p.resample("1h", label="right", closed="right").sum() * scale
    for a, b in kill:
        h[a:b] = 0.0
    return h


def _burst(rec, at="2025-08-10 21:00", mm=40.0):
    """Put one 40 mm / 10 min report (240 mm/h) into a record."""
    d = rec.copy()
    i = d.index[d.date_time == pd.Timestamp(at).strftime("%Y-%m-%dT%H:%M:%SZ")][0]
    d.loc[i, INT_VAR] = mm
    return d


def test_isolated_burst_kept_when_radar_backs_it(network):
    hist, nb = network
    h = dict(hist, CELL=_burst(_record(seed=5)))
    dry = {k: v.assign(**{INT_VAR: 0.0}) for k, v in hist.items() if k.startswith("N")}
    h.update(dry)                                          # neighbours dry all summer
    r = Q.qc_gauge("CELL", h, nb, STORM, radar=_radar_for(h, "CELL"), radar_scale=2.0)
    assert r["verdict"] != "EXCLUDE", r["reasons"]
    assert not r["storm_bursts"] and not r["storm_caps"]


def test_burst_without_radar_echo_is_excluded(network):
    hist, nb = network
    h = dict(hist, CELL=_burst(_record(seed=5)))
    rad = _radar_for(h, "CELL", kill=[("2025-08-10 20:00", "2025-08-11 00:00")])
    r = Q.qc_gauge("CELL", h, nb, STORM, radar=rad, radar_scale=2.0)
    assert r["verdict"] == "EXCLUDE" and "burst" in r["reasons"]


def test_burst_with_no_radar_is_only_caution(network):
    hist, nb = network
    h = dict(hist, CELL=_burst(_record(seed=5)))
    r = Q.qc_gauge("CELL", h, nb, STORM)
    assert r["verdict"] == "CAUTION" and "no radar" in r["reasons"]


def test_neighbour_zero_without_radar_support_is_caution(network):
    hist, nb = network
    rec = _record(seed=7)
    t = pd.to_datetime(rec.date_time).dt.tz_localize(None)
    rec.loc[(t >= "2025-08-10 18:00") & (t <= "2025-08-11 02:00"), INT_VAR] = 0.0
    h = dict(hist, MISS=rec)                               # missed this storm, fine otherwise
    rad = _radar_for(h, "MISS")                            # radar agrees: dry here
    r = Q.qc_gauge("MISS", h, nb, STORM, radar=rad, radar_scale=2.0)
    assert r["verdict"] == "CAUTION", r["reasons"]
    r0 = Q.qc_gauge("MISS", h, nb, STORM)                  # no radar: neighbours alone can't exclude
    assert r0["verdict"] == "CAUTION", r0["reasons"]


def test_dead_gauge_excluded_by_radar_season(network, monkeypatch):
    monkeypatch.setattr(Q, "RADAR_MIN_DAYS", 3)            # the fixture has 4 storms a season
    hist, nb = network
    rad = _radar_for(hist, "GOOD")                         # radar wet where the dead gauge sits
    r = Q.qc_gauge("DEAD", hist, nb, STORM, radar=rad, radar_scale=2.0)
    assert r["verdict"] == "EXCLUDE" and "radar-wet days" in r["reasons"]
    assert r["radar_bad"]


def test_storm_zero_check_radar_alone():
    t = pd.DataFrame(dict(station_id=["A", "B"], lat=[39.5, 40.5], lon=[-119.8, -119.8],
                          gauge_total=[0.0, 0.0], radar_total=[12.0, 7.0]))
    assert Q.storm_zero_check(t).storm_zero.tolist() == [True, False]


def test_frozen_storm_never_excluded_and_frozen_days_leave_season_checks(network):
    hist, nb = network
    rec = _record(seed=7)
    t = pd.to_datetime(rec.date_time).dt.tz_localize(None)
    rec.loc[(t >= "2025-08-10 18:00") & (t <= "2025-08-11 02:00"), INT_VAR] = 0.0
    h = dict(hist, SNOW=rec)                                # bucket full of snow this storm
    rad = _radar_for(h, "GOOD")                            # radar saw the storm
    r = Q.qc_gauge("SNOW", h, nb, STORM, radar=rad, radar_scale=2.0, frozen_days=["2025-08-10"])
    assert r["storm_frozen"] and r["verdict"] == "CAUTION" and "snow" in r["reasons"], r["reasons"]
    r0 = Q.qc_gauge("SNOW", h, nb, STORM, radar=rad, radar_scale=2.0)
    assert r0["verdict"] == "EXCLUDE"                      # without the snow hint: zero under radar
    dg = Q._unfrozen(Q.daily_totals(Q.prepare(h["GOOD"])), Q._frozen_set(["2025-08-10"]))
    assert dg[pd.Timestamp("2025-08-10"):pd.Timestamp("2025-08-13")].isna().all()
    assert dg[pd.Timestamp("2025-08-14"):pd.Timestamp("2025-08-20")].notna().all()
