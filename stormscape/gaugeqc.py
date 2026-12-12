"""Rain-gauge QC and error bars, before a gauge is used to judge the radar.

A radar-vs-gauge comparison treats the gauge as truth. In the Pine Nut / Stallion pilot
(Jack Jacquet, 2026) two of the Stallion 2026 gauges that drove the radar's poor score
were broken: Cold Springs (DNCSP) reported zeros every 10 min through the storm and
caught 0.11x its neighbours over five summers; Reno Stead (KRTS) read zero under 9 mm of
radar while a gauge 4 km away caught 7 mm. NV061 (Pine Nut) went haywire in June 2023
(~8 m in ten days). None of this is visible from one storm. This module checks each gauge
against **its own warm-season history and its neighbours**, gives a verdict, and puts an
**error bar** on what it recorded.

Radar decides, neighbours advise
--------------------------------
Professional gauge QC (MRMS: Qi et al. 2016, Martinaitis et al. 2021/2023; NWS RFCs:
Kondragunta & Shrestha 2006; GHCN-D: Durre et al. 2010; USCRN; Oklahoma Mesonet) never
deletes a convective high because nearby gauges were dry: convective rain is patchy, so
radar (or lightning) is the referee, rate caps sit near 300 mm/h, and doubtful values are
flagged rather than removed. Here too: pass ``radar`` (hourly radar QPE at the gauge, e.g.
MRMS RadarOnly) to :func:`qc_gauge` and the radar decides the burst, false-precip, false-zero
and season checks. Without it, neighbour evidence alone only ever gives **CAUTION**, except
the season check (a gauge that misses most neighbour-wet days all season is dead) and the
300 mm/h cap. A batch audit on KRGX (4 summers, 60-odd gauges) showed the neighbour-only
storm-zero rule removed gauges that radar said really stayed dry in 25-34 % of cases, and
the old "> 25 mm and 8x the neighbours" day rule sat below Reno's 100-yr one-hour depth.

Checks (:func:`qc_gauge`; days run 12Z-12Z so an afternoon storm stays on one day)
--------------------------------------------------------------------------------
* cadence, coverage -- median minutes between precip reports; share of reports present
* tip_mm            -- most common non-zero increment (bucket / reporting resolution)
* rate cap          -- a storm report > 300 mm/h over <= 10 min (USCRN / Synoptic level):
                       EXCLUDE unless radar >= 25 mm that hour (then CAUTION)
* bursts            -- 150-300 mm/h over <= 10 min: kept if radar >= 10 mm that hour or the
                       next; EXCLUDE if radar saw < 10 mm; CAUTION with no radar
* spikes            -- the same > 150 mm/h reports over the whole history (CAUTION), less
                       those the radar backs
* false precip      -- storm >= 5 mm with radar < 0.5 mm, or above the MRMS outlier envelope
                       G > 6.4 R^0.725 + 1 (radar only)
* dry_miss          -- share of neighbour-wet days (median of >= 2 reporting neighbours
                       >= 2 mm) on which the gauge got < 0.25 mm, compared with the same rate
                       for the neighbours themselves (convective rain is patchy)
* catch             -- gauge total / neighbour-median total over neighbour-wet days, per
                       season (drift and partial blockage show here)
* radar season      -- catch vs radar on radar-wet days (>= 2 mm), relative to the
                       network's own gauge/radar ratio (``radar_scale``; radars often read
                       high), and share of those days the gauge stayed dry. Bad = relative
                       catch < 0.25 (MRMS temporal-QC BAD), or dry on >= 70 % unless the
                       relative catch is >= 0.5 and the neighbours see no problem
* implausible days  -- > 25 mm and > 8x the wettest of >= 2 reporting neighbours, less days
                       the radar backs (>= 10 mm): CAUTION only
* storm coverage    -- share of reports present during the rain
* storm zero        -- < 0.25 mm under radar >= 5 mm: EXCLUDE if radar >= 10 mm or a gauge
                       within 10 km got >= 3 mm, else CAUTION. Neighbours wet but no radar:
                       CAUTION

Snow (``frozen_days``)
----------------------
An unheated tipping bucket catches little snow as it falls and then reports the melt as
"rain" on later, often dry, days; MRMS sets gauge/radar pairs at wet-bulb <= 0 C aside as
"frozen". Pass the 12Z-12Z days on which precipitation at the gauge may be frozen (e.g. HRRR
wet-bulb or freezing level within ~300 m of the gauge, or MRMS PrecipFlag): those days and
the :data:`MELT_DAYS` after them are dropped from every season and day check (target and
neighbours), and a storm on them can only get CAUTION from the radar and neighbour checks.
Needed once history runs outside summer; in Jun-Sep KRGX trials it touched 3 of 3,735
gauge-storms.

Season verdict: radar and neighbour season checks both bad (or only one could run) ->
EXCLUDE; one bad, the other fine -> CAUTION.

Verdicts: **EXCLUDE** (dead or broken in this storm's season), **CAUTION** (history issues
worth a look), **OK**, **UNVERIFIED** (no history: Synoptic tokens without CWOP / ASOS /
COOP access can score these stations in a storm but not pull their history).
:func:`storm_zero_check` adds the storm check from a scored storm table, so it also
covers UNVERIFIED gauges.

Error bars (:func:`error_bounds`)
---------------------------------
The range of the *true* value given what the gauge recorded. Gauges almost always read
low, so the bar is lopsided (about -2 % to +15-80 % for i15):

* reporting interval (i15 only) -- a gauge that reports every k minutes can split the
  peak 15 min across two reports. Empirical, from 5-min Pine Nut gauges degraded to
  coarser reporting at every phase (:data:`CADENCE_RATIO`, recorded / true i15):
  10 min 0.92 (p10 0.83), 15 min 0.96 (0.69), 20 min 0.76 (0.55), 30 min 0.56 (0.42),
  60 min 0.32 (0.25). A 5-min gauge gets the 10-from-5 spread as a stand-in.
* tipping-bucket loss at high rate -- 0..10 % per 100 mm/h, capped 15 %
* wind under-catch -- 0..1.5 % per m/s, capped 20 %; 0..8 % with no wind
* splash -- +/- 2 %
* quantum -- one tip (i15: x 4 per hour)

These magnitudes are assumptions to refine against the literature. In the pilot the radar
fell inside the bar for only 18-33 % of pairs: gauge error does not explain most
radar-gauge mismatch, but it does decide threshold calls near the bar.
"""
from __future__ import annotations

import math
from datetime import datetime
from typing import Dict, Iterable, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from .gauges import INT_VAR, TS_URL, _token, _utc, get_rainfall, synoptic_get

#: recorded / true peak-i15 for a gauge reporting every k minutes: (p10, p50).
#: From 5-min gauges degraded to coarser reporting at all phases (Pine Nut pilot);
#: 5 min uses the 10-from-5 spread as a stand-in for 1-min-from-5.
CADENCE_RATIO = pd.DataFrame(
    {"p10": [1.0, 0.831, 0.831, 0.687, 0.554, 0.417, 0.249],
     "p50": [1.0, 0.917, 0.917, 0.964, 0.758, 0.556, 0.321]},
    index=pd.Index([1, 5, 10, 15, 20, 30, 60], name="interval_min"))

DEFAULT_TIP_MM = 0.254
WET_NBR_MM, DRY_MM = 2.0, 0.25
#: rate cap and burst threshold (mm/h over <= 10 min), radar that backs each (mm in the hour)
CAP_MMPH, BURST_MMPH, CAP_RADAR_MM, BURST_RADAR_MM = 300.0, 150.0, 25.0, 10.0
#: radar-wet day (mm), minimum radar-wet days, relative catch / dry share that mark a bad season
RADAR_WET_MM, RADAR_MIN_DAYS, RADAR_BAD_CATCH, RADAR_BAD_MISS = 2.0, 5, 0.25, 0.7
NEAR_KM = 10.0
#: days after a frozen day on which melt can still reach the bucket
MELT_DAYS = 3


def _hav_km(lat1, lon1, lat2, lon2) -> float:
    p = math.pi / 180
    a = (math.sin((lat2 - lat1) * p / 2) ** 2
         + math.cos(lat1 * p) * math.cos(lat2 * p) * math.sin((lon2 - lon1) * p / 2) ** 2)
    return 12742 * math.asin(math.sqrt(a))


# --------------------------------------------------------------------------- #
# error bars
# --------------------------------------------------------------------------- #
def cadence_ratio(interval_min: float) -> Tuple[float, float]:
    """(p10, p50) recorded/true i15 for a reporting interval; NaN beyond 60 min."""
    k = float(interval_min)
    if not np.isfinite(k) or k > 60:
        return float("nan"), float("nan")
    c = CADENCE_RATIO
    return (float(np.interp(k, c.index, c.p10)), float(np.interp(k, c.index, c.p50)))


def error_bounds(obs: float, kind: str = "i15", cadence_min: float = 5.0,
                 tip_mm: float = DEFAULT_TIP_MM, wind_ms: float = float("nan"),
                 ) -> Tuple[float, float, float]:
    """(low, central, high) range of the true value given a recorded ``obs``.

    ``kind`` is ``"i15"`` (mm/h) or ``"total"`` (mm). i15 from a gauge reporting
    coarser than hourly returns NaNs (an hourly "i15" is an hourly rate).
    Low = obs x 0.98 - quantum (gauges rarely over-catch); high = obs x cadence x bucket
    x wind x 1.02 + quantum at the top of each range; central at the middle.
    """
    if not np.isfinite(obs):
        return (float("nan"),) * 3
    tip = tip_mm if np.isfinite(tip_mm) and tip_mm > 0 else DEFAULT_TIP_MM
    if kind == "i15":
        p10, p50 = cadence_ratio(cadence_min)
        if not np.isfinite(p10):
            return (float("nan"),) * 3
        c_hi, c_med, q, rate = 1 / p10, 1 / p50, tip * 4, obs
    elif kind == "total":
        c_hi = c_med = 1.0
        q, rate = tip, 0.0
    else:
        raise ValueError("kind must be 'i15' or 'total'")
    b_hi = min(0.15, 0.10 * rate / 100)
    w_hi = min(0.20, 0.015 * wind_ms) if np.isfinite(wind_ms) else 0.08
    lo = max(0.0, obs * 0.98 - q)
    hi = obs * c_hi / (1 - b_hi) / (1 - w_hi) * 1.02 + q
    ce = obs * c_med / (1 - b_hi / 2) / (1 - w_hi / 2)
    return float(lo), float(ce), float(hi)


# --------------------------------------------------------------------------- #
# data
# --------------------------------------------------------------------------- #
def find_neighbors(lon: float, lat: float, starttime: datetime, endtime: datetime,
                   radius_km: float = 25.0, k: int = 6, exclude: Optional[str] = None,
                   token: Optional[str] = None) -> pd.DataFrame:
    """Synoptic precip stations within ``radius_km`` of a point that reported in the window.

    Uses a precip *timeseries* radius query (works on tokens without the metadata
    endpoint). Synoptic's ``radius`` is in **miles**; this converts and then keeps only
    stations within ``radius_km``. Default 25 km: Nevada's network is sparse (in the pilot
    26 of 40 scored gauges had < 2 neighbours within 15 km). Returns the nearest ``k``: ``station_id, name, lat,
    lon, dist_km``.
    """
    fmt = "%Y%m%d%H%M"
    params = {"radius": f"{lat},{lon},{radius_km / 1.609344:.3f}", "start": _utc(starttime).strftime(fmt),
              "end": _utc(endtime).strftime(fmt), "vars": "precip_accum", "precip": "1",
              "obtimezone": "UTC", "units": "metric", "token": _token(token)}
    js = synoptic_get("timeseries_precip", TS_URL, params)
    rows = []
    for s in js.get("STATION") or []:
        sid = str(s["STID"]).strip()
        if exclude is not None and sid == str(exclude).strip():
            continue
        la, lo = float(s["LATITUDE"]), float(s["LONGITUDE"])
        rows.append(dict(station_id=sid, name=s.get("NAME"), lat=la, lon=lo,
                         dist_km=_hav_km(lat, lon, la, lo)))
    cols = ["station_id", "name", "lat", "lon", "dist_km"]
    out = pd.DataFrame(rows, columns=cols).sort_values("dist_km")
    return out[out.dist_km <= radius_km].head(k).reset_index(drop=True)


def fetch_history(station_ids: Sequence[str], years: Iterable[int],
                  months: Tuple[int, int] = (6, 9), token: Optional[str] = None,
                  batch: int = 8) -> Dict[str, pd.DataFrame]:
    """Warm-season precip history, one Synoptic call per season per ``batch`` stations.

    Synoptic QC is on but nothing is removed (``qc_remove_data=off``) so the checks see
    the raw record. Stations the token can't read simply come back missing.
    """
    ids = [str(s).strip() for s in station_ids]
    parts: Dict[str, list] = {s: [] for s in ids}
    m0, m1 = months
    for y in years:
        a = datetime(y, m0, 1)
        b = datetime(y + (m1 == 12), (m1 % 12) + 1, 1)
        for i in range(0, len(ids), batch):
            got = get_rainfall(ids[i:i + batch], a, b, token=token, qc_remove_data=False)
            for sid, d in got.items():
                parts.setdefault(str(sid).strip(), []).append(d)
    return {s: pd.concat(p, ignore_index=True) for s, p in parts.items() if p}


def prepare(obs: Optional[pd.DataFrame]) -> Optional[pd.DataFrame]:
    """Synoptic frame -> ``t`` (naive UTC), ``p`` (mm, >= 0), ``day`` (12Z-12Z), ``flagged``."""
    if obs is None or not len(obs) or INT_VAR not in obs or "date_time" not in obs:
        return None
    x = obs.copy()
    x["t"] = pd.to_datetime(x["date_time"], utc=True, format="mixed").dt.tz_localize(None)
    x = x.dropna(subset=[INT_VAR]).drop_duplicates("t").sort_values("t")
    if not len(x):
        return None
    x["p"] = pd.to_numeric(x[INT_VAR], errors="coerce").clip(lower=0)
    x["day"] = (x.t - pd.Timedelta(hours=12)).dt.floor("D")
    qc = [c for c in x.columns if c.startswith("qc_")]
    x["flagged"] = (x[qc].fillna("").astype(str)
                    .apply(lambda r: any(v not in ("", "nan", "[]") for v in r), axis=1)
                    if qc else False)
    return x.reset_index(drop=True)


def cadence_min(x: Optional[pd.DataFrame]) -> float:
    if x is None or len(x) < 3:
        return float("nan")
    return float(x.t.diff().dt.total_seconds().median() / 60)


def daily_totals(x: Optional[pd.DataFrame]) -> pd.Series:
    """12Z-12Z daily totals; days with < 80 % of expected reports are NaN (unknown)."""
    if x is None:
        return pd.Series(dtype=float)
    cad = cadence_min(x)
    d = x.groupby("day").agg(p=("p", "sum"), n=("p", "size"))
    need = 0.8 * 1440 / cad if np.isfinite(cad) and cad > 0 else 1
    d.loc[d.n < need, "p"] = np.nan
    return d.p


def _miss_rate(series: pd.Series, others: pd.DataFrame):
    """(share of others-wet days with series < 0.25 mm, n days, catch ratio)."""
    ok = others.notna().sum(axis=1) >= 2
    med = others[ok].median(axis=1)
    wet = med[med >= WET_NBR_MM].index
    s = series.reindex(wet).dropna()
    if not len(s):
        return float("nan"), 0, float("nan")
    tot = med.reindex(s.index).sum()
    return float((s < DRY_MM).mean()), int(len(s)), (float(s.sum() / tot) if tot > 0 else float("nan"))


def _frozen_set(frozen_days) -> set:
    """Frozen days plus the MELT_DAYS after each, as a set of midnight Timestamps (12Z-12Z days)."""
    if frozen_days is None:
        return set()
    if isinstance(frozen_days, set) and all(isinstance(d, pd.Timestamp) for d in frozen_days):
        return frozen_days
    out = set()
    for d in frozen_days:
        d = pd.Timestamp(d)
        d = (d.tz_convert("UTC").tz_localize(None) if d.tzinfo else d).floor("D")
        out.update(d + pd.Timedelta(days=k) for k in range(MELT_DAYS + 1))
    return out


def _unfrozen(daily: pd.Series, fz: set) -> pd.Series:
    if not fz or not len(daily):
        return daily
    return daily.where(~daily.index.isin(list(fz)))


def mrms_outlier_high(g: float, r: float) -> bool:
    """MRMS hourly gauge-vs-radar envelope (Qi et al. 2016): gauge too high for the radar."""
    return g > 6.4 * max(r, 0.0) ** 0.725 + 1.0


def _radar_hours(radar: Optional[pd.Series]) -> Optional[pd.Series]:
    if radar is None or not len(radar):
        return None
    r = pd.Series(pd.to_numeric(radar, errors="coerce").values,
                  index=pd.DatetimeIndex(pd.to_datetime(radar.index)))
    if r.index.tz is not None:
        r.index = r.index.tz_convert("UTC").tz_localize(None)
    return r.sort_index()


def radar_daily(radar: Optional[pd.Series]) -> pd.Series:
    """12Z-12Z daily totals of an hourly radar series indexed by hour *end*."""
    r = _radar_hours(radar)
    if r is None:
        return pd.Series(dtype=float)
    return r.groupby((r.index - pd.Timedelta(hours=13)).floor("D")).sum(min_count=1)


def radar_catch(history: Optional[pd.DataFrame], radar: Optional[pd.Series],
                frozen_days: Optional[Iterable] = None) -> pd.DataFrame:
    """Per season: gauge/radar catch and share of radar-wet days (>= 2 mm) the gauge was dry.

    ``history``: one gauge's Synoptic frame; ``radar``: hourly radar QPE at the gauge
    (hour-end index, naive or tz-aware UTC). Columns ``year, radar_wet, radar_catch,
    radar_miss``. Use the network median of ``radar_catch`` as ``radar_scale``.
    """
    x = prepare(history) if history is not None and "p" not in history else history
    cols = ["year", "radar_wet", "radar_catch", "radar_miss"]
    if x is None:
        return pd.DataFrame(columns=cols)
    dg = _unfrozen(daily_totals(x), _frozen_set(frozen_days))
    rd = radar_daily(radar).reindex(dg.index)
    out = []
    for y in sorted(set(dg.index.year)):
        g, r = dg[dg.index.year == y], rd[rd.index.year == y]
        wet = r[r >= RADAR_WET_MM].index
        gw = g.reindex(wet).dropna()
        tot = r[gw.index].sum()
        out.append(dict(year=y, radar_wet=len(gw),
                        radar_catch=float(gw.sum() / tot) if tot > 0 else float("nan"),
                        radar_miss=float((gw < DRY_MM).mean()) if len(gw) else float("nan")))
    return pd.DataFrame(out, columns=cols)


# --------------------------------------------------------------------------- #
# QC
# --------------------------------------------------------------------------- #
def qc_gauge(target: str, history: Dict[str, pd.DataFrame], neighbors: pd.DataFrame,
             storm: Tuple, wet_window: Optional[Tuple] = None,
             season: Tuple[int, int] = (6, 9), radar: Optional[pd.Series] = None,
             radar_scale: Optional[float] = None, radar_ok: bool = True,
             frozen_days: Optional[Iterable] = None) -> dict:
    """QC one gauge for one storm.

    ``history``: ``{station_id: Synoptic frame}`` (target and neighbours, e.g. from
    :func:`fetch_history`). ``neighbors``: rows with ``station_id`` and ``dist_km``.
    ``storm``: (start, end) UTC. ``wet_window``: when the rain actually fell (for the
    coverage check; defaults to the storm). ``radar``: hourly radar QPE at the gauge
    (hour-end index, UTC), covering the history; best from a product other than the radar
    being scored, to limit circularity. ``radar_scale``: the network's median gauge/radar
    catch that season (:func:`radar_catch`); without it only the dry-day share is used for
    the radar season check. ``radar_ok=False`` (e.g. beam in snow) skips the radar storm
    checks. ``frozen_days``: 12Z-12Z days when precipitation at the gauge may be snow (see
    the module notes). Returns a flat dict ending in ``verdict`` and ``reasons``.
    """
    g = str(target).strip()
    P = {str(k).strip(): prepare(v) for k, v in history.items()}
    x = P.get(g)
    nb = neighbors.assign(station_id=neighbors.station_id.astype(str).str.strip())
    nb_ids = [n for n in nb.station_id if n != g]
    FZ = _frozen_set(frozen_days)
    DAY = {n: _unfrozen(daily_totals(P.get(n)), FZ) for n in nb_ids}
    M = pd.DataFrame({n: s for n, s in DAY.items() if len(s)})
    cad = cadence_min(x)
    rec = dict(gauge=g, n_neighbors=M.shape[1], cadence_min=cad)
    if x is None:
        rec.update(verdict="UNVERIFIED", reasons="no history available (token or station)")
        return rec
    a, b = (pd.Timestamp(t).tz_localize(None) if pd.Timestamp(t).tzinfo else pd.Timestamp(t)
            for t in storm)
    yr = a.year
    pos = x.p[x.p > 0].round(3)
    rec["tip_mm"] = float(pos.value_counts().index[0]) if len(pos) else float("nan")
    rec["syn_flags"] = int(np.sum(x.flagged))
    dt_min = x.t.diff().dt.total_seconds() / 60
    rate = x.p / dt_min.clip(lower=1) * 60
    sp = x[(rate > 150) & (dt_min <= 10)]
    nmed = M.median(axis=1) if M.shape[1] else pd.Series(dtype=float)
    R = _radar_hours(radar)

    def r_hr(t):                                            # radar in the report's hour or the next
        if R is None:
            return float("nan")
        h = pd.Timestamp(t).ceil("h")
        return float(np.nanmax([R.get(h, np.nan), R.get(h + pd.Timedelta("1h"), np.nan)]))

    keep = [not (np.isfinite(nmed.get(d, np.nan)) and nmed.get(d) >= 5) and not r_hr(t) >= BURST_RADAR_MM
            for d, t in zip(sp.day, sp.t)]
    rec["spikes"] = int(np.sum(keep))
    dg_all = _unfrozen(daily_totals(x), FZ)
    seasons = []
    for y, xs in x.groupby(x.t.dt.year):
        exp = ((pd.Timestamp(y + (season[1] == 12), season[1] % 12 + 1, 1)
                - pd.Timestamp(y, season[0], 1)).total_seconds() / 60 / cad)
        dg = dg_all[dg_all.index.year == y]
        mr, n, cr = (_miss_rate(dg, M[M.index.year == y]) if M.shape[1]
                     else (float("nan"), 0, float("nan")))
        seasons.append(dict(year=y, coverage=len(xs) / exp, season_mm=float(xs.p.sum()),
                            miss_rate=mr, n_nbr_wet=n, catch=cr))
    S = pd.DataFrame(seasons)
    rec["coverage_med"] = float(S.coverage.median()) if len(S) else float("nan")
    rec["years"] = len(S)
    this = S[S.year == yr] if len(S) else S
    if len(this):
        rec.update(season_catch=this.catch.iloc[0], season_miss=this.miss_rate.iloc[0],
                   season_nbr_wet=int(this.n_nbr_wet.iloc[0]), season_mm=this.season_mm.iloc[0])
    if M.shape[1] >= 2:
        ok = M.notna().sum(axis=1) >= 2
        mx = M[ok].max(axis=1).reindex(dg_all.index)
        spur = dg_all[(dg_all > 25) & mx.notna() & (dg_all > 8 * mx.clip(lower=1))]
        if R is not None:
            rday = radar_daily(R).reindex(spur.index)
            spur = spur[~(rday >= BURST_RADAR_MM)]
        rec["spurious_days_season"] = int((spur.index.year == yr).sum())
        rec["spurious_days_all"] = int(len(spur))
    if M.shape[1]:
        mr, n, cr = _miss_rate(dg_all, M)
        rec.update(dry_miss=mr, n_nbr_wet_days=n, catch=cr)
        base = [_miss_rate(M[c], M.drop(columns=c))[0] for c in M.columns
                if M.shape[1] - 1 >= 2]
        rec["nbr_dry_miss_med"] = float(np.nanmedian(base)) if base else float("nan")
    if R is not None:
        rc = radar_catch(x, R, frozen_days=FZ)
        rc = rc[rc.year == yr]
        if len(rc) and rc.radar_wet.iloc[0] >= RADAR_MIN_DAYS:
            c, m = float(rc.radar_catch.iloc[0]), float(rc.radar_miss.iloc[0])
            rel = c / radar_scale if radar_scale and np.isfinite(radar_scale) else float("nan")
            rec.update(radar_wet_days=int(rc.radar_wet.iloc[0]), radar_catch=c, radar_rel_catch=rel,
                       radar_miss=m, radar_bad=bool(rel < RADAR_BAD_CATCH or (m >= RADAR_BAD_MISS and not rel >= 0.5)))
    xw = x[(x.t >= a) & (x.t <= b)]
    rec["storm_mm"] = float(xw.p.sum())
    rec["storm_frozen"] = bool(FZ) and any(d in FZ for d in pd.date_range((a - pd.Timedelta(hours=12)).floor("D"),
                                                                       (b - pd.Timedelta(hours=12)).floor("D")))
    if R is not None and radar_ok and not rec["storm_frozen"]:
        rec["storm_radar_mm"] = float(R[(R.index > a) & (R.index <= b.ceil("h"))].sum())
    dtw = xw.t.diff().dt.total_seconds() / 60
    rw = xw.p / dtw.clip(lower=1) * 60
    caps, bursts = [], []
    for i in rw[(rw > BURST_MMPH) & (dtw <= 10)].index:
        rr = r_hr(xw.t[i]) if radar_ok and not rec["storm_frozen"] else float("nan")
        if rw[i] > CAP_MMPH:
            caps.append((float(rw[i]), rr))
        elif not rr >= BURST_RADAR_MM:
            bursts.append((float(rw[i]), rr))
    rec["storm_caps"], rec["storm_bursts"] = caps, bursts
    wa, wb = wet_window if wet_window is not None else (a, b)
    wa, wb = pd.Timestamp(wa), pd.Timestamp(wb)
    xc = x[(x.t >= wa) & (x.t <= wb)]
    rec["storm_cov"] = (min(1.0, len(xc) / ((wb - wa).total_seconds() / 60 / cad))
                        if np.isfinite(cad) else float("nan"))
    nbt = {}
    for n in nb_ids:
        xn = P.get(n)
        if xn is None:
            continue
        w = xn[(xn.t >= a) & (xn.t <= b)]
        if len(w) >= 0.8 * (b - a).total_seconds() / 60 / max(cadence_min(xn), 1):
            nbt[n] = float(w.p.sum())
    rec["storm_nbr_med_mm"] = float(np.median(list(nbt.values()))) if nbt else float("nan")
    if nbt:
        dist = nb.set_index("station_id").dist_km
        near = min(nbt, key=lambda k: dist[k])
        rec.update(nearest_nbr=near, nearest_km=float(dist[near]), nearest_mm=nbt[near])
        rec["wet_within_10km"] = any(dist[k] <= NEAR_KM and v >= 3 for k, v in nbt.items())
    rec["verdict"], rec["reasons"] = _verdict(rec, yr)
    return rec


def _verdict(rec: dict, yr: int) -> Tuple[str, str]:
    ex, ca = [], []
    cov = rec.get("storm_cov", np.nan)
    if np.isfinite(cov) and cov < 0.5:
        ex.append(f"{cov:.0%} of reports present during the rain")
    elif np.isfinite(cov) and cov < 0.8:
        ca.append(f"{cov:.0%} of reports present during the rain")
    radar = "storm_radar_mm" in rec
    if rec.get("storm_frozen"):
        ca.append("snow possible at the gauge (undercatch / delayed melt expected)")
    for rt, rr in rec.get("storm_caps", []):
        (ca if rr >= CAP_RADAR_MM or rec.get("storm_frozen") else ex).append(
            f"report at {rt:.0f} mm/h (> {CAP_MMPH:.0f})" + (f", radar {rr:.1f} mm that hour" if np.isfinite(rr) else ""))
    for rt, rr in rec.get("storm_bursts", []):
        (ex if radar and not rec.get("storm_frozen") else ca).append(f"burst {rt:.0f} mm/h" + (f" with radar {rr:.1f} mm that hour" if radar
                                                                else " (no radar to check)"))
    G, Rs = rec.get("storm_mm", np.nan), rec.get("storm_radar_mm", np.nan)
    near = rec.get("wet_within_10km", False)
    nb_wet = np.nanmax([rec.get("storm_nbr_med_mm", 0) or 0, rec.get("nearest_mm", 0) or 0])
    if radar and np.isfinite(Rs):
        if G >= 5 and (Rs < 0.5 or mrms_outlier_high(G, Rs)):
            ex.append(f"gauge {G:.1f} mm vs radar {Rs:.1f} mm (false precip / outlier high)")
        if G < DRY_MM and Rs >= 5:
            (ex if (near or Rs >= BURST_RADAR_MM) else ca).append(
                f"zero under {Rs:.1f} mm radar" + (" with a gauge within 10 km >= 3 mm" if near else ""))
        elif G < DRY_MM and nb_wet >= 3:
            ca.append(f"zero while neighbours got {nb_wet:.1f} mm but radar {Rs:.1f} mm")
    elif G < DRY_MM and nb_wet >= 3:
        ca.append(f"zero in storm while neighbours got {rec.get('storm_nbr_med_mm', np.nan):.1f} mm "
                  f"(nearest {rec.get('nearest_mm', np.nan):.1f} mm at {rec.get('nearest_km', np.nan):.1f} km)")
    sc, sm = rec.get("season_catch", np.nan), rec.get("season_miss", np.nan)
    nbad = (bool(sc < 0.3 or sm >= 0.6) if np.isfinite(sc) and rec.get("season_nbr_wet", 0) >= 3 else None)
    rbad = rec.get("radar_bad")
    if rbad is False and nbad and rec.get("radar_miss", 0) >= RADAR_BAD_MISS:
        rbad = True                                         # dry on most radar-wet days and neighbours agree
    nmsg = f"catch {sc:.2f}x neighbours, missed {sm:.0%} of neighbour-wet days"
    rmsg = (f"catch {rec.get('radar_rel_catch', np.nan):.2f}x the network's vs radar, dry on "
            f"{rec.get('radar_miss', np.nan):.0%} of {rec.get('radar_wet_days', 0)} radar-wet days")
    if rbad and nbad is not False:
        ex.append(f"{yr} season: {rmsg}" + (f"; {nmsg}" if nbad else ""))
    elif nbad and rbad is None:
        ex.append(f"{yr} season: {nmsg}")
    elif rbad or nbad:
        ca.append(f"{yr} season low vs " + (f"radar ({rmsg})" if rbad else f"neighbours ({nmsg})"))
    if rec.get("spurious_days_season", 0):
        ca.append(f"{rec['spurious_days_season']} implausible days in {yr}")
    dm, bm = rec.get("dry_miss", np.nan), rec.get("nbr_dry_miss_med", np.nan)
    if np.isfinite(dm) and rec.get("n_nbr_wet_days", 0) >= 5 and np.isfinite(bm) and dm >= bm + 0.15:
        ca.append(f"misses {dm:.0%} of neighbour-wet days (neighbours {bm:.0%})")
    cr = rec.get("catch", np.nan)
    if np.isfinite(cr) and rec.get("n_nbr_wet_days", 0) >= 5 and (cr < 0.5 or cr > 2):
        ca.append(f"long-run catch {cr:.2f}x neighbours")
    if rec.get("spikes"):
        ca.append(f"{rec['spikes']} isolated high-rate reports")
    if rec.get("syn_flags"):
        ca.append(f"{rec['syn_flags']} Synoptic QC flags")
    cm = rec.get("coverage_med", np.nan)
    if np.isfinite(cm) and cm < 0.7:
        ca.append(f"season coverage {cm:.0%}")
    if np.isfinite(rec.get("cadence_min", np.nan)) and rec["cadence_min"] >= 60:
        ca.append(f"reports every {rec['cadence_min']:.0f} min (no usable i15)")
    return ("EXCLUDE" if ex else ("CAUTION" if ca else "OK")), "; ".join(ex + ca)


def wet_window(history: Dict[str, pd.DataFrame], storm: Tuple, pad_min: int = 30):
    """First to last non-zero report across ``history`` inside the storm, padded."""
    a, b = (pd.Timestamp(t) for t in storm)
    ts = []
    for v in history.values():
        x = prepare(v)
        if x is not None:
            ts += list(x.t[(x.t >= a) & (x.t <= b) & (x.p > 0)])
    if not ts:
        return a, b
    pad = pd.Timedelta(minutes=pad_min)
    return min(ts) - pad, max(ts) + pad


def storm_zero_check(table: pd.DataFrame, radius_km: float = NEAR_KM, radar_min: float = 5.0,
                     nbr_min: float = 3.0, gauge_col: str = "gauge_total",
                     radar_col: str = "radar_total", radar_alone: float = 10.0) -> pd.DataFrame:
    """Flag gauges that read zero under radar rain while a nearby gauge caught rain, or under
    ``radar_alone`` mm of radar on its own.

    ``table``: one row per gauge in a scored storm, with ``station_id``, ``lat``, ``lon``
    and the gauge / radar storm totals. Works for gauges with no history. Returns the
    table with ``storm_zero`` (bool) and ``storm_zero_reason``.
    """
    t = table.reset_index(drop=True).copy()
    flag, why = [False] * len(t), [""] * len(t)
    for i, r in t.iterrows():
        if not (r[gauge_col] < DRY_MM and r[radar_col] >= radar_min):
            continue
        d = t.apply(lambda o: _hav_km(r.lat, r.lon, o.lat, o.lon), axis=1)
        nb = t[(d > 0) & (d <= radius_km) & (t[gauge_col] >= nbr_min)]
        if len(nb):
            j = d[nb.index].idxmin()
            flag[i] = True
            why[i] = (f"zero in storm under {r[radar_col]:.1f} mm radar while {t.station_id[j]} "
                      f"({d[j]:.1f} km) got {t[gauge_col][j]:.1f} mm")
        elif r[radar_col] >= radar_alone:
            flag[i] = True
            why[i] = f"zero in storm under {r[radar_col]:.1f} mm radar"
    t["storm_zero"], t["storm_zero_reason"] = flag, why
    return t
