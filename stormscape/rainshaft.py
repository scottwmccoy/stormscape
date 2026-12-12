"""Rainshaft: drop-by-drop evaporation between the radar beam and the ground.

Companion to :mod:`stormscape.subbeam`. ``subbeam`` evaporates the rain *rate* as one
bulk quantity (dR/dz = -a(1-RH)R^b, one layer-mean RH). The rainshaft evaporates each
*drop size* separately through a layered temperature / humidity / pressure profile, and
takes the drop sizes from the radar itself (ZDR). Nothing is fitted to gauges.

Why drop size matters: at the same reflectivity, a cell of big drops (high ZDR) keeps
most of its rain and a cell of small drops (low ZDR) can lose most of it. A bulk rate
model cannot see that. In the Pine Nut pilot (KRGX ~100 km, beam ~2 km above the gauges,
dry sub-cloud layer, 58 storm-gauge pairs 2021-2025; QC-passed gauges, radar on the gauge's
report clock, offset ratio (R+5)/(G+5)) peak-i15 typical miss was 1.94 raw, 1.70 subbeam,
1.46 rainshaft on the same HRRR humidity; false rain (radar >= 10 mm/h, gauge < 5) 19% /
16% / 2%. On two unseen storms the two models were about even: Stallion 2026 (6 gauges
after dropping two broken ones) totals 1.33 raw, 1.18 subbeam, 1.21 rainshaft; in the
moist, far-range Sep 2023 storm neither beat raw radar (totals 1.42 / 1.50 / 1.54).

Model
-----
At the beam the drop-size distribution is a normalised gamma (Testud / Bringi form)::

    N(D) = Nw f(mu) (D/Dm)^mu exp(-(4+mu) D/Dm)

with D0 from ZDR (Brandes et al. 2004), Dm = D0 (4+mu)/(3.67+mu), and Nw from Z (the
D^6 moment). Each size falls at its terminal speed (Brandes et al. 2002, air-density
corrected by (rho0/rho)^0.4) and evaporates (Rogers & Yau ch. 7; ventilation after
Pruppacher & Klett)::

    r dr/dt = xi (RH - 1) f_v      ->      d(r^2)/dz = 2 xi (RH - 1) f_v / v

stepped ``dz`` (25 m) at a time down the profile. Drop flux is conserved along each size's
path, so the ground rate is sum(v_beam N_beam D_ground^3) and :func:`survive` returns the
survival fraction R_ground / R_beam. Ignored: breakup, coalescence, and the column's own
moistening and cooling.

**Convention.** Use the survival fraction, not the model's absolute beam rate: multiply
the beam rate StormScape already retrieves (R(Z,ZDR) / Z-R, ``nexrad``) by it. The DSD's
own rate is inflated where ZDR is ice-like (low ZDR at high Z) and must not be used.

Gates (:func:`gated_profile`)
-----------------------------
Evaporation is only allowed where drops can actually lose water:

* **below cloud base** -- the lowest profile level with RH >= ``cloud_rh`` (0.90) is taken
  as cloud base and everything above it is set saturated (no evaporation inside cloud);
* **not for ice beams** -- if the beam is more than ``fz_margin`` (500 m) above the 0 C
  level, the beam is sampling ice and the rainshaft is not applied (survival 1).

Off by default (``gate=False``): the pilot's headline scores are ungated and the gate is
not yet adopted. With it: Pine Nut unchanged (1.46); Sep 2023 storm totals bias
0.76 -> 0.86, miss 1.54 -> 1.47. A plain "beam above 0 C" gate hurt Pine Nut
(2.26 vs 1.92 on the first, ratio-based score).

Profiles
--------
Any DataFrame with ``z_m`` (MSL), ``t_c``, ``rh`` (0..1), ``p_hpa`` works:
:func:`profile_from_sounding` (radiosonde, via :func:`stormscape.subbeam.fetch_sounding`)
or :func:`hrrr_profile` (HRRR F00 pressure levels at a point, hourly; needs the optional
``herbie-data`` package, which the stormscape env does not include). In the pilot HRRR
beat the twice-daily Reno sounding: storms moisten their own column within the hour.
"""
from __future__ import annotations

from typing import Optional, Tuple

import numpy as np
import pandas as pd
from scipy.special import gamma as _gamma

L_V, R_V, R_D, RHO_W = 2.5e6, 461.5, 287.0, 1000.0
DB = np.arange(0.05, 8.0001, 0.05)                 # drop-diameter bin centres (mm)
DD = 0.05

#: defaults: gamma shape, vertical step (m), DSD reflectivity ceiling (dBZ, as nexrad's cap)
MU, DZ, ZCAP = 3.0, 25.0, 53.0
#: gate defaults: RH that marks cloud base; how far above 0 C the beam may sit (m)
CLOUD_RH, FZ_MARGIN = 0.90, 500.0


def _es(tc):
    return 611.2 * np.exp(17.67 * tc / (tc + 243.5))


def vt(dmm):
    """Terminal fall speed (m/s, sea level, still air) for drop diameter in mm (Brandes 2002)."""
    d = np.asarray(dmm, dtype="float64")
    return np.maximum(-0.1021 + 4.932 * d - 0.9551 * d ** 2 + 0.07934 * d ** 3
                      - 0.002362 * d ** 4, 0.0)


def _xi(tc, p):
    t = tc + 273.15
    k = 2.4e-2 * (t / 273.15) ** 0.9
    dv = 2.21e-5 * (t / 273.15) ** 1.94 * (101325.0 / p)
    fk = (L_V / (R_V * t) - 1) * L_V * RHO_W / (k * t)
    fd = RHO_W * R_V * t / (dv * _es(tc))
    return 1.0 / (fk + fd), dv


def _fvent(dmm, v, tc, p):
    t = tc + 273.15
    rho = p / (R_D * t)
    mu = 1.72e-5 * (t / 273.15) ** 0.74
    _, dv = _xi(tc, p)
    re = rho * v * dmm * 1e-3 / mu
    sc = mu / (rho * dv)
    x = sc ** (1 / 3) * np.sqrt(re)
    return np.where(x < 1.4, 1 + 0.108 * x ** 2, 0.78 + 0.308 * x)


def dm_from_zdr(zdr_db: float, mu: float = MU) -> float:
    """Mass-weighted mean diameter Dm (mm) from ZDR (dB), Brandes et al. (2004) D0 relation."""
    zdr = float(np.clip(zdr_db, 0.1, 3.5))
    d0 = 0.717 + 1.479 * zdr - 0.725 * zdr ** 2 + 0.171 * zdr ** 3
    return d0 * (4 + mu) / (3.67 + mu)


def dsd(z_dbz: float, zdr_db: float, mu: float = MU, zcap: float = ZCAP):
    """Normalised-gamma N(D) (m^-3 mm^-1 on :data:`DB`) matching Z (dBZ) and ZDR; returns (N, Dm)."""
    dm = dm_from_zdr(zdr_db, mu)
    fmu = 6 / 4 ** 4 * (4 + mu) ** (mu + 4) / _gamma(mu + 4)
    shape = fmu * (DB / dm) ** mu * np.exp(-(4 + mu) * DB / dm)
    nw = 10 ** (min(z_dbz, zcap) / 10) / np.sum(shape * DB ** 6 * DD)
    return nw * shape, dm


def _rate(n, dmm, v):
    return 6 * np.pi * 1e-4 * np.sum(v * n * dmm ** 3 * DD)


def _clean(prof: pd.DataFrame) -> pd.DataFrame:
    need = ["z_m", "t_c", "rh", "p_hpa"]
    missing = [c for c in need if c not in prof.columns]
    if missing:
        raise ValueError(f"profile needs columns {need}; missing {missing}")
    return prof.dropna(subset=need).sort_values("z_m")


def survive(z_dbz: float, zdr_db: float, prof: pd.DataFrame, z_ground_m: float,
            z_beam_m: float, mu: float = MU, dz: float = DZ, w: float = 0.0,
            zcap: float = ZCAP) -> Tuple[float, float, float, float]:
    """Evaporate the beam DSD down to the ground.

    Returns ``(R_beam, R_ground, survival, Dm)``. ``z_ground_m`` / ``z_beam_m`` are MSL.
    ``w`` (m/s, >= 0) is a downdraft added to every drop's fall speed; it only shortens the
    time spent evaporating. Use ``survival`` (see the module note on the convention).
    """
    p = _clean(prof)
    if z_beam_m <= z_ground_m:
        n, dm = dsd(z_dbz, zdr_db, mu, zcap)
        return np.nan, np.nan, 1.0, dm
    zz = np.arange(z_beam_m - dz / 2, z_ground_m, -dz)
    tc = np.interp(zz, p.z_m, p.t_c)
    rh = np.clip(np.interp(zz, p.z_m, p.rh), 0, 1)
    pp = np.exp(np.interp(zz, p.z_m, np.log(p.p_hpa * 100)))
    n, dm = dsd(z_dbz, zdr_db, mu, zcap)
    rho_b = (np.exp(np.interp(z_beam_m, p.z_m, np.log(p.p_hpa * 100)))
             / (R_D * (np.interp(z_beam_m, p.z_m, p.t_c) + 273.15)))
    vb = vt(DB) * (1.2 / rho_b) ** 0.4
    rb = _rate(n, DB, vb)
    r2 = (DB * 5e-4) ** 2                                       # radius^2 (m^2)
    for t, h, pa in zip(tc, rh, pp):
        dmm = np.sqrt(np.maximum(r2, 0)) * 2e3
        rho = pa / (R_D * (t + 273.15))
        v = np.maximum(vt(dmm) * (1.2 / rho) ** 0.4, 1e-3)
        x, _ = _xi(t, pa)
        r2 = np.maximum(r2 + 2 * x * (h - 1) * _fvent(dmm, v, t, pa) / (v + w) * dz, 0)
    dg = np.sqrt(r2) * 2e3
    rg = 6 * np.pi * 1e-4 * np.sum(vb * n * dg ** 3 * DD)
    return rb, rg, (rg / rb if rb > 0 else np.nan), dm


# --------------------------------------------------------------------------- #
# gates
# --------------------------------------------------------------------------- #
def freezing_level(prof: pd.DataFrame) -> float:
    """Height (m MSL) of the lowest 0 C crossing, linear between levels; NaN if none."""
    p = _clean(prof)
    t, z = p.t_c.to_numpy(), p.z_m.to_numpy()
    k = np.where((t[:-1] > 0) & (t[1:] <= 0))[0]
    if not len(k):
        return float("nan")
    i = k[0]
    return float(z[i] + (z[i + 1] - z[i]) * t[i] / (t[i] - t[i + 1]))


def cloud_base(prof: pd.DataFrame, z_ground_m: float, rh_min: float = CLOUD_RH) -> float:
    """Lowest profile level at or above the ground with RH >= ``rh_min`` (m MSL); NaN if none."""
    p = _clean(prof)
    q = p[(p.z_m >= z_ground_m) & (p.rh >= rh_min)]
    return float(q.z_m.iloc[0]) if len(q) else float("nan")


def gated_profile(prof: pd.DataFrame, z_ground_m: float, z_beam_m: float,
                  cloud_rh: Optional[float] = CLOUD_RH,
                  fz_margin: Optional[float] = FZ_MARGIN):
    """Apply the cloud-base and ice-beam gates.

    Returns ``(profile, apply)``: the profile with RH set to 1 at and above cloud base, and
    ``apply=False`` when the beam sits more than ``fz_margin`` above the 0 C level (ice
    beam: leave the rate alone). Pass ``None`` to switch a gate off.
    """
    p = _clean(prof).copy()
    if fz_margin is not None:
        fz = freezing_level(p)
        if np.isfinite(fz) and z_beam_m > fz + fz_margin:
            return p, False
    if cloud_rh is not None:
        cb = cloud_base(p, z_ground_m, cloud_rh)
        if np.isfinite(cb):
            p.loc[p.z_m >= cb, "rh"] = 1.0
    return p, True


def survival(z_dbz: float, zdr_db: float, prof: pd.DataFrame, z_ground_m: float,
             z_beam_m: float, gate: bool = False, **kw) -> float:
    """Survival fraction (0..1); ``gate=True`` applies the cloud-base / ice-beam gates.

    NaN Z or Z < 5 dBZ returns 1 (nothing to correct); NaN ZDR uses 0.5 dB.
    """
    if not np.isfinite(z_dbz) or z_dbz < 5:
        return 1.0
    zdr = zdr_db if np.isfinite(zdr_db) else 0.5
    p, ok = (gated_profile(prof, z_ground_m, z_beam_m) if gate else (prof, True))
    if not ok:
        return 1.0
    f = survive(z_dbz, zdr, p, z_ground_m, z_beam_m, **kw)[2]
    return float(np.clip(f, 0.0, 1.0)) if np.isfinite(f) else 1.0


def correct_rates(rate_mmph, z_dbz, zdr_db, prof: pd.DataFrame, z_ground_m: float,
                  z_beam_m, gate: bool = False, **kw) -> np.ndarray:
    """Ground rate per scan = StormScape beam rate x rainshaft survival.

    ``rate_mmph``, ``z_dbz``, ``zdr_db`` are per-scan arrays at one point; ``z_beam_m`` a
    scalar or per-scan array (m MSL). Survival is cached on (Z 0.5 dB, ZDR 0.1 dB, beam
    50 m), which keeps a storm's worth of scans to a few hundred model calls.
    """
    r = np.asarray(rate_mmph, dtype="float64")
    z = np.broadcast_to(np.asarray(z_dbz, dtype="float64"), r.shape)
    d = np.broadcast_to(np.asarray(zdr_db, dtype="float64"), r.shape)
    zb = np.broadcast_to(np.asarray(z_beam_m, dtype="float64"), r.shape)
    cache, out = {}, np.empty_like(r)
    for i in range(r.size):
        key = (round(z.flat[i] * 2) / 2 if np.isfinite(z.flat[i]) else np.nan,
               round(d.flat[i] * 10) / 10 if np.isfinite(d.flat[i]) else np.nan,
               round(zb.flat[i] / 50) * 50)
        if key not in cache:
            cache[key] = survival(key[0], key[1], prof, z_ground_m, key[2], gate=gate, **kw)
        out.flat[i] = r.flat[i] * cache[key]
    return out


# --------------------------------------------------------------------------- #
# profiles
# --------------------------------------------------------------------------- #
def profile_from_sounding(station: str = "REV", when=None) -> pd.DataFrame:
    """Radiosonde profile (IEM RAOB, via :func:`stormscape.subbeam.fetch_sounding`). Network."""
    from .subbeam import fetch_sounding
    s = fetch_sounding(station, when)
    return s[["z_m", "t_c", "rh", "p_hpa"]].copy()


def hrrr_profile(lon: float, lat: float, when, save_dir: Optional[str] = None) -> pd.DataFrame:
    """HRRR F00 profile (500-975 hPa: HGT, TMP, RH) at the grid point nearest (lon, lat).

    ``when`` is rounded to the nearest hour (UTC). Network. Needs the optional
    ``herbie-data`` (+ cfgrib/eccodes) package, which is not in the stormscape env; in the
    pilot it ran in a separate conda env. HRRR archive starts mid-2014. Returned columns:
    ``z_m, t_c, rh, p_hpa``, plus ``terrain_m`` (model surface height) as an attribute.
    """
    try:
        from herbie import Herbie
    except ImportError as e:                                    # pragma: no cover
        raise ImportError("hrrr_profile needs herbie-data (conda-forge: herbie-data cfgrib "
                          "eccodes); it is not part of the stormscape env") from e
    t = pd.Timestamp(when).round("h")
    kw = dict(model="hrrr", product="prs", fxx=0, verbose=False)
    if save_dir:
        kw["save_dir"] = save_dir
    H = Herbie(t.strftime("%Y-%m-%d %H:%M"), **kw)
    ds = H.xarray(r":(?:TMP|RH|HGT):(?:[5-9][0-9]{2}) mb:", remove_grib=True)
    sf = H.xarray(r":HGT:surface:", remove_grib=True)
    if isinstance(ds, list):
        ds = [d for d in ds if "isobaricInhPa" in d.dims][0]
    if isinstance(sf, list):
        sf = sf[0]
    la = ds.latitude.values
    lo = np.where(ds.longitude.values > 180, ds.longitude.values - 360, ds.longitude.values)
    j, i = np.unravel_index(np.argmin((la - lat) ** 2
                                      + ((lo - lon) * np.cos(np.deg2rad(lat))) ** 2), la.shape)
    out = pd.DataFrame({"p_hpa": ds.isobaricInhPa.values.astype(float),
                        "z_m": ds.gh.values[:, j, i].astype(float),
                        "t_c": ds.t.values[:, j, i].astype(float) - 273.15,
                        "rh": ds.r.values[:, j, i].astype(float) / 100.0}).sort_values("z_m")
    var = "orog" if "orog" in sf else list(sf.data_vars)[0]
    out.attrs["terrain_m"] = float(sf[var].values[j, i])
    out.attrs["valid"] = str(t)
    return out.reset_index(drop=True)
