"""Climate: temperature from latitude and height, rainfall from wind meeting mountains.

Rainfall uses the linear model of orographic precipitation (Smith and Barstad, 2004): air forced up a
slope condenses, the rain takes a few minutes to form and fall, and descending air on the far side
dries out. Wet windward slopes and rain shadows come out of it; they are not painted on.
"""

from __future__ import annotations

import numpy as np
from scipy import ndimage as ndi

SECONDS_PER_YEAR = 3.156e7


def settings(cfg: dict) -> dict:
    """The keyword settings for climate() from the whole config: the `climate` block, with the `climate_proposal`
    block's own `climate` settings laid over it when `climate_proposal.enabled` is true (PROPOSAL, off by default:
    studies/climate/README.md). Try it with VANDIR_SET="climate_proposal.enabled=true"."""
    out = dict(cfg.get("climate") or {})
    prop = cfg.get("climate_proposal") or {}
    if prop.get("enabled"):
        out.update(prop.get("climate") or {})
    return out


def orographic(h: np.ndarray, dx: float, wind_from_deg: float, speed: float = 15.0, tau: float = 1100.0,
               hw: float = 2500.0, nm: float = 0.005, cw: float = 0.0065) -> np.ndarray:
    """Rain rate added (or removed) by terrain, in kg per m2 per second, for wind from a compass bearing."""
    ny, nx = h.shape
    to = np.deg2rad(wind_from_deg + 180.0)
    u, v = speed * np.sin(to), -speed * np.cos(to)                  # eastward, southward (rows run south)
    k = 2 * np.pi * np.fft.fftfreq(nx, dx)[None, :]
    l = 2 * np.pi * np.fft.fftfreq(ny, dx)[:, None]
    sigma = u * k + v * l
    sig = np.where(np.abs(sigma) < 1e-12, 1e-12, sigma)
    m2 = (nm ** 2 - sig ** 2) / sig ** 2 * (k ** 2 + l ** 2)
    m = np.where(m2 >= 0, np.sign(sig) * np.sqrt(np.abs(m2)), 1j * np.sqrt(np.abs(m2)))
    hh = np.fft.fft2(np.maximum(h, 0.0))
    p = cw * 1j * sig * hh / ((1 - 1j * m * hw) * (1 + 1j * sig * tau) * (1 + 1j * sig * tau))
    return np.real(np.fft.ifft2(p))


def downwind(s: np.ndarray, dx: float, wind_from_deg: float, length: float) -> np.ndarray:
    """The average of s over the stretch of air upwind of each place, fading over `length` metres."""
    ny, nx = s.shape
    kx, ky = 2 * np.pi * np.fft.fftfreq(nx, dx), 2 * np.pi * np.fft.fftfreq(ny, dx)
    az = np.deg2rad(wind_from_deg)
    ux, uy = -np.sin(az), np.cos(az)                                   # the way the air travels; rows run south
    return np.real(np.fft.ifft2(np.fft.fft2(s) / (1 + 1j * length * (kx[None, :] * ux + ky[:, None] * uy))))


def sea_level_temperature(lat: np.ndarray) -> np.ndarray:
    """Annual mean at sea level, deg C: a mild, maritime gradient."""
    return 27.0 - 0.48 * (lat - 15.0)


def sea_level_temperature_table(lat: np.ndarray, table) -> np.ndarray:
    """Annual mean at sea level, deg C, read from a table of [latitude, deg C] (PROPOSAL, studies/climate/README.md).

    The table follows real windward coasts on the warm side of an ocean, where a drift keeps winters mild:
    Funchal 19.6 C at 32.6 N, Ponta Delgada 17.6 C at 37.8 N, A Coruna 14.8 C at 43.4 N, Brest 11.7 C at 48.4 N,
    Valentia 10.9 C at 51.9 N, Stornoway 8.3 C at 58.2 N, Bergen about 8 C at 60.4 N.
    """
    a = np.asarray(table, np.float64)
    return np.interp(lat, a[:, 0], a[:, 1]).astype(np.float32)


def world_noise_km(xk: np.ndarray, zk: np.ndarray, scale_km: float, seed: int, octaves: int = 2) -> np.ndarray:
    """Smooth noise of about unit spread, softly bounded at +-2, at world positions in km, the same in any run or region
    (PROPOSAL)."""
    out = np.zeros(np.broadcast(xk, zk).shape, np.float32)
    amp, tot = 1.0, 0.0
    for o in range(octaves):
        wl = scale_km / 2 ** o
        lat = np.random.default_rng(seed * 101 + o).standard_normal((128, 128)).astype(np.float32)
        zz, xx = np.broadcast_arrays(np.mod(zk / wl, 128), np.mod(xk / wl, 128))
        out += amp * ndi.map_coordinates(lat, [zz, xx], order=3, mode="grid-wrap")
        tot += amp * amp
        amp *= 0.5
    out = out / np.sqrt(tot) / 0.875                                   # unit spread over a wide area (measured over 6,000 km square)
    return (2.0 * np.tanh(out / 2.0)).astype(np.float32)               # bounded softly at two spreads


def mass_elevation(hc: np.ndarray, dxc: float, c_per_km: float, radius_km: float) -> np.ndarray:
    """Extra warmth (deg C) of air over and among big mountain masses, on the grid it is given (PROPOSAL).

    A massif heats the air above it like a raised hot plate, so at a given height the interior of a big range is
    warmer than the free air over the lowlands: the mass-elevation effect (Quervain 1904; Han et al. 2012). The
    inner Alps hold their treeline at 2,100 to 2,300 m against 1,800 to 1,900 m on the outer ranges, the Pyrenees'
    and Sierra Nevada's interiors likewise. Modelled as `c_per_km` deg C per km of the mean ground height (sea as 0)
    within about `radius_km` of world (the map is about 1/4.2 of real length, so 10 km here is about 40 km of real
    country).
    """
    m = ndi.gaussian_filter(np.maximum(hc, 0.0), radius_km * 1000.0 / dxc, mode="constant", cval=0.0)
    return (c_per_km * m / 1000.0).astype(np.float32)


def cw_saturated(t_c: np.ndarray, lapse_k_km: float = 6.5, p_hpa: float = 1000.0) -> np.ndarray:
    """Smith and Barstad's uplift sensitivity C_w = rho_s * Gamma_m / gamma, kg/m3, for saturated air at t_c deg C.

    rho_s is the saturation vapour density (Magnus formula), Gamma_m the moist-adiabatic lapse rate, gamma the
    environment's lapse rate. Warm air holds far more water: C_w is 0.0065 at 6 C (the value the westerlies use),
    0.011 at 20 C and 0.015 at 28 C, so the same lift wrings about twice as much rain out of air over a 28 C sea
    as over a 15 C one. Gamma_m falls as the air warms, which takes a little off that.
    """
    t = np.asarray(t_c, np.float64)
    es = 6.112 * np.exp(17.67 * t / (t + 243.5))                       # hPa
    tk = t + 273.15
    rho = es * 100.0 / (461.5 * tk)
    r = 0.622 * es / (p_hpa - es)
    gm = 9.81 * (1 + 2.5e6 * r / (287.0 * tk)) / (1004.0 + 2.5e6 ** 2 * r * 0.622 / (287.0 * tk ** 2))   # K per m
    return rho * gm / (lapse_k_km / 1000.0)


def coldest_month_sea(lat: np.ndarray, half_swing_10n: float = 0.5, swing_per_deg: float = 0.1) -> np.ndarray:
    """The coldest month's sea-surface temperature, deg C: the annual mean less half the seasonal swing.

    The swing grows poleward, as on Earth's open oceans: about 1.5 C either way at Hawaii (21 N), 3 C at Kure (28 N).
    """
    return sea_level_temperature(lat) - (half_swing_10n + swing_per_deg * (np.asarray(lat) - 10.0))


def climate(h: np.ndarray, dx: float, lat: np.ndarray, coarse: int = 512, storm_share: float = 0.3,
            shadow_km: float = 50.0, shadow_m: float = 0.45, floor_share: float = 0.38, regions: np.ndarray | None = None,
            pad_km: float = 0.0, trade_tau_tropics_s: float | None = None, open_sea_rain_22n_m: float | None = None,
            trade_moisture_from_sea: bool = False, origin: tuple | None = None, sea_temp_table=None,
            mass_elev_c_per_km: float = 0.0, mass_elev_km: float = 10.0, belt_wobble_deg: float = 0.0,
            belt_wobble_km: float = 45.0, inland_dry_share: float = 0.0, inland_km: float = 25.0,
            floor_rise_per_km: float = 0.0, floor_ref_m: float = 0.0, floor_smooth_km: float = 3.0, cold_seas=None):
    """Rainfall (m/yr), temperature (deg C) and runoff (m/yr) over a height raster.

    North of about 37 N the wind is from the north-west; south of about 29 N it is the trade wind from the
    east-north-east; between them it is a blend, and the background rain is lowest.

    `trade_tau_tropics_s` shortens the time rain takes to form in the trade-wind belt south of 29 N: shallow
    trade cumulus rains out within minutes, so a small high island gets its rain on its own windward slopes and
    summit, not in the sea behind it (Smith et al. 2009, the Dominica experiment).

    `open_sea_rain_22n_m` is the rain over open sea at 22 N and south (only latitudes south of 27 N feel it).

    `trade_moisture_from_sea` gives the trade wind the water its own sea lets it hold. The trade-wind layer is
    fed by the sea it blows over, so its uplift sensitivity C_w is that of saturated air at the sea-level
    temperature of each latitude (`cw_saturated`): about 0.013 at 20 N in this model, twice the fixed 0.0065,
    which is the value for air at about 6 C. The westerlies keep the fixed value: the rain of a mid-latitude
    storm comes from its warm sector, air brought from further south, not from the cold sea under the land,
    and the northern lands' rain was set against real figures with it.

    The rain model treats the raster as repeating in every direction. `pad_km` surrounds it with that much
    open sea first, which a small region needs so that its own lee does not wrap round on to its windward side.

    The climate fixes proposed in studies/climate/README.md (all off by default, which gives exactly the old
    climate; PROPOSAL until Nick confirms them):

    - `sea_temp_table`: annual sea-level temperature by latitude from a table of real warm-drift coasts
      (`sea_level_temperature_table`) instead of the straight 0.48 C per degree line, which runs 1 to 2.5 C cold
      north of 30 N. Coral (sim/reef.py) still reads the old sea temperature.
    - `mass_elev_c_per_km`, `mass_elev_km`: warmer air over big mountain masses (`mass_elevation`).
    - `belt_wobble_deg`, `belt_wobble_km`: the rain belts (westerlies, calm belt, trades) wander about their latitude
      by this much, over this length of world, so no belt edge is an east-west line. Real belt edges bend by
      several degrees over a thousand km. Needs `origin` (x0, z0 of the raster in world metres) so every run and
      region sees the same wander.
    - `inland_dry_share`, `inland_km`: air loses water as it crosses land, so the background rain falls by up to
      this share where little sea lies upwind (fading over `inland_km` of world): rain lines follow the coasts.
    - `floor_rise_per_km`, `floor_ref_m`, `floor_smooth_km`: the driest a lee can get rises with the ground's
      height (showers and storms from other quarters favour high ground: Zaragoza 0.32 m at 200 m, Valladolid
      0.43 m at 700 m, Soria 0.57 m at 1,060 m; Yakima 0.21 m at 330 m, Spokane 0.42 m at 720 m). `floor_share`
      then holds up to `floor_ref_m` of smoothed ground; the floor is never lower than before.
    - `cold_seas`: tongues of cold ocean water that cool the air over and near them (`cold_sea_cooling`). PROPOSAL,
      absent from the config unless a proposal writes it (studies/layout/cold_island): absent, nothing changes.
    """
    temp_fix = sea_temp_table is not None or mass_elev_c_per_km != 0.0 or bool(cold_seas)
    rain_fix = belt_wobble_deg > 0 or inland_dry_share > 0 or floor_rise_per_km != 0.0
    fix = dict(sea_temp_table=sea_temp_table, mass_elev_c_per_km=mass_elev_c_per_km, mass_elev_km=mass_elev_km,
               belt_wobble_deg=belt_wobble_deg, belt_wobble_km=belt_wobble_km, inland_dry_share=inland_dry_share,
               inland_km=inland_km, floor_rise_per_km=floor_rise_per_km, floor_ref_m=floor_ref_m, floor_smooth_km=floor_smooth_km)
    if cold_seas:
        fix["cold_seas"] = cold_seas
    if pad_km > 0 and (temp_fix or rain_fix):
        n = int(round(pad_km * 1000.0 / dx))
        hp = np.pad(np.maximum(h, 0.0), n, mode="constant")
        rp = None if regions is None else np.pad(regions, n, mode="constant", constant_values=255)
        o = None if origin is None else (origin[0] - n * dx, origin[1] - n * dx)
        out = climate(hp, dx, np.pad(lat, n, mode="edge"), coarse, storm_share, shadow_km, shadow_m, floor_share, rp,
                      trade_tau_tropics_s=trade_tau_tropics_s, open_sea_rain_22n_m=open_sea_rain_22n_m,
                      trade_moisture_from_sea=trade_moisture_from_sea, origin=o, **fix)
        p, t, _ = (a[n:-n, n:-n] for a in out)
        pet = np.maximum(0.25, 0.058 * t + 0.20)
        return p.astype(np.float32), t.astype(np.float32), (p * np.exp(-pet / np.maximum(p, 1e-3))).astype(np.float32)
    if pad_km > 0:
        n = int(round(pad_km * 1000.0 / dx))
        hp = np.pad(np.maximum(h, 0.0), n, mode="constant")
        rp = None if regions is None else np.pad(regions, n, mode="constant", constant_values=255)
        out = climate(hp, dx, np.pad(lat, n, mode="edge"), coarse, storm_share, shadow_km, shadow_m, floor_share, rp,
                      trade_tau_tropics_s=trade_tau_tropics_s, open_sea_rain_22n_m=open_sea_rain_22n_m,
                      trade_moisture_from_sea=trade_moisture_from_sea)
        p, _, _ = (a[n:-n, n:-n] for a in out)
        t = sea_level_temperature(lat) - 6.0 * np.maximum(h, 0.0) / 1000.0
        pet = np.maximum(0.25, 0.058 * t + 0.20)
        return p.astype(np.float32), t.astype(np.float32), (p * np.exp(-pet / np.maximum(p, 1e-3))).astype(np.float32)
    f = max(1, int(round(coarse / dx)))
    hc = ndi.zoom(np.maximum(h, 0.0), 1.0 / f, order=1) if f > 1 else np.maximum(h, 0.0)
    latc = ndi.zoom(lat, 1.0 / f, order=1) if f > 1 else lat
    hc = ndi.gaussian_filter(hc, 1.0)
    latb = latc                                                        # the latitude the rain belts answer to
    if belt_wobble_deg > 0:
        latb = latc + belt_wobble_deg * _coarse_noise(h.shape, hc.shape, dx, origin, belt_wobble_km, 7)
    west = orographic(hc, dx * f, 315.0) * SECONDS_PER_YEAR / 1000.0 * storm_share
    trade = orographic(hc, dx * f, 65.0, speed=9.0) * SECONDS_PER_YEAR / 1000.0 * storm_share
    if trade_tau_tropics_s and latb.min() < 29.0:
        tw = np.clip((29.0 - latb) / 4.0, 0, 1)
        trade = trade * (1 - tw) + orographic(hc, dx * f, 65.0, speed=9.0, tau=trade_tau_tropics_s) * SECONDS_PER_YEAR / 1000.0 * storm_share * tw
    moist = cw_saturated(sea_level_temperature(latc)) / 0.0065 if trade_moisture_from_sea else 1.0
    trade = trade * moist                                              # more water in the air: more rain from the same lift
    w = np.clip((latb - 29.0) / 8.0, 0, 1)
    bg = np.interp(latb, [22, 27, 32, 38, 46, 61], [open_sea_rain_22n_m or 1.7, 1.25, 0.55, 0.75, 1.25, 1.5])
    if inland_dry_share > 0:                                           # air crossing land rains out: drier inland
        sea = (hc < 1.0).astype(np.float64)
        su = w * downwind(sea, dx * f, 315.0, inland_km * 1000.0) + (1 - w) * downwind(sea, dx * f, 65.0, inland_km * 1000.0)
        bg = bg * (1.0 - inland_dry_share * (1.0 - np.clip(su, 0, 1)))
    floor = floor_share * bg
    if floor_rise_per_km != 0.0:                                       # high ground catches showers even in a lee
        hs = ndi.gaussian_filter(hc, floor_smooth_km * 1000.0 / (dx * f))
        floor = floor * np.clip(1.0 + floor_rise_per_km * (hs - floor_ref_m) / 1000.0, 1.0, 3.0)   # never below the old floor
    # air that has rained on a range arrives drier: the shadow lasts tens of km downwind
    # (filtered twice, so the drying builds up behind the crest and not on the windward slope itself)
    # (the shadow is the share of the air's water already rained out: warm air carries more, so the same share is
    # more rain, and the trade term's rain is counted against the water its air held: divided by `moist`)
    lag = lambda r, az: downwind(downwind(np.maximum(r, 0), dx * f, az, shadow_km * 500), dx * f, az, shadow_km * 500)
    if regions is None:
        spent = w * lag(west, 315.0) + (1 - w) * lag(trade / moist, 65.0)
    else:                                                              # the sea re-wets the air, so a shadow stays on the land that cast it
        rc = regions[::f, ::f][: hc.shape[0], : hc.shape[1]] if f > 1 else regions
        rc = np.pad(rc, ((0, hc.shape[0] - rc.shape[0]), (0, hc.shape[1] - rc.shape[1])), mode="edge")
        spent = np.zeros_like(hc)
        for i in np.unique(rc[rc != 255]):
            m = rc == i
            spent[m] = (w * lag(west * m, 315.0) + (1 - w) * lag(trade / moist * m, 65.0))[m]
    p = np.maximum((bg + w * west + (1 - w) * trade) * np.exp(-np.maximum(spent, 0) / shadow_m), floor)
    p = ndi.gaussian_filter(p, 0.7)
    if f > 1:
        p = ndi.zoom(p, (h.shape[0] / p.shape[0], h.shape[1] / p.shape[1]), order=1)
    if temp_fix:
        t = surface_temperature(h, dx, lat, sea_temp_table, mass_elev_c_per_km, mass_elev_km, hc=hc, f=f,
                                cold_seas=cold_seas, origin=origin)
    else:
        t = sea_level_temperature(lat) - 6.0 * np.maximum(h, 0.0) / 1000.0
    pet = np.maximum(0.25, 0.058 * t + 0.20)                           # what the air could evaporate, m/yr
    runoff = p * np.exp(-pet / np.maximum(p, 1e-3))
    return p.astype(np.float32), t.astype(np.float32), runoff.astype(np.float32)


def surface_temperature(h, dx, lat, sea_temp_table=None, mass_elev_c_per_km=0.0, mass_elev_km=10.0, hc=None, f=1,
                        cold_seas=None, origin=None):
    """Annual mean air temperature at the ground, deg C: sea level by latitude, 6 C colder per km of height, plus the
    mass-elevation warmth, less any cold-sea cooling. With no table, no mass effect and no cold sea this is exactly the
    old rule. (PROPOSAL)"""
    base = sea_level_temperature(lat) if sea_temp_table is None else sea_level_temperature_table(lat, sea_temp_table)
    t = base - 6.0 * np.maximum(h, 0.0) / 1000.0
    if mass_elev_c_per_km:
        if hc is None:
            f = max(1, int(round(512.0 / dx)))
            hc = ndi.zoom(np.maximum(h, 0.0), 1.0 / f, order=1) if f > 1 else np.maximum(h, 0.0)
        me = mass_elevation(hc, dx * f, mass_elev_c_per_km, mass_elev_km)
        if f > 1:
            me = ndi.zoom(me, (h.shape[0] / me.shape[0], h.shape[1] / me.shape[1]), order=1)
        t = t + me
    if cold_seas:
        t = t - cold_sea_cooling(h.shape, dx, origin, cold_seas)
    return t.astype(np.float32)


def cold_sea_cooling(shape, dx, origin, tongues) -> np.ndarray:
    """How much colder (deg C) the air is over and near tongues of cold ocean water (PROPOSAL, studies/layout/cold_island).

    Each tongue is a dict: `path_km` (a line in world km, x east, y south), `cool_c` (the cooling over its core),
    `core_km` (the full cooling within this distance of the line) and `fade_km` (falling smoothly to nothing over this
    much further). Where tongues overlap the stronger cooling counts. Real ocean fronts change by 3 to 4 C over 50 to
    100 km of real sea (the Iceland-Faroe front, the Barents polar front): on this map, drawn at 1:4.2, 12 to 24 km.
    The cooling is the same at every height: the island's air mass is set by its sea.
    """
    x0, z0 = origin if origin is not None else (0.0, 0.0)
    ny, nx = shape
    xk = ((x0 + dx * (np.arange(nx) + 0.5)) / 1000.0)[None, :]
    zk = ((z0 + dx * (np.arange(ny) + 0.5)) / 1000.0)[:, None]
    out = np.zeros(shape, np.float64)
    for tg in tongues:
        P = np.asarray(tg["path_km"], np.float64)
        dist = np.full(shape, np.inf)
        for (ax, az), (bx, bz) in zip(P[:-1], P[1:]) if len(P) > 1 else [(P[0], P[0])]:
            vx, vz = bx - ax, bz - az
            t = np.clip(((xk - ax) * vx + (zk - az) * vz) / max(vx * vx + vz * vz, 1e-12), 0, 1)
            dist = np.minimum(dist, np.hypot(xk - ax - t * vx, zk - az - t * vz))
        u = np.clip((dist - tg["core_km"]) / max(tg["fade_km"], 1e-6), 0, 1)
        out = np.maximum(out, tg["cool_c"] * (1 - u * u * (3 - 2 * u)))
    return out.astype(np.float32)


def _coarse_noise(fine_shape, coarse_shape, dx, origin, scale_km, seed):
    """world_noise_km at the cells of a grid made by ndi.zoom(fine, 1/f): its corners sit on the fine grid's corner
    cells. `origin` is the fine grid's (x0, z0) in world metres; without it the grid is taken to start at 0, 0."""
    x0, z0 = origin if origin is not None else (0.0, 0.0)
    ny, nx = fine_shape
    my, mx = coarse_shape
    r = np.linspace(0, ny - 1, my) if my > 1 else np.zeros(1)
    c = np.linspace(0, nx - 1, mx) if mx > 1 else np.zeros(1)
    zk = (z0 + dx * (r + 0.5)) / 1000.0
    xk = (x0 + dx * (c + 0.5)) / 1000.0
    return world_noise_km(xk[None, :], zk[:, None], scale_km, seed)
