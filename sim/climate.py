"""Climate: temperature from latitude and height, rainfall from wind meeting mountains.

Rainfall uses the linear model of orographic precipitation (Smith and Barstad, 2004): air forced up a
slope condenses, the rain takes a few minutes to form and fall, and descending air on the far side
dries out. Wet windward slopes and rain shadows come out of it; they are not painted on.
"""

from __future__ import annotations

import numpy as np
from scipy import ndimage as ndi

SECONDS_PER_YEAR = 3.156e7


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


def sea_level_temperature(lat: np.ndarray) -> np.ndarray:
    """Annual mean at sea level, deg C: a mild, maritime gradient."""
    return 27.0 - 0.48 * (lat - 15.0)


def climate(h: np.ndarray, dx: float, lat: np.ndarray, coarse: int = 512, storm_share: float = 0.15):
    """Rainfall (m/yr), temperature (deg C) and runoff (m/yr) over a height raster.

    North of about 37 N the wind is from the north-west; south of about 29 N it is the trade wind from the
    east-north-east; between them it is a blend, and the background rain is lowest.
    """
    f = max(1, int(round(coarse / dx)))
    hc = ndi.zoom(np.maximum(h, 0.0), 1.0 / f, order=1) if f > 1 else np.maximum(h, 0.0)
    latc = ndi.zoom(lat, 1.0 / f, order=1) if f > 1 else lat
    hc = ndi.gaussian_filter(hc, 1.0)
    west = orographic(hc, dx * f, 315.0) * SECONDS_PER_YEAR / 1000.0 * storm_share
    trade = orographic(hc, dx * f, 65.0, speed=9.0) * SECONDS_PER_YEAR / 1000.0 * storm_share
    w = np.clip((latc - 29.0) / 8.0, 0, 1)
    bg = np.interp(latc, [22, 27, 32, 38, 46, 61], [1.7, 1.25, 0.55, 0.75, 1.25, 1.5])
    p = np.maximum(bg + w * west + (1 - w) * trade, 0.28 * bg)
    p = ndi.gaussian_filter(p, 0.7)
    if f > 1:
        p = ndi.zoom(p, (h.shape[0] / p.shape[0], h.shape[1] / p.shape[1]), order=1)
    t = sea_level_temperature(lat) - 6.0 * np.maximum(h, 0.0) / 1000.0
    pet = np.maximum(0.25, 0.058 * t + 0.20)                           # what the air could evaporate, m/yr
    runoff = p * np.exp(-pet / np.maximum(p, 1e-3))
    return p.astype(np.float32), t.astype(np.float32), runoff.astype(np.float32)
