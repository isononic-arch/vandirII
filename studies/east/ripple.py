"""The 64 m map's 256 m diagonal ripple: its power in a raster, and a notch filter that takes it out (PROPOSAL, iteration 7).

The whole map carries a strict ripple of 4 cells of 64 m (256 m) along one diagonal, about 100 times the background power
at that wavelength (found on East's dry hills, 19 December). Measured here at 64 m cells: an 8 m raster is block-averaged
to 64 m first."""

from __future__ import annotations

import numpy as np


def ripple_power(h, dx, band=0.04):
    """Ratio of the power within `band` (cycles per 64 m cell) of the two diagonal wave vectors of wavelength 4 cells to the
    median power at the same wavelength in other directions. 1 = no ripple."""
    f = int(round(64 / dx))
    ny, nx = (h.shape[0] // f) * f, (h.shape[1] // f) * f
    a = np.asarray(h[:ny, :nx], np.float64).reshape(ny // f, f, nx // f, f).mean(axis=(1, 3))
    a = a - a.mean()
    n0, n1 = a.shape
    w = np.outer(np.hanning(n0), np.hanning(n1))
    P = np.abs(np.fft.fft2(a * w)) ** 2
    ky = np.fft.fftfreq(n0)[:, None]
    kx = np.fft.fftfreq(n1)[None, :]
    k = np.hypot(kx, ky)
    ring = np.abs(k - 0.25) < band
    diag = ring & ((np.abs(np.abs(kx) - np.abs(ky)) < band))
    return float(P[diag].mean() / np.median(P[ring & ~diag]))


def notch(h, dx, band=0.03):
    """Take the diagonal 4-cell ripple (wavelength 256 m) out of a raster: a smooth notch in Fourier space round the four
    diagonal wave vectors (+-1/4, +-1/4)/sqrt(2)... of length 1/256 per m. Everything else passes untouched."""
    ny, nx = h.shape
    m = np.asarray(h, np.float64)
    mean = m.mean()
    F = np.fft.fft2(m - mean)
    ky = np.fft.fftfreq(ny, dx)[:, None] * 64.0               # cycles per 64 m cell
    kx = np.fft.fftfreq(nx, dx)[None, :] * 64.0
    g = np.ones((ny, nx))
    c = 0.25 / np.sqrt(2)
    for sx in (1, -1):
        for sy in (1, -1):
            d2 = (kx - sx * c) ** 2 + (ky - sy * c) ** 2
            g *= 1 - np.exp(-d2 / (2 * band * band))
    return np.real(np.fft.ifft2(F * g)) + mean
