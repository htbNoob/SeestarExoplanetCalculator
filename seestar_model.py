"""Light curve of a planet in front of a star with quadratic limb darkening.

The star is cut into rings. How much of each ring the planet covers is known exactly, and the
rings are summed numerically. Unlike a pixel grid this is accurate for small planets too.
The web app uses the same method (docs/js/transit.js)."""
import numpy as np

_N = 96
_P = -np.pi / 2 + (np.arange(_N) + 0.5) * np.pi / _N
_X, _W = np.sin(_P), np.cos(_P) * np.pi / _N


def covered_light(z, k, u1, u2):
    """Share of the star's light that a dark disc of radius k (star radius = 1) hides at distance z from the centre."""
    z = np.atleast_1d(np.abs(np.asarray(z, float)))
    total = np.pi * (1 - u1 / 3 - u2 / 6)

    def ring_sum(a, b, angle):
        """integral of brightness x 2 r x half angle between radii a and b"""
        c, h = ((a + b) / 2)[:, None], (np.clip(b - a, 0, None) / 2)[:, None]
        r = c + h * _X
        m = 1 - np.sqrt(np.clip(1 - r * r, 0, None))
        return (h * _W * (1 - u1 * m - u2 * m * m) * 2 * r * angle(r)).sum(axis=1)

    inner = ring_sum(np.zeros_like(z), np.clip(k - z, 0, 1), lambda r: np.pi)
    lo, hi = np.abs(k - z), np.minimum(1, z + k)

    def half_angle(r):
        d = z[:, None]
        return np.arccos(np.clip((r * r + d * d - k * k) / np.maximum(2 * r * d, 1e-12), -1, 1))

    outer = np.where(hi > lo, ring_sum(np.minimum(lo, hi), hi, half_angle), 0.0)
    return np.where(z >= 1 + k, 0.0, np.clip((inner + outer) / total, 0, 1))


def transit_flux(t_h, k, b, t14_h, u1, u2):
    """Relative brightness at the times t_h (hours from mid-transit)."""
    path2 = (1 + k) ** 2 - b ** 2
    if path2 <= 0:
        raise ValueError("The planet misses its star: the impact parameter must be smaller than 1 + Rp/Rs.")
    return 1 - covered_light(np.sqrt(b ** 2 + (2 * np.asarray(t_h) / t14_h) ** 2 * path2), k, u1, u2)
