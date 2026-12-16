"""Schwarzschild background and Regge-Wheeler potential (G = c = 1)."""
import numpy as np
from scipy.special import wrightomega


def tortoise(r, M=1.0):
    """r* = r + 2M ln(r/2M - 1), defined for r > 2M."""
    return r + 2 * M * np.log(r / (2 * M) - 1)


def radius_from_tortoise(rstar, M=1.0):
    """Invert the tortoise coordinate.

    r = 2M [1 + W(exp(r*/2M - 1))]. The Wright omega function evaluates
    W(exp(x)) directly, so large r* does not overflow.
    """
    x = np.asarray(rstar, dtype=float) / (2 * M) - 1
    return 2 * M * (1 + wrightomega(x).real)


def regge_wheeler_potential(r, l, s=2, M=1.0):
    """Potential for a field of spin s = 0, 1, 2 and multipole l >= s."""
    return (1 - 2 * M / r) * (l * (l + 1) / r**2 + (1 - s**2) * 2 * M / r**3)
