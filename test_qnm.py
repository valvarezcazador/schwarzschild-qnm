import numpy as np
import pytest

from geometry import radius_from_tortoise, tortoise
from leaver import qnm

# (s, l, n, M*omega): standard values, e.g. Berti, Cardoso & Starinets (2009).
REFERENCE = [
    (2, 2, 0, 0.373672 - 0.088962j),
    (2, 2, 1, 0.346711 - 0.273915j),
    (2, 2, 2, 0.301053 - 0.478277j),
    (2, 2, 3, 0.251505 - 0.705148j),
    (2, 3, 0, 0.599443 - 0.092703j),
    (2, 4, 0, 0.809178 - 0.094164j),
    (1, 1, 0, 0.248263 - 0.092488j),
]


@pytest.mark.parametrize("s, l, n, expected", REFERENCE)
def test_reference_values(s, l, n, expected):
    found = qnm(l, guess=expected * 1.02, s=s, n=n)
    assert abs(found - expected) < 2e-6


def test_tortoise_inversion():
    r = np.linspace(2.01, 50, 500)
    assert np.allclose(radius_from_tortoise(tortoise(r)), r, rtol=1e-12)
    assert np.isfinite(radius_from_tortoise(1e4))
