"""Schwarzschild quasinormal modes with Leaver's continued-fraction method.

E. W. Leaver, Proc. R. Soc. Lond. A 402, 285 (1985).
The recurrence uses units 2M = 1; all public functions return M*omega.
Time dependence is exp(-i omega t), so damped modes have Im(omega) < 0.
"""


def _coefficients(w, l, s):
    """Return alpha(n), beta(n), gamma(n) of the three-term recurrence."""
    rho = -1j * w
    eps = s**2 - 1

    def alpha(n):
        return n**2 + (2 * rho + 2) * n + 2 * rho + 1

    def beta(n):
        return -(2 * n**2 + (8 * rho + 2) * n + 8 * rho**2 + 4 * rho
                 + l * (l + 1) - eps)

    def gamma(n):
        return n**2 + 4 * rho * n + 4 * rho**2 - eps - 1

    return alpha, beta, gamma


def continued_fraction(w, l, s=2, inversion=0, depth=500):
    """Residual of the n-th inversion of Leaver's equation (w = 2M*omega).

    It vanishes at every QNM, but inversion n is numerically most stable
    for overtone n.
    """
    alpha, beta, gamma = _coefficients(w, l, s)

    # Infinite part, evaluated backwards from n = depth.
    tail = beta(depth)
    for n in range(depth - 1, inversion, -1):
        tail = beta(n) - alpha(n) * gamma(n + 1) / tail

    # Finite part, evaluated forwards from n = 0.
    head = beta(0)
    for n in range(1, inversion + 1):
        head = beta(n) - alpha(n - 1) * gamma(n) / head

    return head - alpha(inversion) * gamma(inversion + 1) / tail


def _secant(func, x0, tol=1e-12, max_iter=100):
    x1 = x0 * (1 + 1e-5)
    f0, f1 = func(x0), func(x1)
    for _ in range(max_iter):
        if f1 == f0:
            break
        x0, x1 = x1, x1 - f1 * (x1 - x0) / (f1 - f0)
        f0, f1 = f1, func(x1)
        if abs(x1 - x0) < tol:
            return x1
    raise RuntimeError("root search did not converge")


def qnm(l, guess, s=2, n=0, depth=500):
    """M*omega of overtone n, starting the search from guess (in M*omega)."""
    if s not in (0, 1, 2) or l < s:
        raise ValueError("need s in {0, 1, 2} and l >= s")
    w = _secant(lambda x: continued_fraction(x, l, s, n, depth), 2 * guess)
    return w / 2
