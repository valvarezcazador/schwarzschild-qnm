"""Print a QNM table with its convergence and save the figures."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from geometry import radius_from_tortoise, regge_wheeler_potential
from leaver import qnm

GUESSES = [0.37 - 0.09j, 0.35 - 0.27j, 0.30 - 0.48j, 0.25 - 0.71j]


def table():
    print(" n   M*omega (l = 2, s = 2)        |change| depth 250 -> 500")
    for n, guess in enumerate(GUESSES):
        coarse = qnm(2, guess, n=n, depth=250)
        fine = qnm(2, guess, n=n, depth=500)
        print(f"{n:2d}   {fine.real:.10f} {fine.imag:+.10f}i   "
              f"{abs(fine - coarse):.1e}")


def figures():
    rstar = np.linspace(-20, 40, 1000)
    r = radius_from_tortoise(rstar)
    fig, ax = plt.subplots(1, 2, figsize=(11, 4))
    for l in (2, 3, 4):
        ax[0].plot(rstar, regge_wheeler_potential(r, l), label=rf"$\ell={l}$")
    for s in (0, 1, 2):
        ax[1].plot(rstar, regge_wheeler_potential(r, 2, s), label=rf"$s={s}$")
    ax[0].set_title(r"Gravitational ($s=2$)")
    ax[1].set_title(r"$\ell=2$")
    for a in ax:
        a.set_xlabel(r"$r_*/M$")
        a.set_ylabel(r"$M^2V$")
        a.legend()
    fig.tight_layout()
    fig.savefig("potential.png", dpi=150)


if __name__ == "__main__":
    table()
    figures()
