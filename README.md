# Quasinormal modes of the Schwarzschild black hole

Frequencies of spin 0, 1 and 2 perturbations of a Schwarzschild black hole,
computed with Leaver's continued-fraction method. Units are $`G = c = 1`$.

## 1. Physical context

A perturbed black hole, for instance the remnant of a binary merger, relaxes
by emitting radiation. At intermediate times the signal (the *ringdown*) is a
superposition of damped sinusoids, the **quasinormal modes** (QNMs):

```math
\Psi(t) \sim \sum_{\ell n} A_{\ell n}\, e^{-i\omega_{\ell n} t},
\qquad \omega_{\ell n} = \omega_R + i\,\omega_I, \quad \omega_I < 0 .
```

$`\omega_R`$ is the oscillation frequency and $`1/|\omega_I|`$ the damping
time. The frequencies depend only on the black hole (here, its mass $`M`$),
not on what perturbed it. The initial conditions only set the amplitudes
$`A_{\ell n}`$. The overtone index $`n = 0, 1, 2, \dots`$ orders the modes by
increasing damping.

The modes are "quasi" normal because the system is dissipative: energy leaves
through the horizon and to infinity, so the frequencies are complex. The sum
above does not describe the whole signal, which also has a prompt part and a
late-time power-law tail.

## 2. From Einstein's equations to a wave equation

The background is

```math
ds^2 = -f\,dt^2 + f^{-1}dr^2 + r^2\left(d\theta^2 + \sin^2\theta\, d\phi^2\right),
\qquad f(r) = 1 - \frac{2M}{r}.
```

We write $`g_{\mu\nu} = g^{(0)}_{\mu\nu} + h_{\mu\nu}`$ and linearise the
vacuum equations, $`\delta G_{\mu\nu} = 0`$. Spherical symmetry allows
$`h_{\mu\nu}`$ to be expanded in spherical harmonics. Modes with different
$`(\ell, m)`$ and different parity decouple:

- **axial** (odd) perturbations pick up a factor $`(-1)^{\ell+1}`$ under
  parity;
- **polar** (even) perturbations pick up a factor $`(-1)^{\ell}`$.

### Axial sector

Let $`x^A = (\theta, \phi)`$, $`a \in \{t, r\}`$ and
$`X_A = \epsilon_A{}^{B}\nabla_B Y_{\ell m}`$. In the Regge-Wheeler gauge the
only non-zero components for $`\ell \geq 2`$ are

```math
h_{aA} = h_a(t,r)\, X_A .
```

Two of the linearised equations are enough:

```math
-\frac{1}{f}\,\partial_t h_0 + \partial_r\left(f h_1\right) = 0,
```

```math
\frac{1}{f}\left(\partial_t^2 h_1 - \partial_t\partial_r h_0
+ \frac{2}{r}\,\partial_t h_0\right)
+ \frac{(\ell-1)(\ell+2)}{r^2}\, h_1 = 0 .
```

Define the master function $`\Psi = f h_1 / r`$. The first equation gives
$`\partial_t h_0 = f\,\partial_r(r\Psi)`$. Substituting this and
$`h_1 = r\Psi/f`$ into the second one yields the **Regge-Wheeler equation**

```math
\left[-\frac{\partial^2}{\partial t^2} + \frac{\partial^2}{\partial r_*^2}
- V(r)\right]\Psi = 0,
```

where the tortoise coordinate

```math
r_* = r + 2M \ln\left(\frac{r}{2M} - 1\right), \qquad
\frac{dr_*}{dr} = \frac{1}{f},
```

sends the horizon to $`r_* \to -\infty`$.

### The potential

Scalar ($`s=0`$), electromagnetic ($`s=1`$) and axial gravitational
($`s=2`$) perturbations obey the same equation with

```math
V(r) = f(r)\left[\frac{\ell(\ell+1)}{r^2} + (1-s^2)\frac{2M}{r^3}\right],
\qquad \ell \geq s .
```

The polar gravitational sector obeys the Zerilli equation. Its potential is
different, but its QNM spectrum is the same as the axial one
(*isospectrality*), so it is not computed separately here.

## 3. The quasinormal-mode boundary-value problem

With $`\Psi = \psi(r)\, e^{-i\omega t}`$,

```math
\frac{d^2\psi}{dr_*^2} + \left[\omega^2 - V(r)\right]\psi = 0 .
```

Nothing comes out of the horizon and nothing comes in from infinity:

```math
\psi \sim e^{-i\omega r_*} \quad (r_* \to -\infty), \qquad
\psi \sim e^{+i\omega r_*} \quad (r_* \to +\infty).
```

Both conditions hold only for a discrete set of complex $`\omega`$. Because
$`\omega_I < 0`$, the solutions grow exponentially at both ends, which makes
direct numerical integration delicate.

## 4. Leaver's method

In units $`2M = 1`$, with $`\rho = -i\omega`$, factor out the behaviour at the
boundaries:

```math
\psi = (r-1)^{\rho}\, r^{-2\rho}\, e^{-\rho (r-1)}
\sum_{n=0}^{\infty} a_n \left(\frac{r-1}{r}\right)^{n}.
```

The coefficients obey a three-term recurrence,

```math
\alpha_0 a_1 + \beta_0 a_0 = 0, \qquad
\alpha_n a_{n+1} + \beta_n a_n + \gamma_n a_{n-1} = 0 \quad (n \geq 1),
```

with

```math
\begin{aligned}
\alpha_n &= n^2 + (2\rho+2)n + 2\rho + 1, \\
\beta_n  &= -\left[2n^2 + (8\rho+2)n + 8\rho^2 + 4\rho + \ell(\ell+1) - \epsilon\right], \\
\gamma_n &= n^2 + 4\rho n + 4\rho^2 - \epsilon - 1, \qquad \epsilon = s^2 - 1 .
\end{aligned}
```

The series satisfies the condition at infinity only if $`a_n`$ is the
*minimal* (fastest decaying) solution of the recurrence. This happens when

```math
0 = \beta_0 - \cfrac{\alpha_0\gamma_1}{\beta_1 -
\cfrac{\alpha_1\gamma_2}{\beta_2 -
\cfrac{\alpha_2\gamma_3}{\beta_3 - \cdots}}}
```

The same condition can be inverted $`n`$ times:

```math
\beta_n - \cfrac{\alpha_{n-1}\gamma_n}{\beta_{n-1} - \cdots -
\cfrac{\alpha_0\gamma_1}{\beta_0}}
= \cfrac{\alpha_n\gamma_{n+1}}{\beta_{n+1} -
\cfrac{\alpha_{n+1}\gamma_{n+2}}{\beta_{n+2} - \cdots}}
```

All inversions have the same roots, but the $`n`$-th one is numerically the
most stable for the $`n`$-th overtone. The infinite fraction is truncated at a
finite depth and the root is found with the secant method.

## 5. Results

Gravitational modes with $`\ell = 2`$:

| $`n`$ | $`M\omega_R`$ | $`M\omega_I`$ |
|---|---|---|
| 0 | 0.3736716844 | -0.0889623157 |
| 1 | 0.3467109969 | -0.2739148753 |
| 2 | 0.3010534546 | -0.4782769832 |
| 3 | 0.2515049622 | -0.7051482024 |

In physical units, the fundamental mode of a non-rotating black hole has
frequency $`f \approx 12.1\ \mathrm{kHz}\,(M_\odot/M)`$ and damping time
$`\tau \approx 0.055\ \mathrm{ms}\,(M/M_\odot)`$.

## 6. Usage

```bash
uv sync
uv run run.py      # table with convergence check, and potential.png
uv run pytest   # comparison with published values
```

| File | Contents |
|---|---|
| `geometry.py` | Tortoise coordinate and Regge-Wheeler potential |
| `leaver.py` | Recurrence, continued fraction with inversions, root search |
| `test_qnm.py` | Reference values |
| `run.py` | QNM table and potential figure |

## 7. Limitations and status

- The continued fraction is truncated at a finite depth, so it is not suited to highly damped overtones.
- The root search needs an initial guess close to the wanted mode.
- Only Schwarzschild; no rotating (Kerr) background.

Quasinormal modes are implemented. The next step planned is the scalar
self-force on a circular orbit.

AI assistants were used to help write and refactor the code and documentation. The numerical frequencies and the Regge-Wheeler potential were checked by the author against Kokkotas and Schmidt (1999) and Berti et al. (2009).

## References

1. T. Regge and J. A. Wheeler, *Phys. Rev.* **108**, 1063 (1957).
2. F. J. Zerilli, *Phys. Rev. Lett.* **24**, 737 (1970).
3. E. W. Leaver, *Proc. R. Soc. Lond. A* **402**, 285 (1985).
4. K. Martel and E. Poisson, *Phys. Rev. D* **71**, 104003 (2005).
5. E. Berti, V. Cardoso and A. O. Starinets, *Class. Quantum Grav.* **26**,
   163001 (2009), [arXiv:0905.2975](https://arxiv.org/abs/0905.2975).
6. K. D. Kokkotas and B. G. Schmidt, *Living Rev. Relativ.* **2**, 2 (1999),
   [arXiv:gr-qc/9909058](https://arxiv.org/abs/gr-qc/9909058).
7. E. W. Leaver, *Phys. Rev. D* **34**, 384 (1986),
   [doi:10.1103/PhysRevD.34.384](https://doi.org/10.1103/PhysRevD.34.384).
