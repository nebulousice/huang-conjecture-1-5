"""Sanity checks (numerical) of Lemma U (unimodality on circles about the apex) and of its kernel inequality.

Kernel: k(s, tau) = sin(tau)/(cosh(s) - cos(tau));  claim: for delta in (0, pi), theta in (pi, pi+delta) and
lambda = lambda(theta) below,  N = cosh(s)(cos tau + lambda sin tau) - 1 - lambda sin tau cos tau < 0 for all s
and all tau in [theta - delta, theta].
  lambda = -cot(theta - delta)  if theta < delta + pi/2;   0 if delta + pi/2 <= theta <= 3 pi/2;
  lambda = -cot(theta)          if theta > 3 pi/2.
Lemma U: u = sum_m w_m log|z - x_m| (w_m > 0, x_m in the closed wedge {0 <= arg <= delta}); for every r the
function theta -> u(r e^{i theta}) on [delta, 2 pi] has exactly one critical point (a maximum), in (pi, pi+delta).
python lemma_u_check.py
"""
import numpy as np

rng = np.random.default_rng(11)


def lam(theta, delta):
    if theta < delta + np.pi / 2:
        return -1 / np.tan(theta - delta)
    if theta > 1.5 * np.pi:
        return -1 / np.tan(theta)
    return 0.0


# 1. kernel inequality on random (delta, theta) and a dense (s, tau) grid
worst = -np.inf
s = np.linspace(-30, 30, 601)[:, None]
for _ in range(800):
    delta = rng.uniform(0.01, np.pi - 1e-4)
    theta = np.pi + delta * rng.uniform(1e-6, 1 - 1e-6)
    L = lam(theta, delta)
    tau = np.linspace(theta - delta, theta, 401)[None, :]
    N = np.cosh(s) * (np.cos(tau) + L * np.sin(tau)) - 1 - L * np.sin(tau) * np.cos(tau)
    # report the scale-free value N / ((1 - cos tau) cosh s)
    worst = max(worst, float(np.max(N / ((1 - np.cos(tau)) * np.cosh(s)))))
print(f"1  kernel: max of N/((1-cos tau) cosh s) over 800 random (delta, theta) x grid = {worst:.3e}  (claim: < 0)")

# 2. Lemma U for random discrete measures in the wedge (adversarial: spread radii, angles at the wedge edges)
nfail, ncirc = 0, 0
for trial in range(600):
    delta = rng.uniform(0.02, np.pi - 1e-3) if trial % 3 else np.pi - 10 ** rng.uniform(-3, -0.5)
    M = rng.integers(1, 7)
    ang = np.where(rng.uniform(size=M) < 0.5, rng.choice([0.0, delta], M), rng.uniform(0, delta, M))
    rad = 10 ** rng.uniform(-3, 3, M)
    x = rad * np.exp(1j * ang)
    w = 10 ** rng.uniform(-3, 0, M)
    th = np.linspace(delta, 2 * np.pi, 6001)[1:-1]
    for r in 10 ** rng.uniform(-4, 4, 8):
        z = r * np.exp(1j * th)
        # d/dtheta u = sum w Im( i z / (z - x) )...: Re( i z conj?)  -> use exact formula  sum w * Im( z / (z - x) ) * (-1)?
        R = np.sum(w[:, None] * (np.conj(z[None, :] - x[:, None]) * 1j * z[None, :]).real / np.abs(z[None, :] - x[:, None]) ** 2, axis=0)
        sg = np.sign(R)
        nz = int(np.sum(sg[:-1] != sg[1:]))
        ncirc += 1
        th0 = th[np.argmax(sg[:-1] != sg[1:])] if nz else None
        h = th[1] - th[0]                     # th0 is the grid point just before the sign change
        if nz != 1 or not (np.pi - h <= th0 <= np.pi + delta) or R[0] <= 0 or R[-1] >= 0:
            nfail += 1
            if nfail <= 5:
                print("   FAIL", trial, delta, r, nz, th0, x, w)
print(f"2  Lemma U: {ncirc} circles, 600 random measures (1..6 atoms, radii 1e-3..1e3, half the atoms on the "
      f"wedge edges, delta up to pi - 1e-3): {nfail} circles without exactly one sign change in (pi, pi+delta)")

# 3. the two algebraic steps of the proof, exactly (sympy)
import sympy as sp
S, T, Lm = sp.symbols('s tau lambda', real=True)
k = sp.sin(T) / (sp.cosh(S) - sp.cos(T))
num = sp.simplify((sp.diff(k, T) + Lm * k) * (sp.cosh(S) - sp.cos(T)) ** 2)
target = sp.cosh(S) * (sp.cos(T) + Lm * sp.sin(T)) - 1 - Lm * sp.sin(T) * sp.cos(T)
A = sp.cos(T) + Lm * sp.sin(T)
e1 = sp.simplify(sp.expand(num - target).rewrite(sp.exp))
e2 = sp.simplify(sp.expand(A - 1 - Lm * sp.sin(T) * sp.cos(T) - (1 - sp.cos(T)) * (Lm * sp.sin(T) - 1)))
print("3  (k' + lambda k) D^2 - [cosh s (cos t + lambda sin t) - 1 - lambda sin t cos t] =", e1,
      "; A - 1 - lambda sin cos - (1 - cos)(lambda sin - 1) =", e2)
