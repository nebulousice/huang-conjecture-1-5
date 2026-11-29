"""Independent cross-checks for PROOF.md (Prover, 2026-11-28).  Status of every check: numerical (one implementation).

Nothing in PROOF.md depends on this script; it re-checks the hand derivations by a route different from
plans/P2/lemma_u_check.py:

  K1  kernel formula  d/dtheta log|r e^{i theta} - x| = (1/2) k(sigma, tau),  k = sin tau / (cosh sigma - cos tau),
      sigma = log(r/|x|), tau = theta - theta_x   (mpmath numerical derivative, 40 digits, random points)
  K2  the identity  D^2 (k_tau + lam k) = C (c + lam s) - 1 - lam s c,  D = C - c,  as a polynomial identity in
      Q[c, s, C, lam] modulo s^2 + c^2 - 1 (sympy Groebner-free reduction: substitute s^2 -> 1 - c^2), and
      (c + lam s) - 1 - lam s c = (1 - c)(lam s - 1) in Q[c, s, lam]
  K3  the lambda(theta) claim: for delta in (0, pi), theta in (pi, pi + delta):
        (i)  max_{tau in I} (cos tau + lam sin tau) <= 0,   (ii) max_{tau in I} lam sin tau < 1,   I = [theta-delta, theta]
      on a grid that includes the case boundaries theta = delta + pi/2, theta = 3 pi/2 and both ends; maxima are taken
      over dense samples plus the exact candidate points (interval ends, the stationary points of each function)
  K4  Lemma U on random positive measures in the wedge {0 <= arg <= delta}: atoms (including the two-atom
      configurations on the two boundary rays) and piecewise-uniform measures on random convex polygons that have two
      edges on the boundary rays; counts sign changes of R on (delta, 2 pi), checks R > 0 on (delta, pi],
      R < 0 on [pi + delta, 2 pi), the zero in (pi, pi + delta), and R' + lam R < 0 at the computed zero
  K5  smallest case: one atom x = e^{i a}, 0 < a < delta: the unique zero is theta* = pi + a
  K6  Theorem A at the smallest n (triangles, including obtuse ones): a panel approximation of the equilibrium
      measure (collocation, piecewise-constant density, closed-form panel integrals), positivity of the panel
      charges, points of S_ij on circles about the apex, and the RSD sign test R(theta_w) > 0 > R(theta_u)

python kernel_check.py   (prints one line per check and ALL CHECKS PASS / FAIL)
"""
import sys
import numpy as np
import mpmath as mp
import sympy as sp

rng = np.random.default_rng(20261128)
ok_all = True


def report(name, ok, msg):
    global ok_all
    ok_all &= bool(ok)
    print(f"{name}  {'ok  ' if ok else 'FAIL'}  {msg}")


# ---------------------------------------------------------------- K1
mp.mp.dps = 40
worst = mp.mpf(0)
for _ in range(200):
    r = mp.mpf(10) ** mp.mpf(rng.uniform(-3, 3))
    rx = mp.mpf(10) ** mp.mpf(rng.uniform(-3, 3))
    tx = mp.mpf(rng.uniform(0, 3))
    th = mp.mpf(rng.uniform(3.2, 6.2))
    f = lambda t: mp.log(abs(r * mp.expj(t) - rx * mp.expj(tx)))
    lhs = mp.diff(f, th)
    sig, tau = mp.log(r / rx), th - tx
    rhs = mp.sin(tau) / (2 * (mp.cosh(sig) - mp.cos(tau)))
    worst = max(worst, abs(lhs - rhs) / (1 + abs(rhs)))
report("K1", worst < mp.mpf(10) ** -30, f"kernel formula, 200 random points, max rel. error {mp.nstr(worst, 3)}")

# ---------------------------------------------------------------- K2
c, s, C, lam = sp.symbols('c s C lam')
D = C - c
# d/dtau of c = -s, of s = c, C constant:  k = s/D,  k_tau = (c*D - s*(s))/D^2  (d/dtau D = +s)
k_tau_num = c * D - s * s
lhs = sp.expand(k_tau_num + lam * s * D)                      # = D^2 (k_tau + lam k)
rhs = sp.expand(C * (c + lam * s) - 1 - lam * s * c)
diff = sp.expand((lhs - rhs).subs(s**2, 1 - c**2))
diff2 = sp.expand((c + lam * s) - 1 - lam * s * c - (1 - c) * (lam * s - 1))
# also confirm the chain-rule numerator against sympy's own derivative of the trig expression
S_, T_ = sp.symbols('sigma tau', real=True)
ktrig = sp.sin(T_) / (sp.cosh(S_) - sp.cos(T_))
chk = sp.simplify(sp.diff(ktrig, T_) * (sp.cosh(S_) - sp.cos(T_))**2 - (sp.cosh(S_) * sp.cos(T_) - 1))
report("K2", diff == 0 and diff2 == 0 and chk == 0,
       f"polynomial identity mod s^2+c^2-1: {diff}; factorisation: {diff2}; k_tau numerator = C c - 1: {chk}")


# ---------------------------------------------------------------- K3
def lam_of(theta, delta):
    if theta < delta + np.pi / 2:
        return -1.0 / np.tan(theta - delta)          # case 3
    if theta > 1.5 * np.pi:
        return -1.0 / np.tan(theta)                  # case 2
    return 0.0                                       # case 1


maxA, maxL, ncase = -np.inf, -np.inf, [0, 0, 0]
deltas = np.concatenate([np.linspace(1e-3, np.pi - 1e-3, 157), [np.pi / 2, np.pi / 2 + 1e-9, np.pi - 1e-6]])
for delta in deltas:
    ths = np.pi + delta * np.concatenate([np.linspace(1e-7, 1 - 1e-7, 121), [0.5]])
    extra = [t for t in (delta + np.pi / 2, 1.5 * np.pi) if np.pi < t < np.pi + delta]
    for theta in np.concatenate([ths, extra, np.array(extra) - 1e-12, np.array(extra) + 1e-12]):
        L = lam_of(theta, delta)
        ncase[0 if theta < delta + np.pi / 2 else (2 if theta > 1.5 * np.pi else 1)] += 1
        tau = np.linspace(theta - delta, theta, 2001)
        cand = [theta - delta, theta, np.pi / 2, 1.5 * np.pi, np.pi, np.arctan2(L, 1.0), np.arctan2(L, 1.0) + np.pi]
        cand = np.array([t for t in cand if theta - delta <= t <= theta])
        tt = np.concatenate([tau, cand])
        A = np.cos(tt) + L * np.sin(tt)
        maxA = max(maxA, float(np.max(A)))
        maxL = max(maxL, float(np.max(L * np.sin(tt))))
report("K3", maxA <= 1e-9 and maxL < 1,
       f"lambda claim on {sum(ncase)} (delta, theta) pairs (case 3/1/2 counts {ncase}): max(cos+lam sin) = {maxA:.2e} "
       f"(0 is attained at an interval end, as in the proof), max lam sin = {maxL:.6f} (< 1)")


# ---------------------------------------------------------------- K4
def R_of(theta, r, xs, ws):
    """R(theta) = sum_m w_m * (1/2) k(sigma_m, theta - arg x_m)   (atoms at 0 are skipped)."""
    out = np.zeros_like(theta)
    for x, w in zip(xs, ws):
        if x == 0:
            continue
        sig = np.log(r / abs(x))
        tau = theta - np.angle(x) % (2 * np.pi)
        out += w * 0.5 * np.sin(tau) / (np.cosh(sig) - np.cos(tau))
    return out


def Rp_of(theta, r, xs, ws):
    out = np.zeros_like(theta)
    for x, w in zip(xs, ws):
        if x == 0:
            continue
        sig = np.log(r / abs(x))
        tau = theta - np.angle(x) % (2 * np.pi)
        Dd = np.cosh(sig) - np.cos(tau)
        out += w * 0.5 * (np.cosh(sig) * np.cos(tau) - 1) / Dd**2
    return out


def polygon_measure(delta, npan=40):
    """random convex polygon with two edges on the rays arg 0 and arg delta; piecewise-uniform weights."""
    a, b = 10 ** rng.uniform(-1, 1), 10 ** rng.uniform(-1, 1)
    # extra vertices on the far side: random points making a convex chain from a to b e^{i delta}
    P = [0j, a + 0j]
    m = rng.integers(0, 3)
    B = b * np.exp(1j * delta)
    # convex chain: points on a circular arc bulging outward between a and B
    for t in np.sort(rng.uniform(0.15, 0.85, m)):
        q = (1 - t) * a + t * B
        n = -1j * (B - a) / abs(B - a)                 # outward normal of the chord (away from 0)
        if np.real(np.conj(n) * (q - 0)) < 0:
            n = -n
        P.append(q + n * abs(B - a) * 0.25 * np.sin(np.pi * t) * rng.uniform(0.0, 1.0))
    P.append(B)
    xs, ws = [], []
    for k in range(len(P)):
        A0, A1 = P[k], P[(k + 1) % len(P)]
        dens = 10 ** rng.uniform(-2, 0)
        for t in (np.arange(npan) + 0.5) / npan:
            xs.append(A0 + t * (A1 - A0))
            ws.append(dens * abs(A1 - A0) / npan)
    # convexity check of the chain (all turns left)
    Pc = np.array(P)
    cr = [np.imag(np.conj(Pc[(k + 1) % len(Pc)] - Pc[k]) * (Pc[(k + 2) % len(Pc)] - Pc[(k + 1) % len(Pc)])) for k in range(len(Pc))]
    # every vertex must lie in the closed wedge (then so does every edge, the wedge being convex)
    inW = all(abs(v) < 1e-14 or (-1e-12 <= np.angle(v) <= delta + 1e-12) for v in Pc)
    if not inW:
        return polygon_measure(delta, npan)
    return xs, ws, all(v > -1e-12 for v in cr)


nfail, ncirc, nmeas, nconv, nexcl = 0, 0, 0, 0, 0
for trial in range(900):
    delta = rng.uniform(0.02, np.pi - 1e-3) if trial % 4 else np.pi - 10 ** rng.uniform(-3, -0.3)
    kind = trial % 3
    if kind == 0:                     # two atoms, one on each boundary ray (extremal for the non-degeneracy)
        xs = [10 ** rng.uniform(-2, 2), 10 ** rng.uniform(-2, 2) * np.exp(1j * delta)]
        ws = list(10 ** rng.uniform(-3, 0, 2))
        if rng.uniform() < 0.3:
            xs.append(0j); ws.append(1.0)          # an atom at the apex (drops out of R)
    elif kind == 1:                   # random atoms, half of them on the rays
        M = rng.integers(2, 8)
        ang = np.where(rng.uniform(size=M) < 0.5, rng.choice([0.0, delta], M), rng.uniform(0, delta, M))
        xs = list(10 ** rng.uniform(-3, 3, M) * np.exp(1j * ang))
        ws = list(10 ** rng.uniform(-3, 0, M))
    else:
        xs, ws, conv = polygon_measure(delta)
        nconv += conv
    nmeas += 1
    # hypothesis (N) of Lemma U: nu is carried by neither closed boundary ray
    off0 = any(w > 0 and x != 0 and abs(np.angle(x)) > 1e-12 for x, w in zip(xs, ws))
    offd = any(w > 0 and x != 0 and abs(np.angle(x) - delta) > 1e-12 for x, w in zip(xs, ws))
    if not (off0 and offd):
        nexcl += 1          # (N) fails: excluded from Lemma U (R(pi) = 0 or R(pi + delta) = 0 exactly)
        continue
    th = np.linspace(delta, 2 * np.pi, 20001)[1:-1]
    for r in 10 ** rng.uniform(-3, 3, 6):
        R = R_of(th, r, xs, ws)
        sg = np.sign(R)
        idx = np.nonzero(sg[:-1] != sg[1:])[0]
        ncirc += 1
        side_ok = np.all(R[th <= np.pi] > 0) and np.all(R[th >= np.pi + delta] < 0)
        good = side_ok and len(idx) == 1
        if good:
            # refine the zero by bisection and test R' + lam R < 0 there (equivalently R' < 0)
            lo, hi = th[idx[0]], th[idx[0] + 1]
            for _ in range(60):
                mid = 0.5 * (lo + hi)
                if R_of(np.array([mid]), r, xs, ws)[0] > 0:
                    lo = mid
                else:
                    hi = mid
            z0 = 0.5 * (lo + hi)
            good = (np.pi < z0 < np.pi + delta) and Rp_of(np.array([z0]), r, xs, ws)[0] < 0
        if not good:
            nfail += 1
            if nfail <= 5:
                print("   K4 FAIL", trial, kind, delta, r, len(idx))
report("K4", nfail == 0,
       f"Lemma U: {ncirc} circles on {nmeas} random measures (two-atom boundary configurations, mixed atoms, "
       f"panel measures on {nconv} convex polygons); delta up to pi - 1e-3; {nfail} failures; "
       f"{nexcl} generated measures violate (N) (all mass on one boundary ray) and were skipped")

# ---------------------------------------------------------------- K5
worst5 = 0.0
for _ in range(200):
    delta = rng.uniform(0.05, np.pi - 0.01)
    a = rng.uniform(0.01, 0.99) * delta
    r = 10 ** rng.uniform(-2, 2)
    th = np.pi + a
    worst5 = max(worst5, abs(R_of(np.array([th]), r, [np.exp(1j * a)], [1.0])[0]))
report("K5", worst5 < 1e-12, f"one atom: R(pi + arg x) = 0 to {worst5:.1e}; uniqueness is K4's two-ray case with one weight -> 0")


# ---------------------------------------------------------------- K6
def seg_logint(x, A, B):
    """int_0^L log|x - (A + t e)| dt, closed form."""
    L = abs(B - A)
    e = (B - A) / L
    d = np.conj(e) * (x - A)
    t0, h = d.real, abs(d.imag)

    def F(u):
        if h < 1e-300:
            return u * np.log(abs(u)) - u if u != 0 else 0.0
        return 0.5 * u * np.log(u * u + h * h) - u + h * np.arctan(u / h)
    return F(L - t0) - F(-t0)


def triangle_check(delta, a, b, M=60, radii=12, graded=True, q=None, clip_tol=None):
    V = [0j, a + 0j, b * np.exp(1j * delta)]
    pans = []
    for k in range(3):
        A0, A1 = V[k], V[(k + 1) % 3]
        # graded panels towards the corners
        s_ = np.linspace(0, 1, M + 1)
        if q is not None:                      # strong algebraic grading towards both corners
            t = s_**q / (s_**q + (1 - s_)**q)
        else:
            t = 0.5 - 0.5 * np.cos(np.pi * s_) if graded else s_
        for j in range(M):
            pans.append((A0 + t[j] * (A1 - A0), A0 + t[j + 1] * (A1 - A0)))
    N = len(pans)
    mids = np.array([(P + Q) / 2 for P, Q in pans])
    lens = np.array([abs(Q - P) for P, Q in pans])
    Amat = np.zeros((N + 1, N + 1))
    for l in range(N):
        for m, (P, Q) in enumerate(pans):
            Amat[l, m] = seg_logint(mids[l], P, Q)
        Amat[l, N] = -1.0
    Amat[N, :N] = lens
    rhs = np.zeros(N + 1); rhs[N] = 1.0
    sol = np.linalg.solve(Amat, rhs)
    q, Vc = sol[:N], sol[N]
    if np.min(q) <= 0 and clip_tol is not None and np.min(q) >= -clip_tol * np.max(q):
        q = np.maximum(q, 0.0)          # clip rounding-level negative charges; the result is still a positive
        clipped = True                  # measure on the boundary, which is all Lemma U / Theorem A need
    else:
        clipped = False
    if np.min(q) < 0 or (np.min(q) == 0 and not clipped):
        return None, f"nonpositive panel charge (min q*len = {np.min(q * lens):.2e}, at panel {int(np.argmin(q))} of {N})"
    # Gauss points carrying the panel charges (the measure used below; positive, supported on the boundary)
    gx, gw = np.polynomial.legendre.leggauss(8)
    xs, ws = [], []
    for (P, Q), qq, L in zip(pans, q, lens):
        for u, w in zip(gx, gw):
            xs.append(P + (u + 1) / 2 * (Q - P)); ws.append(qq * L * w / 2)
    xs, ws = np.array(xs), np.array(ws)

    def U(w):
        return np.sum(ws * np.log(np.abs(w - xs)))
    fails, npts = 0, 0
    for r in np.geomspace(0.05, 20, radii) * min(a, b):
        # S_ij on this circle: phi in (0, delta) with U(r e^{-i phi}) = U(r e^{i(2 delta - phi)})
        phis = np.linspace(0, delta, 401)[1:-1]
        h = np.array([U(r * np.exp(-1j * p)) - U(r * np.exp(1j * (2 * delta - p))) for p in phis])
        for k in np.nonzero(np.sign(h[:-1]) != np.sign(h[1:]))[0]:
            lo, hi = phis[k], phis[k + 1]
            hlo = h[k]
            for _ in range(50):
                mid = 0.5 * (lo + hi)
                hm = U(r * np.exp(-1j * mid)) - U(r * np.exp(1j * (2 * delta - mid)))
                if np.sign(hm) == np.sign(hlo):
                    lo, hlo = mid, hm
                else:
                    hi = mid
            phi = 0.5 * (lo + hi)
            # skip points of S_ij where u or w lies on an edge (gradient undefined) -- cannot happen for r>0 off L_i, L_j
            Rw = R_of(np.array([2 * delta - phi]), r, xs, ws)[0]
            Ru = R_of(np.array([2 * np.pi - phi]), r, xs, ws)[0]
            npts += 1
            fails += not (Rw > 0 > Ru)
    return (npts, fails), ("ok, clipped" if clipped else "ok")


tot_pts, tot_fail, ntri, nneg = 0, 0, 0, 0
for delta in [np.pi / 3, np.pi / 2, 0.6 * np.pi, 0.75 * np.pi, 0.9 * np.pi, 0.97 * np.pi]:
    for (a, b) in [(1.0, 1.0), (1.0, 0.4), (0.3, 1.0)]:
        res, msg = triangle_check(delta, a, b)
        ntri += 1
        if res is None:
            print(f"   K6 note: delta/pi={delta/np.pi:.2f} a={a} b={b}: cosine-graded mesh: {msg}; "
                  f"retry with algebraic grading q=6, 120 panels per edge, clipping negative charges below 1e-9 of the max")
            res, msg = triangle_check(delta, a, b, M=120, q=6, clip_tol=1e-9)
            print(f"   K6 note: retry result: {res} {msg}")
            if res is None:
                print(f"   K6 note: algebraic grading: {msg}")
                nneg += 1
                continue
        tot_pts += res[0]; tot_fail += res[1]
report("K6", tot_fail == 0 and tot_pts > 0,
       f"triangles (apex angle pi/3 .. 0.97 pi): {ntri} triangles, panel charges all positive in {ntri - nneg}, "
       f"{tot_pts} points of S_ij found on circles about the apex, {tot_fail} RSD failures"
       + (f"; NOT APPLICABLE to {nneg} triangle(s): the panel solve did not give a positive measure" if nneg else ""))

print("ALL CHECKS PASS" if ok_all else "SOME CHECK FAILED")
sys.exit(0 if ok_all else 1)
