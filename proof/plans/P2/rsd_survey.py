"""P2 decisive test: rotational strict descent (RSD) with the distance between the two nodal arcs as margin.

Floating point only: status word *numerical*.

Notation (pair (i,j), apex p, wedge W = W_{i,j} of angle delta > pi/2, rho = sigma_j sigma_i).
  H(v) = (v - p) Phi'(v),  Phi = log zeta(v)  (complex Green function),  in the zeta-plane
  H(zeta) = (f(zeta) - p) / (zeta f'(zeta)).   R_p g = -Im H   (rotational derivative of g about p).
  RSD at z in S_ij:  Im H(u) * Im H(rho u) < 0,  u = sigma_i z,  rho u = sigma_j z.
  N_p = {Im H = 0} outside W  (the nodal arc of R_p g).
  chi = d/dtheta arg H = Re(1 - H Lambda),  Lambda = 1 + sum_k beta_k zeta_k / (zeta - zeta_k);
  on N_p (adjacent pairs, H > 0) chi = 1 - |v-p| kappa(v)   (kappa = curvature of the level curve).
  Lemma K (missing lemma of the model case): chi > 0 on N_p  <=>  N_p meets every level curve / circle once.

Implementation A2 (zeta-plane, level curves).  Lift of S_ij traced by sc_ext.trace (BRIEF E4).  On each
  selected level |zeta| = e^t: f on the whole circle by FFT of f' (f has no positive Fourier modes; N >= 40/t
  points, aliasing ~ e^{-40}); zeros of Im H on the part of the level curve outside W (count, polar angle,
  chi);  RSD sign product at u = f(e^{t+ia}), rho u = f(e^{t+ib});  margin = polar-angle gap (about p)
  between u (resp. rho u) and the nearest zero of Im H on the same level curve.
Implementation B (z-plane, circles about p; no lift, no ODE, no FFT).  P1's SCB engine (prevertices solved
  from the vertices, Newton inverse).  On circles |v - p| = r: S_ij is {phi in (0,delta):
  g(p + r e^{i(2 delta - phi)}) = g(p + r e^{-i phi})} (angles from the ray of l_i); RSD sign product of
  d_theta g at the two points; zeros of d_theta g on the arc outside W (count = U_p test); margin = angular
  gap on the same circle.

  python rsd_survey.py run OUT.jsonl SHARD NSHARD NSHAPES [BEVERY]
  python rsd_survey.py selftest
"""
import sys, os, json, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "scripts"))
sys.path.insert(0, os.path.join(HERE, "..", "P1"))
from sc_ext import ExtPolygon          # noqa: E402
import shapes as P1shapes             # noqa: E402

STRATA = P1shapes.STRATA + ["tri", "para", "abq"]


# ----------------------------------------------------------------------------------------------- shapes
def project_beta(beta, th):
    zk = np.exp(1j * th)
    A = np.array([np.ones(len(th)), zk.real, zk.imag])
    r = A @ beta - np.array([2.0, 0, 0])
    return beta - A.T @ np.linalg.solve(A @ A.T, r)


def make_shape(stratum, rng):
    """returns (P_A, verts for B or None, info)"""
    if stratum in P1shapes.STRATA:
        from scb import SCB
        v = P1shapes.sample(rng, stratum)
        S = SCB(v)
        th = np.asarray(S.theta, float)
        beta = project_beta(np.asarray(S.beta, float), th)
        return ExtPolygon(beta, th), v, dict(param_res=float(S.param_res)), S
    if stratum == "tri":
        while True:
            th = np.sort(rng.uniform(0, 2 * np.pi, 3))
            zk = np.exp(1j * th)
            A = np.array([np.ones(3), zk.real, zk.imag])
            try:
                beta = np.linalg.solve(A, [2.0, 0, 0])
            except np.linalg.LinAlgError:
                continue
            if np.all(beta > 1e-3) and np.all(beta < 1 - 1e-3) and beta.min() < 0.5:
                return ExtPolygon(beta, th), None, {}, None
    if stratum == "para":
        b = np.exp(rng.uniform(np.log(0.003), np.log(0.49)))
        tau = rng.uniform(0.01, np.pi - 0.01)
        return ExtPolygon([b, 1 - b, b, 1 - b], [0.0, tau, np.pi, np.pi + tau]), None, {}, None
    if stratum == "abq":
        min_gap = np.exp(rng.uniform(np.log(0.005), np.log(0.3)))
        min_beta = np.exp(rng.uniform(np.log(0.002), np.log(0.05)))
        while True:
            th = np.sort(rng.uniform(0, 2 * np.pi, 4))
            gaps = np.diff(np.append(th, th[0] + 2 * np.pi))
            if gaps.min() < min_gap or gaps.max() >= np.pi - 1e-3:
                continue
            zk = np.exp(1j * th)
            A = np.array([np.ones(4), zk.real, zk.imag])
            b0 = np.linalg.lstsq(A, np.array([2.0, 0, 0]), rcond=None)[0]
            w = np.linalg.svd(A)[2][-1]
            lo, hi = -np.inf, np.inf
            for k in range(4):
                for bound in (min_beta, 1 - min_beta):
                    s = (bound - b0[k]) / w[k]
                    if (w[k] > 0) == (bound == min_beta):
                        lo = max(lo, s)
                    else:
                        hi = min(hi, s)
            if lo >= hi:
                continue
            u = rng.uniform()
            u = u ** 3 if rng.uniform() < 0.5 else 1 - u ** 3          # push towards the extremes
            beta = project_beta(b0 + (lo + u * (hi - lo)) * w, th)
            return ExtPolygon(beta, th), None, {}, None
    raise ValueError(stratum)


def hard_pairs(P):
    n = P.n
    for i in range(n):
        for j in range(i + 1, n):
            ii, jj = (j, i) if (i == 0 and j == n - 1) else (i, j)
            rot, apex, delta = P.pair(ii, jj)
            if apex is not None and delta > np.pi / 2:
                yield ii, jj, rot, apex, delta


# ----------------------------------------------------------------------------------------------- A2
def circle_f(P, t):
    """f on the level circle |zeta| = e^t (uniform grid) and its Fourier data, by FFT of f'."""
    R = np.exp(t)
    N = 4096
    while N < 32.0 / t and N < 2 ** 21:
        N *= 2
    a = 2 * np.pi * np.arange(N) / N
    zeta = R * np.exp(1j * a)
    fp = P.fprime(zeta)
    c = np.fft.fft(fp) / N                    # c[N-m] = d_m R^-m  (m >= 0), positive modes ~ 0
    alias = float(np.max(np.abs(c[1:N // 2 - 1])))
    m = np.arange(2, N // 2)
    coef = c[N - m] * R / (m - 1)             # f = zeta - sum coef_m e^{-i(m-1)a}
    G = np.zeros(N, complex)
    G[N - (m - 1)] = coef
    f = zeta - N * np.fft.ifft(G)
    return dict(R=R, N=N, a=a, zeta=zeta, fp=fp, f=f, coef=coef, m=m, alias=alias, P=P)


_GL_X, _GL_W = np.polynomial.legendre.leggauss(16)


def f_at_series(C, ang):
    return C['R'] * np.exp(1j * ang) - np.sum(C['coef'] * np.exp(-1j * (C['m'] - 1) * ang))


def f_at(C, ang, P=None):
    """f(R e^{i ang}): nearest grid value of the FFT f plus 16-point Gauss-Legendre of i zeta f'(zeta) da
    over at most half a grid cell (the cell is <= pi t/32, the singularities are >= ~t away)."""
    N = C['N']
    k = int(np.round(ang / (2 * np.pi) * N)) % N
    a0 = 2 * np.pi * k / N
    d = np.angle(np.exp(1j * (ang - a0)))
    if d == 0.0:
        return C['f'][k]
    x = a0 + d * (_GL_X + 1) / 2
    zz = C['R'] * np.exp(1j * x)
    return C['f'][k] + (d / 2) * np.sum(_GL_W * 1j * zz * C['P'].fprime(zz))


def outside_wedge(P, i, j, apex, v):
    ni, nj = -1j * P.edge_dir(i), -1j * P.edge_dir(j)
    return ((np.conj(ni) * (v - apex)).real > 0) | ((np.conj(nj) * (v - apex)).real > 0)


A2_SET = dict(nlog=9, nlin=7, tlow=2e-4)          # run2_part1 settings; part 2 uses LIGHT below
LIGHT = dict(nlog=6, nlin=4, tlow=5e-4)


def a2_pair(P, i, j, rot, apex, delta, nlog=9, nlin=7, tlow=2e-4):
    tr = P.trace(i, j, rtol=1e-9, atol=1e-11)          # looser ODE: every used point is Newton-polished below
    if tr['adjacent']:                                       # use the common vertex itself as the apex
        n = P.n
        apex = P.verts[i] if j == (i + 1) % n else P.verts[j]
    t, a, b = tr['t'], tr['a'], tr['b']
    keep = np.ones(len(t), bool)
    if not tr['adjacent']:
        keep &= np.abs(np.sin((b - a) / 2)) > 1e-3          # stay away from the apex end (u = rho u = p)
    idx = np.where(keep & (t > 0.9 * tlow))[0]
    tt = t[idx]
    targets = np.geomspace(max(tt.min(), tlow), tt.max(), nlog)
    sel = set(idx[np.argmin(np.abs(np.log(tt[:, None]) - np.log(targets[None, :])), axis=0)].tolist())
    sel |= set(idx[np.linspace(0, len(idx) - 1, nlin).astype(int)].tolist())
    sel = sorted(sel)
    beta, zk = P.beta, P.zk
    out = dict(kind=tr['kind'], adjacent=bool(tr['adjacent']), nlev=len(sel), rsd_fail=0, levels=[])
    gmin, smin, chimin, zc_min, zc_max, resmax, aliasmax = np.inf, np.inf, np.inf, 99, 0, 0.0, 0.0
    for k in sel:
        C = circle_f(P, t[k])
        aliasmax = max(aliasmax, C['alias'])
        v = C['f']
        H = (v - apex) / (C['zeta'] * C['fp'])
        Lam = 1 + np.sum(beta[:, None] * zk[:, None] / (C['zeta'][None, :] - zk[:, None]), axis=0)
        chi = (1 - H * Lam).real
        E = outside_wedge(P, i, j, apex, v)
        s = np.sign(H.imag)
        nxt = np.roll(np.arange(C['N']), -1)
        zc = np.where(E & E[nxt] & (s != s[nxt]) & (s != 0))[0]
        # zero positions (linear interpolation) and chi there
        w = H.imag[zc] / (H.imag[zc] - H.imag[nxt[zc]])
        vz = v[zc] + w * (v[nxt[zc]] - v[zc])
        chiz = chi[zc] + w * (chi[nxt[zc]] - chi[zc])
        # lifted points
        # polish the traced point on this level: Newton in (a, b) for f(e^{t+ib}) - p = rot (f(e^{t+ia}) - p)
        ak, bk = a[k], b[k]
        for _ in range(10):
            za, zb = np.exp(t[k] + 1j * ak), np.exp(t[k] + 1j * bk)
            Fv = f_at(C, bk) - apex - rot * (f_at(C, ak) - apex)
            dFa = -rot * 1j * za * P.fprime(za)
            dFb = 1j * zb * P.fprime(zb)
            J = np.array([[dFa.real, dFb.real], [dFa.imag, dFb.imag]])
            da, db = np.linalg.solve(J, [-Fv.real, -Fv.imag])
            ak, bk = ak + da, bk + db
            if abs(da) + abs(db) < 1e-15:
                break
        out['polish_shift'] = max(out.get('polish_shift', 0.0), float(abs(ak - a[k]) + abs(bk - b[k])))
        zu, zw = np.exp(t[k] + 1j * ak), np.exp(t[k] + 1j * bk)
        u, uw = f_at(C, ak), f_at(C, bk)
        resmax = max(resmax, abs(uw - (apex + rot * (u - apex))) / (1 + abs(u)))
        Hu = (u - apex) / (zu * P.fprime(zu))
        Hw = (uw - apex) / (zw * P.fprime(zw))
        prod = Hu.imag * Hw.imag
        if not prod < 0:
            out['rsd_fail'] += 1
        sinu, sinw = abs(Hu.imag) / abs(Hu), abs(Hw.imag) / abs(Hw)
        if len(vz):
            gu = np.min(np.abs(np.angle((u - apex) / (vz - apex))))
            gw = np.min(np.abs(np.angle((uw - apex) / (vz - apex))))
        else:
            gu = gw = np.pi
        gap = min(gu, gw)
        gmin = min(gmin, gap)
        smin = min(smin, min(sinu, sinw) * (1 + np.exp(t[k])))
        if tr['adjacent']:
            zc_min, zc_max = min(zc_min, len(zc)), max(zc_max, len(zc))
            if len(zc):
                chimin = min(chimin, float(np.min(chiz)) * (1 + np.exp(t[k])))
        out['levels'].append([float(t[k]), float(gap), float(prod), int(len(zc)),
                              float(np.min(chiz)) if len(zc) else None])
    out.update(gap_min=float(gmin), sin_margin=float(smin), sin_margin_rel=float(smin / np.sin(delta)),
               chi_min_scaled=(float(chimin) if np.isfinite(chimin) else None),
               zeros_min=int(zc_min), zeros_max=int(zc_max), lift_res=float(resmax), alias=float(aliasmax))
    return out


# ----------------------------------------------------------------------------------------------- B
def b_pair(S, verts, i, j, nr=28, M=360, K=48):
    v = np.asarray(verts, complex)
    n = len(v)
    a_i, b_i = v[(i - 1) % n], v[i % n]
    a_j, b_j = v[(j - 1) % n], v[j % n]
    ei, ej = (b_i - a_i) / abs(b_i - a_i), (b_j - a_j) / abs(b_j - a_j)
    s_ = (np.conj(ej) * (a_j - a_i)).imag / (np.conj(ej) * ei).imag
    p = a_i + s_ * ei
    mi, mj = (a_i + b_i) / 2 - p, (a_j + b_j) / 2 - p
    ri, rj = mi / abs(mi), mj / abs(mj)
    delta = abs(np.angle(rj / ri))
    sg = np.sign(np.angle(rj / ri))
    diam = np.max(np.abs(v[:, None] - v[None, :]))
    radii = diam * np.geomspace(1e-4, 1.5e3, nr)
    th_arc = np.linspace(delta, 2 * np.pi, M + 2)[1:-1]
    phis = delta * (np.arange(K) + 0.5) / K
    th_w, th_u = 2 * delta - phis, 2 * np.pi - phis
    ths = np.concatenate([th_arc, th_w, th_u])
    rsd_fail, nroots, gmin, up_counts, nbad, nS = 0, 0, np.inf, [], 0, 0
    worst = None
    for r in radii:
        pts = p + r * ri * np.exp(1j * sg * ths)
        g, d = S.gg(pts)
        bad = S.last_res > 1e-10 * (1 + np.abs(pts))
        g = np.where(bad, np.nan, g)
        nbad += int(bad.sum())
        dth = (np.conj(d) * 1j * sg * (pts - p)).real          # d/dtheta g
        dth = np.where(bad, np.nan, dth)
        da, dw, du = dth[:M], dth[M:M + K], dth[M + K:]
        gw, gu = g[M:M + K], g[M + K:]
        # zeros of d_theta g on the arc
        ok = ~np.isnan(da)
        sa = np.sign(da)
        zi = np.where(ok[:-1] & ok[1:] & (sa[:-1] != sa[1:]))[0]
        thN = th_arc[zi] + (th_arc[zi + 1] - th_arc[zi]) * da[zi] / (da[zi] - da[zi + 1])
        up_counts.append(len(zi))
        # S on this circle
        D = gw - gu
        okd = ~np.isnan(D)
        sD = np.sign(D)
        ri_ = np.where(okd[:-1] & okd[1:] & (sD[:-1] != sD[1:]))[0]
        for q in ri_:
            nS += 1
            lam = D[q] / (D[q] - D[q + 1])
            dwq = dw[q] + lam * (dw[q + 1] - dw[q])
            duq = du[q] + lam * (du[q + 1] - du[q])
            tw = th_w[q] + lam * (th_w[q + 1] - th_w[q])
            tu = th_u[q] + lam * (th_u[q + 1] - th_u[q])
            if not dwq * duq < 0:
                rsd_fail += 1
            if len(thN):
                gap = min(np.min(np.abs(tw - thN)), np.min(np.abs(tu - thN)))
            else:
                gap = np.pi
            if gap < gmin:
                gmin, worst = gap, float(r / diam)
    return dict(rsd_fail=rsd_fail, nS=nS, gap_min=float(gmin), r_at_gap=worst,
                up_min=int(min(up_counts)), up_max=int(max(up_counts)), nbad=nbad, delta_B=float(delta))


# ----------------------------------------------------------------------------------------------- driver
def run(out, shard, nshard, nshapes, bevery=4, seed=20261128, start=0):
    fo = open(out, "a")
    t0 = time.time()
    for s in range(start + shard, nshapes, nshard):
        stratum = STRATA[s % len(STRATA)]
        rng = np.random.default_rng([seed, s])
        rec = dict(id=s, stratum=stratum, settings=A2_SET)
        try:
            P, verts, info, S = make_shape(stratum, rng)
            rec.update(info)
            rec['beta'] = P.beta.tolist()
            rec['theta'] = P.theta.tolist()
        except Exception as e:                                     # sampler / SC failure: record, skip
            rec['error'] = "shape: " + repr(e)[:200]
            fo.write(json.dumps(rec) + "\n"); fo.flush()
            continue
        doB = (s // len(STRATA)) % bevery == 0
        pairs = []
        for i, j, rot, apex, delta in hard_pairs(P):
            pr = dict(pair=[i, j], delta=float(delta))
            try:
                pr['A2'] = a2_pair(P, i, j, rot, apex, delta, **A2_SET)
            except Exception as e:
                pr['A2_error'] = repr(e)[:200]
            flag = ('A2' in pr) and (pr['A2']['rsd_fail'] > 0 or pr['A2']['gap_min'] < 0.02
                                     or (pr['A2']['adjacent'] and pr['A2']['zeros_max'] > 1))
            if doB or flag:
                try:
                    if S is None:
                        from scb import SCB
                        vv = np.array(P.verts)
                        S = SCB(vv)
                        verts = vv
                    pr['B'] = b_pair(S, verts, i, j)
                except Exception as e:
                    pr['B_error'] = repr(e)[:200]
            pairs.append(pr)
        rec['pairs'] = pairs
        rec['sec'] = round(time.time() - t0, 1)
        fo.write(json.dumps(rec) + "\n"); fo.flush()
    fo.close()


def selftest():
    from sc_ext import regular, kite
    import time as _t
    # FFT f against the quadrature f of sc_ext, several levels
    P = ExtPolygon([0.3, 0.75, 0.25, 0.7], [0.0, 1.4, 2.9, 4.4]) if False else None
    rng = np.random.default_rng(5)
    P, _, _, _ = make_shape("abq", rng)
    for t in [1e-4, 1e-3, 0.05, 1.0, 3.0]:
        C = circle_f(P, t)
        errs = []
        for ang in rng.uniform(0, 2 * np.pi, 4):
            errs.append(abs(f_at(C, ang) - P.f(np.exp(t + 1j * ang))))
        print(f"t={t:g} N={C['N']} alias={C['alias']:.1e} max|f_fft - f_quad|={max(errs):.2e}")
    for st in ["tri", "para", "abq", "generic", "flat", "thin"]:
        rng = np.random.default_rng(1)
        t1 = _t.time()
        P, verts, info, S = make_shape(st, rng)
        for i, j, rot, apex, delta in hard_pairs(P):
            r = a2_pair(P, i, j, rot, apex, delta)
            r.pop('levels')
            print(st, (i, j), f"delta/pi={delta/np.pi:.3f}", r)
            if S is None:
                from scb import SCB
                verts = np.array(P.verts); S = SCB(verts)
            print("   B", b_pair(S, verts, i, j))
        print("   sec", round(_t.time() - t1, 1))


if __name__ == "__main__":
    if sys.argv[1] == "selftest":
        selftest()
    else:
        if len(sys.argv) > 8 and sys.argv[8] == "light":
            A2_SET = LIGHT
        run(sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]),
            int(sys.argv[6]) if len(sys.argv) > 6 else 4, start=int(sys.argv[7]) if len(sys.argv) > 7 else 0)
