"""Four ways to answer "where on the network was this defect?".

1. ``raw_gps``      - interpolate the GPS fixes in time. The naive baseline.
2. ``snap``         - snap each GPS fix to the nearest track, interpolate, snap again.
3. ``hmm``          - hidden Markov model map matching (Newson & Krumm, 2009): pick the
                      sequence of track positions that best explains the GPS fixes *and*
                      the distance the wheels travelled between them. Between fixes the
                      position is advanced along the matched track by odometry.
4. ``hmm_kalman``   - HMM for which track, then a Kalman filter + RTS smoother along that
                      track fusing every odometry step with GPS, and estimating the
                      odometer's scale error. Designed for offline processing of a run.

Every method returns, per defect, an estimated position (x, y) and the track edge.
"""

from __future__ import annotations

import numpy as np

from .network import Loc, Network, Path, _cumlen
from .simulate import Run


# ----------------------------------------------------------------- baselines
def _interp_fixes(run: Run, t_query: float) -> np.ndarray:
    ok = run.has_fix
    tt, g = run.t[ok], run.gps[ok]
    return np.array([np.interp(t_query, tt, g[:, 0]), np.interp(t_query, tt, g[:, 1])])


def raw_gps(net: Network, run: Run) -> list[dict]:
    out = []
    for d in run.defects:
        p = _interp_fixes(run, d["t"])
        loc, _ = net.nearest(p)
        out.append({"xy": p, "edge": loc.edge})
    return out


def snap(net: Network, run: Run) -> list[dict]:
    ok = np.flatnonzero(run.has_fix)
    snapped = np.array([net.point(net.nearest(run.gps[i])[0]) for i in ok])
    tt = run.t[ok]
    out = []
    for d in run.defects:
        p = np.array([np.interp(d["t"], tt, snapped[:, 0]), np.interp(d["t"], tt, snapped[:, 1])])
        loc, _ = net.nearest(p)
        out.append({"xy": net.point(loc), "edge": loc.edge})
    return out


# ----------------------------------------------------------------- HMM map matching
def hmm_match(net: Network, run: Run, sigma: float = 6.0, beta: float = 8.0,
              radius: float = 60.0, k: int = 6, every: int = 1) -> tuple[np.ndarray, list[Loc]]:
    """Viterbi over candidate track positions for each GPS fix.

    Emission: Gaussian in the distance from the fix to the candidate.
    Transition: exponential in |network distance - odometry distance|, so jumping to a
    parallel track (which needs a long detour through a junction) is heavily penalised.
    """
    idx = np.flatnonzero(run.has_fix)[::every]
    cands = [net.candidates(run.gps[i], radius=radius, k=k) for i in idx]

    score = np.array([-0.5 * (dist / sigma) ** 2 for _, dist in cands[0]])
    back: list[np.ndarray] = []
    for step in range(1, len(idx)):
        d_odo = run.odo[idx[step]] - run.odo[idx[step - 1]]
        prev, cur = cands[step - 1], cands[step]
        trans = np.empty((len(prev), len(cur)))
        for a, (la, _) in enumerate(prev):
            for b, (lb, _) in enumerate(cur):
                dn = net.net_distance(la, lb)
                # allow ~3% odometry error before penalising
                trans[a, b] = -max(abs(dn - d_odo) - 0.03 * d_odo, 0.0) / beta
        emis = np.array([-0.5 * (dist / sigma) ** 2 for _, dist in cur])
        total = score[:, None] + trans
        back.append(total.argmax(0))
        score = total.max(0) + emis

    best = [int(score.argmax())]
    for bp in reversed(back):
        best.append(int(bp[best[-1]]))
    best.reverse()
    return idx, [cands[i][j][0] for i, j in enumerate(best)]


def matched_route(net: Network, locs: list[Loc]) -> tuple[Path, np.ndarray]:
    """Stitch the matched positions into one path; return it and each fix's arc length on it."""
    pieces, s_at, total = [], [0.0], 0.0
    for a, b in zip(locs[:-1], locs[1:], strict=False):
        p = net.path(a, b)
        pieces.append(p)
        total += p.length
        s_at.append(total)
    coords = np.concatenate([p.coords for p in pieces])
    edge = np.concatenate([p.edge for p in pieces])
    edge_s = np.concatenate([p.edge_s for p in pieces])
    path = Path(coords, _cumlen(coords), edge, edge_s)
    return path, np.array(s_at)


def hmm(net: Network, run: Run, **kw) -> list[dict]:
    idx, locs = hmm_match(net, run, **kw)
    path, s_fix = matched_route(net, locs)
    odo_fix = run.odo[idx]
    out = []
    for d in run.defects:
        j = int(np.clip(np.searchsorted(odo_fix, d["odo"]) - 1, 0, len(idx) - 2))
        # advance from the previous fix by odometry, rescaled to the matched path length
        span_odo = odo_fix[j + 1] - odo_fix[j]
        span_path = s_fix[j + 1] - s_fix[j]
        frac = 0.0 if span_odo <= 0 else (d["odo"] - odo_fix[j]) / span_odo
        s = s_fix[j] + np.clip(frac, 0, 1) * span_path
        loc = path.loc(s)
        out.append({"xy": path.xy(s), "edge": loc.edge})
    return out


# ----------------------------------------------------------------- Kalman fusion
def kalman_smooth(odo_inc: np.ndarray, z: np.ndarray, r: float, q_s: float = 0.05,
                  q_b: float = 1e-7, p0_b: float = 0.02**2, gate: float = 4.0, max_reject: int = 3):
    """1-D along-track Kalman filter + Rauch-Tung-Striebel smoother.

    State x = [s, b]: along-track position and odometer scale error.
    Predict: s += (1 + b) * odo_increment.  Measure: z = s + noise (NaN = no fix).
    Returns smoothed s and b for every step.

    Outliers are gated out. If ``max_reject`` measurements in a row are rejected, the
    along-track coordinate itself has jumped (e.g. the matched path took a detour), so
    the filter restarts from the measurement and the smoother never runs across the jump.
    """
    n = len(odo_inc)
    x = np.zeros((n, 2))
    P = np.zeros((n, 2, 2))
    xp = np.zeros((n, 2))
    Pp = np.zeros((n, 2, 2))
    F_all = np.zeros((n, 2, 2))
    H = np.array([[1.0, 0.0]])

    xk = np.array([z[0] if np.isfinite(z[0]) else 0.0, 0.0])
    Pk = np.diag([r**2 if np.isfinite(z[0]) else 1e4, p0_b])
    restart = np.zeros(n, bool)
    rejected = 0
    for i in range(n):
        if i > 0:
            F = np.array([[1.0, odo_inc[i]], [0.0, 1.0]])
            Q = np.diag([q_s * max(odo_inc[i], 0.0) + 1e-6, q_b * max(odo_inc[i], 0.0)])
            xk = np.array([xk[0] + (1 + xk[1]) * odo_inc[i], xk[1]])
            Pk = F @ Pk @ F.T + Q
            F_all[i] = F
        xp[i], Pp[i] = xk, Pk
        if np.isfinite(z[i]):
            S = (H @ Pk @ H.T)[0, 0] + r**2
            innov = z[i] - xk[0]
            if abs(innov) / np.sqrt(S) < gate:
                K = (Pk @ H.T)[:, 0] / S
                xk = xk + K * innov
                Pk = (np.eye(2) - np.outer(K, H[0])) @ Pk
                rejected = 0
            else:
                rejected += 1
                if rejected >= max_reject:
                    xk = np.array([z[i], xk[1]])
                    Pk = np.diag([r**2, max(Pk[1, 1], p0_b)])
                    restart[i] = True
                    rejected = 0
        x[i], P[i] = xk, Pk

    xs = x.copy()
    for i in range(n - 2, -1, -1):
        if restart[i + 1]:
            continue  # segment boundary: keep the filtered estimate
        F = F_all[i + 1]
        C = P[i] @ F.T @ np.linalg.inv(Pp[i + 1])
        xs[i] = x[i] + C @ (xs[i + 1] - xp[i + 1])
    return xs[:, 0], xs[:, 1]


def hmm_kalman(net: Network, run: Run, r: float = 5.0, **kw) -> list[dict]:
    idx, locs = hmm_match(net, run, **kw)
    path, s_fix = matched_route(net, locs)

    # along-track measurement at each step: the GPS fix projected onto the matched path
    z = np.full(len(run.t), np.nan)
    z[idx] = s_fix
    # refine with the actual GPS projection near each matched point (keeps along-track noise
    # in the measurement rather than the snapped candidate's discretisation)
    seg_a, seg_b = path.coords[:-1], path.coords[1:]
    d = seg_b - seg_a
    len2 = np.maximum((d * d).sum(1), 1e-12)
    for i, s0 in zip(idx, s_fix, strict=False):
        window = (path.cum[:-1] > s0 - 150) & (path.cum[:-1] < s0 + 150)
        if not window.any():
            continue
        p = run.gps[i]
        t = np.clip(((p - seg_a[window]) * d[window]).sum(1) / len2[window], 0, 1)
        foot = seg_a[window] + t[:, None] * d[window]
        j = int(np.argmin(np.linalg.norm(p - foot, axis=1)))
        z[i] = path.cum[:-1][window][j] + t[j] * np.sqrt(len2[window][j])

    odo_inc = np.diff(run.odo, prepend=run.odo[0])
    s_hat, _ = kalman_smooth(odo_inc, z, r=r)
    out = []
    for dft in run.defects:
        s = float(np.interp(dft["t"], run.t, s_hat))
        loc = path.loc(s)
        out.append({"xy": path.xy(s), "edge": loc.edge})
    return out


METHODS = {
    "raw_gps": raw_gps,
    "snap": snap,
    "hmm": hmm,
    "hmm_kalman": hmm_kalman,
}
