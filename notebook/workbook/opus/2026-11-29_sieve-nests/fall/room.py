"""The round bubble let go above the modular floor (Claude Fable 5.2, Nov 29-30, 2026).

Law: GPT-6.2 Astra's funnel made wide. C_tt = div(c^2 grad C) - 3.24 C + 0.30 C^3 - 0.03 C^5, with c = Y / L, our whole U, nothing held.
     Lengths are the bubble's own (X = L x, Y = L y); x, y are the sheet's (0 <= x <= 1/2, floor the arc x^2 + y^2 = 1).
     With L = 64 the floor is 32 wide. Walls and floor are zero-stress in C (GPT-6.2 Astra's primary wall, 69df067), which is what
     the energy  E = int [ C_t^2 / 2 + c^2 |grad C|^2 / 2 + U(C) ] dX dY  gives when nothing is imposed.
Grid: ../sheet/horn.py's (it follows the floor), with the weights of this energy instead of the sheet's. Cells are square at
     height 1, side L / (2 nx). Above height yc the room is carried on as one column (only sound that does not vary across
     the room goes on up; the top row is one unknown, so anything that varies across is turned back there).
     top = 'mirror': that, with a sponge at the top of the column.  top = 'sponge': a sponge across the whole room below yc too.
Seed: ../round/'s calm round bubble (t = 3,000 there), laid down by hyperbolic distance from (xb, y0), at rest.
flat = True is the same grid with c = 1 everywhere: a flat room, to check the grid and the seed before any slope."""
import sys
from pathlib import Path
import numpy as np, scipy.sparse as sp
HERE = Path(__file__).resolve().parent
W2 = 1.6845 ** 2


def force(C): C2 = C * C; return C * (-3.24 + C2 * (0.30 - 0.03 * C2))
def U(C): C2 = C * C; return C2 * (1.62 + C2 * (-0.075 + 0.005 * C2))


def build(L, nx, yc, col_len, flat=False, floor='arc'):
    deta = 0.5 / nx; etac = np.log(yc); x = np.linspace(0, 0.5, nx + 1)
    bot = 0.5 * np.log(1 - x ** 2) if floor == 'arc' else np.zeros(nx + 1)      # floor = 'straight' (added for ../wall/): a level floor at height 1
    ny = int(np.ceil((etac - bot.min()) / deta))
    eta2 = bot[None, :] + (etac - bot[None, :]) * (np.arange(ny + 1) / ny)[:, None]
    Y = np.exp(eta2); Xg = np.broadcast_to(x[None, :], Y.shape)
    top = ny * (nx + 1); nh = int(np.ceil(col_len / deta)); eh = etac + deta * np.arange(nh + 1); n = top + 1 + nh
    def nid(i, j): return np.where(j == ny, top, j * (nx + 1) + i)
    I, J = np.meshgrid(np.arange(nx), np.arange(ny))
    corners = [(I, J), (I + 1, J), (I + 1, J + 1), (I, J + 1)]
    conn = np.stack([nid(i, j).ravel() for i, j in corners], 1)
    xe = np.stack([Xg[j, i].ravel() for i, j in corners], 1); ye = np.stack([Y[j, i].ravel() for i, j in corners], 1)
    ne = len(conn); Ke = np.zeros((ne, 4, 4)); Me = np.zeros((ne, 4)); g = 1 / np.sqrt(3)
    for a, b in ((-g, -g), (g, -g), (g, g), (-g, g)):
        N = np.array([(1 - a) * (1 - b), (1 + a) * (1 - b), (1 + a) * (1 + b), (1 - a) * (1 + b)]) / 4
        da = np.array([-(1 - b), (1 - b), (1 + b), -(1 + b)]) / 4; db = np.array([-(1 - a), -(1 + a), (1 + a), (1 - a)]) / 4
        xa, ya, xb, yb = xe @ da, ye @ da, xe @ db, ye @ db; det = xa * yb - ya * xb
        dx = (yb[:, None] * da[None, :] - ya[:, None] * db[None, :]) / det[:, None]
        dy = (-xb[:, None] * da[None, :] + xa[:, None] * db[None, :]) / det[:, None]
        c2 = np.ones(ne) if flat else (ye @ N) ** 2
        Ke += (det * c2)[:, None, None] * (dx[:, :, None] * dx[:, None, :] + dy[:, :, None] * dy[:, None, :])
        Me += L * L * det[:, None] * N[None, :]
    rows = np.repeat(conn, 4, axis=1).ravel(); cols = np.tile(conn, (1, 4)).ravel()
    K = sp.coo_matrix((Ke.ravel(), (rows, cols)), shape=(n, n)).tocsr()
    M = np.bincount(conn.ravel(), weights=Me.ravel(), minlength=n)
    # the column, width 1/2: C linear in eta on each cell
    k = np.arange(nh); a = eh[:-1]; E = np.exp(deta)
    kk = (0.5 * (np.exp(-a) - np.exp(-a - deta)) if flat else 0.5 * (np.exp(a + deta) - np.exp(a))) / deta ** 2
    i0 = top + k; i1 = top + k + 1
    K = K + sp.coo_matrix((np.r_[kk, kk, -kk, -kk], (np.r_[i0, i1, i0, i1], np.r_[i0, i1, i1, i0])), shape=(n, n)).tocsr()
    s1 = (E * (deta - 1) + 1) / deta ** 2; s0 = (E - 1) / deta - s1
    M += np.bincount(i0, weights=L * L * 0.5 * deta * np.exp(a) * s0, minlength=n) + np.bincount(i1, weights=L * L * 0.5 * deta * np.exp(a) * s1, minlength=n)
    y = np.r_[Y[:ny].ravel(), np.exp(eh)]; xs = np.r_[Xg[:ny].ravel(), np.full(nh + 1, 0.25)]
    return dict(K=K, M=M, n=n, top=top, eh=eh, nh=nh, ny=ny, nx=nx, y=y, x=xs, deta=deta)


def seed_round(m, L, xb, y0, flat=False, which='round_1.0_1.0.npz'):
    d = np.load(HERE.parent / 'round' / which); r, qr, pr = d['r'], d['q'], d['p']; x, y = m['x'], m['y']
    if flat: rho = L * np.hypot(x - xb, y - y0)
    else: rho = L * np.arccosh(1 + ((x - xb) ** 2 + (y - y0) ** 2) / (2 * y * y0))
    q = np.interp(rho, r, qr, right=0.0); p = np.interp(rho, r, pr, right=0.0); q[m['top']:] = 0; p[m['top']:] = 0
    return q, p


def run(L=64, nx=160, y0=1.3, xb=0.2, T=2700.0, yc=2.5, top='mirror', flat=False, rec=0.25, nwin=8, keep_below=1.7, seed=True, kick=None, save_state_at=(), watch=None, floor='arc', sponge_depth=0.35):
    m = build(L, nx, yc, 0.7, flat, floor); K, M, n, tp, x, y = m['K'], m['M'], m['n'], m['top'], m['x'], m['y']
    A = (sp.diags(1 / M) @ K).tocsr(); lam = abs(A).sum(1).max(); dt = min(0.05, 1.9 / np.sqrt(lam + 40.0)); nsteps = int(np.ceil(T / dt)); every = max(1, int(round(rec / dt)))
    c = np.ones(n) if flat else y
    sig = np.zeros(n); eh = m['eh']; sig[tp:] = 0.5 * np.clip((eh - eh[0] - 0.25) / 0.45, 0, 1) ** 2
    if top == 'sponge': sig[:tp] = 0.5 * np.clip((np.log(y[:tp]) - np.log(yc) + sponge_depth) / sponge_depth, 0, 1) ** 2
    damp = np.exp(-sig * dt)
    q, p = seed_round(m, L, xb, y0, flat) if seed else (np.zeros(n), np.zeros(n))
    if kick is not None: q, p = kick(m, q, p)
    low = np.nonzero(y[:tp] < keep_below)[0]; ex = np.zeros((nwin, len(low)), np.float32)
    Xn, Yn = L * x[:tp], L * y[:tp]; cn = c[:tp]; Mn = M[:tp]
    a = -(A @ q) + force(q); out = dict(t=[], bx=[], by=[], amp=[], qc=[], E12=[], E20=[], Etot=[], lost=[]); lost = 0.0; states = {}
    masks = {k: f(x[:tp], y[:tp], L) for k, f in (watch or {}).items()}; out.update({f'in_{k}': [] for k in masks}); out.update({f'cx_{k}': [] for k in masks})      # added after scoring: energy in named places
    for s in range(nsteps + 1):
        t = s * dt
        if s % every == 0:
            e = Mn * (0.5 * p[:tp] ** 2 + U(q[:tp])) - 0.5 * Mn * q[:tp] * (a[:tp] - force(q[:tp]))      # energy at each node: moving, U, and stretch
            w = p[:tp] ** 2 / W2 + q[:tp] ** 2; i = int(np.argmax(w)); d2 = ((Xn - Xn[i]) ** 2 + (Yn - Yn[i]) ** 2) / cn[i] ** 2
            near = d2 < 36.0; ww = Mn[near] * w[near]; xc = float((ww * x[:tp][near]).sum() / ww.sum()); ycn = float((ww * y[:tp][near]).sum() / ww.sum())
            cc = 1.0 if flat else ycn; d2 = ((Xn - L * xc) ** 2 + (Yn - L * ycn) ** 2) / cc ** 2
            ecol = 0.5 * M[tp:] * p[tp:] ** 2 + M[tp:] * U(q[tp:]) - 0.5 * M[tp:] * q[tp:] * (a[tp:] - force(q[tp:]))
            out['t'].append(t); out['bx'].append(xc); out['by'].append(ycn); out['amp'].append(float(np.sqrt(w[i]))); out['qc'].append(float(q[i]))
            out['E12'].append(float(e[d2 < 144.0].sum())); out['E20'].append(float(e[d2 < 400.0].sum())); out['Etot'].append(float(e.sum() + ecol.sum())); out['lost'].append(lost)
            for kk_, mk in masks.items(): em = np.abs(e[mk]); out[f'in_{kk_}'].append(float(e[mk].sum())); out[f'cx_{kk_}'].append(float((em * Xn[mk]).sum() / max(em.sum(), 1e-30)))
            k = min(nwin - 1, int(nwin * s / (nsteps + 1))); np.maximum(ex[k], np.sqrt(w[low]).astype(np.float32), out=ex[k])
        for ts in save_state_at:
            if abs(t - ts) < dt / 2: states[float(ts)] = (q.copy(), p.copy())
        p += 0.5 * dt * a; q += dt * p; a = -(A @ q) + force(q); p += 0.5 * dt * a
        if s % 20 == 0: lost += float(0.5 * (M * p * p * (1 - damp ** 40)).sum())     # what the sponges take, to within the step
        p *= damp
    res = {k: np.array(v) for k, v in out.items()}
    res.update(dt=dt, n=n, L=L, nx=nx, y0=y0, xb=xb, yc=yc, flat=flat, expo=ex, low=low, gx=x[:tp][low].astype(np.float32), gy=y[:tp][low].astype(np.float32), q_end=q, p_end=p)
    for ts, (qq, pp) in states.items(): res[f'q_{ts:.0f}'] = qq; res[f'p_{ts:.0f}'] = pp
    return res


if __name__ == '__main__':
    import time
    # Before the seal, no slope anywhere: the same grid with c = 1. The seed must sit still and keep its note.
    for nx in (160,):
        t0 = time.time(); r = run(L=64, nx=nx, y0=1.3, xb=0.2, T=300.0, flat=True)
        t, qc = r['t'], r['qc']; i = np.nonzero((qc[:-1] < 0) & (qc[1:] >= 0))[0]; tc = t[i] + (-qc[i]) / (qc[i + 1] - qc[i]) * (t[1] - t[0])
        print(f"flat room, {nx} across (cell {64 * 0.5 / nx:.3f}), {r['n']} unknowns, dt {r['dt']:.4f}, {time.time() - t0:.0f} s | energy within 12: {r['E12'][0]:.2f} -> {r['E12'][-1]:.2f}"
              f" | whole room {r['Etot'][0]:.2f} -> {r['Etot'][-1]:.2f} | note {2 * np.pi * (len(tc) - 1) / (tc[-1] - tc[0]):.5f} | swing {r['amp'][len(t) // 2:].max():.3f}"
              f" | centre moved {64 * np.hypot(r['bx'][-1] - r['bx'][0], r['by'][-1] - r['by'][0]):.3f}", flush=True)
