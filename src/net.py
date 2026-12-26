"""One network, two physical rules, each off, penalised or guaranteed.

q(s, b) = c + sum_k a_k * sigmoid(w_k s + v_k b + d_k),  a_k > 0,   s = scaled ln p, b = scaled 1/T.
a_k > 0 is no restriction while w_k, v_k are free, because sigmoid(-z) = 1 - sigmoid(z): any one-layer sigmoid network can be
written this way. The rules are then sign conditions on the input weights, in the same parametrisation:
  pressure rule     dq/ds >= 0  <=  w_k >= 0  (uptake does not fall with pressure)
  temperature rule  dq/db >= 0  <=  v_k >= 0  (uptake does not rise with temperature)
Where dq/ds > 0, the temperature rule is the same statement as an isosteric heat >= 0 (ideal gas).
The conditions are sufficient, not necessary, so the guaranteed models are a subset of all functions that obey the rules.
All functions are batched over a leading axis of seeds. NumPy in, torch inside, float64.
"""
import math
import torch

RULES = ("off", "pen", "hard")


def init(n_seeds, width, seed=0):
    """Same start for every cell: all weights positive, so every cell begins with a function that obeys both rules."""
    g = torch.Generator().manual_seed(seed)
    u = lambda lo, hi: lo + (hi - lo) * torch.rand(n_seeds, width, generator=g, dtype=torch.float64)
    return dict(la=torch.full((n_seeds, width), math.log(1.0 / width), dtype=torch.float64), w=u(0.3, 2.0), v=u(0.05, 1.0),
                d=u(-3.0, 3.0), c=torch.zeros(n_seeds, 1, dtype=torch.float64))


def weights(p, rule_p, rule_T):
    return (p["w"].abs() if rule_p == "hard" else p["w"]), (p["v"].abs() if rule_T == "hard" else p["v"])


def forward(p, s, b, rule_p="off", rule_T="off"):
    """Returns q, dq/ds, dq/db, each (seeds, points)."""
    w, v = weights(p, rule_p, rule_T)
    y = torch.sigmoid(w[..., None] * s + v[..., None] * b + p["d"][..., None])
    a = p["la"].exp()[..., None]
    g = a * y * (1 - y)
    return p["c"] + (a * y).sum(1), (g * w[..., None]).sum(1), (g * v[..., None]).sum(1)


def _jac(a, y, x1, x2, sw, sv):
    """Jacobian of q in (la, w, v, d, c): (batch, points, 4 width + 1)."""
    y1 = a * y * (1 - y)
    return torch.cat([a * y, y1 * x1 * sw, y1 * x2 * sv, y1, torch.ones_like(y[:, :1])], 1).transpose(1, 2)


def _jac_slope(a, y, u, x1, x2, sw, sv, wrt):
    """Jacobian of sum_k a_k y_k (1 - y_k) u_k, where u is w (wrt=0) or v (wrt=1)."""
    y1 = y * (1 - y)
    y2 = a * y1 * (1 - 2 * y) * u
    jw, jv = y2 * x1, y2 * x2
    if wrt == 0:
        jw = jw + a * y1
    else:
        jv = jv + a * y1
    return torch.cat([a * y1 * u, jw * sw, jv * sv, y2, torch.zeros_like(y[:, :1])], 1).transpose(1, 2)


def fit_cells(s, b, q, cells, width=8, lam=1.0, l2=1e-5, n_seeds=5, iters=200, colloc=None, seed=0, offset=True,
              start=None, gradient=False):
    """Levenberg-Marquardt for every (rule_p, rule_T) in cells and every seed at once.

    Loss = mean((q_model - q)^2) + l2 mean(w^2 + v^2) + lam mean(relu(-slope)^2) for each penalised rule, the penalty being
    taken on collocation points (no labels). Problems are independent: each has its own damping. Returns (parameters, data
    loss), each with leading axes (cells, seeds). offset=False fixes c = 0; with both rules guaranteed the model is then the
    classical multi-site Sips isotherm with van't Hoff affinities (one site per unit). start and gradient serve the tests.
    """
    T = lambda x: torch.as_tensor(x, dtype=torch.float64)
    s, b, q = T(s), T(b), T(q)
    nc, B, K = len(cells), len(cells) * n_seeds, width
    p0 = init(n_seeds, width, seed)
    th = torch.cat([p0[k] for k in ("la", "w", "v", "d", "c")], 1).repeat(nc, 1)
    if start is not None:
        th = torch.cat([start[k].reshape(B, -1) for k in ("la", "w", "v", "d", "c")], 1).clone()
    flag = lambda j, r: torch.tensor([c[j] == r for c in cells], dtype=torch.float64).repeat_interleave(n_seeds)[:, None]
    hp, hT, pp, pT = flag(0, "hard"), flag(1, "hard"), flag(0, "pen"), flag(1, "pen")
    pen = bool(pp.any() or pT.any())
    if pen:
        cs, cb = (T(x) for x in colloc)
        kc = math.sqrt(lam / len(cs))
    n, m = len(s), 4 * K + 1
    reg = torch.zeros(m, dtype=torch.float64)
    reg[K:3 * K] = l2 / K

    def system(th, jac):
        la, w, v, d, c = th[:, :K], th[:, K:2 * K], th[:, 2 * K:3 * K], th[:, 3 * K:4 * K], th[:, 4 * K:]
        sw = torch.where((hp > 0) & (w < 0), -1.0, 1.0).to(th)
        sv = torch.where((hT > 0) & (v < 0), -1.0, 1.0).to(th)
        we, ve, a = (w * sw)[..., None], (v * sv)[..., None], la.exp()[..., None]
        sw, sv = sw[..., None], sv[..., None]
        y = torch.sigmoid(we * s + ve * b + d[..., None])
        r = (c + (a * y).sum(1) - q) / math.sqrt(n)
        data = (r ** 2).sum(1)
        loss = data + (reg * th ** 2).sum(1)
        J, R = ([_jac(a, y, s, b, sw, sv) / math.sqrt(n)], [r]) if jac else (None, None)
        if pen:
            yc = torch.sigmoid(we * cs + ve * cb + d[..., None])
            for on, u, wrt in ((pp, we, 0), (pT, ve, 1)):
                slope = (a * yc * (1 - yc) * u).sum(1)
                rc = torch.relu(-slope) * on * kc
                loss = loss + (rc ** 2).sum(1)
                if jac:
                    act = (-(slope < 0).to(th) * on * kc)[..., None]
                    J.append(_jac_slope(a, yc, u, cs, cb, sw, sv, wrt) * act)
                    R.append(rc)
        if not jac:
            return data, loss, None, None
        J, R = torch.cat(J, 1), torch.cat(R, 1)
        if not offset:
            J[:, :, -1] = 0
        return data, loss, J.transpose(1, 2) @ J + torch.diag(reg), (J.transpose(1, 2) @ R[..., None])[..., 0] + reg * th

    mu = torch.full((B,), 1e-2, dtype=torch.float64)
    data, loss, H, g = system(th, True)
    if gradient:
        return loss.reshape(nc, n_seeds), 2 * g.reshape(nc, n_seeds, m)
    for _ in range(iters):
        D = torch.diagonal(H, dim1=1, dim2=2).clamp_min(1e-10)
        step = torch.linalg.solve(H + torch.diag_embed(mu[:, None] * D + 1e-12), g)
        new = th - step.clamp(-3, 3)
        _, l1, _, _ = system(new, False)
        ok = torch.isfinite(l1) & (l1 < loss)
        th = torch.where(ok[:, None], new, th)
        mu = torch.where(ok, mu / 3, mu * 4).clamp(1e-12, 1e10)
        data, loss, H, g = system(th, True)
    sh = lambda x: x.reshape(nc, n_seeds, -1)
    return dict(la=sh(th[:, :K]), w=sh(th[:, K:2 * K]), v=sh(th[:, 2 * K:3 * K]), d=sh(th[:, 3 * K:4 * K]), c=sh(th[:, 4 * K:])), data.reshape(nc, n_seeds)


def cell_params(p, i):
    return {k: x[i] for k, x in p.items()}
