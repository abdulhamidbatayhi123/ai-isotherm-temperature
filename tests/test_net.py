import itertools, sys, pathlib
import numpy as np, torch
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))
import net

def grid(n=25, r=4.0):
    s, b = np.meshgrid(np.linspace(-r, r, n), np.linspace(-r, r, n)); return torch.tensor(s.ravel()), torch.tensor(b.ravel())

def rnd(seed):   # arbitrary parameters, signs included
    g = torch.Generator().manual_seed(seed); return {k: 3 * torch.randn(x.shape, generator=g, dtype=torch.float64) for k, x in net.init(4, 6).items()}

def test_hard_rules_hold_for_any_parameters_and_only_the_chosen_one():
    s, b = grid(); broke_p = broke_T = False
    for k in range(20):
        p = rnd(k)
        assert (net.forward(p, s, b, "hard", "off")[1] >= 0).all() and (net.forward(p, s, b, "off", "hard")[2] >= 0).all()
        broke_p |= bool((net.forward(p, s, b, "off", "hard")[1] < 0).any()); broke_T |= bool((net.forward(p, s, b, "hard", "off")[2] < 0).any())
    assert broke_p and broke_T

def test_slopes_match_finite_differences():
    p = rnd(3); s, b = grid(7, 2.0); h = 1e-6
    for rp, rt in itertools.product(("off", "hard"), repeat=2):
        f = lambda s, b: net.forward(p, s, b, rp, rt)[0]
        _, ds, db = net.forward(p, s, b, rp, rt)
        assert torch.allclose(ds, (f(s + h, b) - f(s - h, b)) / (2 * h), atol=1e-7) and torch.allclose(db, (f(s, b + h) - f(s, b - h)) / (2 * h), atol=1e-7)

def test_positive_output_weights_lose_nothing():
    """A network with a negative output weight equals one with a positive weight and flipped inputs."""
    s, b = grid(); a, w, v, d = 0.7, 1.3, -0.4, 0.2; sg = torch.sigmoid
    assert torch.allclose(-a * sg(w * s + v * b + d), -a + a * sg(-w * s - v * b - d))

def test_every_cell_starts_from_the_same_function():
    p = net.init(3, 8, 1); s, b = grid(); q0 = net.forward(p, s, b)[0]
    assert all(torch.equal(net.forward(p, s, b, r, t)[0], q0) for r in net.RULES for t in net.RULES) and not torch.equal(q0[0], q0[1])

def langmuir(rev=False):
    lnp, T = np.meshgrid(np.linspace(-3, 3, 14), [280., 300., 320.]); lnp, T = lnp.ravel(), T.ravel()
    q = 1 / (1 + np.exp(-(lnp + (-1 if rev else 1) * 25000 / 8.314 * (1 / T - 1 / 300)))); return lnp / 2, (1 / T - 1 / 300) / 1.8e-4, q

CELLS = list(itertools.product(net.RULES, repeat=2))

def test_all_nine_cells_fit_a_langmuir_surface_and_reported_loss_is_true():
    s, b, q = langmuir(); p, L = net.fit_cells(s, b, q, CELLS, colloc=grid(10, 2.0))
    assert (L.min(1).values < 1e-5).all(), L.min(1)
    for i, (r, t) in enumerate(CELLS):
        q1 = net.forward(net.cell_params(p, i), torch.tensor(s), torch.tensor(b), r, t)[0]
        assert torch.allclose(((q1 - torch.tensor(q)) ** 2).mean(1), L[i], rtol=1e-6)

def test_rules_bind_when_the_data_break_them():
    s, b, q = langmuir(rev=True); p, L = net.fit_cells(s, b, q, CELLS, lam=100., colloc=grid(10, 2.0)); L = {c: x for c, x in zip(CELLS, L.min(1).values)}
    assert L["off", "hard"] > 50 * L["off", "off"] and L["off", "pen"] > 50 * L["off", "off"] and L["hard", "off"] < 1e-5

def test_result_of_a_cell_does_not_depend_on_its_neighbours():
    s, b, q = langmuir(); c = grid(10, 2.0)
    a = net.fit_cells(s, b, q, CELLS, colloc=c, iters=15)[1][4]; e = net.fit_cells(s, b, q, [CELLS[4]], colloc=c, iters=15)[1][0]
    assert torch.allclose(a, e, rtol=1e-6)

def test_solver_loss_and_gradient_match_an_independent_autograd_version_in_all_cells():
    s, b, q = langmuir(rev=True); cs, cb = grid(10, 2.0); lam, l2 = 0.7, 1e-2
    g0 = torch.Generator().manual_seed(5); p = {k: torch.randn(9, 3, *x.shape[1:], generator=g0, dtype=torch.float64).requires_grad_(True) for k, x in net.init(3, 6).items()}
    L, G = net.fit_cells(s, b, q, CELLS, width=6, lam=lam, l2=l2, n_seeds=3, colloc=(cs, cb), start={k: x.detach() for k, x in p.items()}, gradient=True)
    tot = []
    for i, (r, t) in enumerate(CELLS):
        c = net.cell_params(p, i); _, ds, db = net.forward(c, cs, cb, r, t)
        e = net.forward(c, torch.tensor(s), torch.tensor(b), r, t)[0] - torch.tensor(q)
        tot.append((e ** 2).mean(1) + l2 * (c["w"] ** 2 + c["v"] ** 2).mean(1) + lam * ((r == "pen") * torch.relu(-ds) ** 2 + (t == "pen") * torch.relu(-db) ** 2).mean(1))
    tot = torch.stack(tot); g = torch.cat(torch.autograd.grad(tot.sum(), [p[k] for k in ("la", "w", "v", "d", "c")]), -1)
    assert torch.allclose(L, tot, rtol=1e-10) and torch.allclose(G, g, rtol=1e-8, atol=1e-10)

def test_without_offset_the_guaranteed_cell_is_a_multisite_sips():
    s, b, q = langmuir(); p, L = net.fit_cells(s, b, q, [("hard", "hard")], width=2, offset=False); assert (p["c"] == 0).all() and L.min() < 1e-5
    c = {k: x[0, 0].numpy() for k, x in p.items()}; x = np.exp(np.abs(c["w"])[:, None] * s + np.abs(c["v"])[:, None] * b + c["d"][:, None])
    assert np.allclose((np.exp(c["la"])[:, None] * x / (1 + x)).sum(0), net.forward(net.cell_params(p, 0), torch.tensor(s), torch.tensor(b), "hard", "hard")[0][0])
