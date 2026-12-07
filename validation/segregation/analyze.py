# Interfacial distribution coefficient k' from in.seg runs (compare: White et al., JAP 51, 738 (1980), Table II:
# k' = 0.7 for Sb at ~2.7 m/s, 0.4 for Bi at ~4.5 m/s, 1.0 for As at ~4.5 m/s).
# usage: python analyze.py <tag> [<tag> ...]      tag = <pot>_<X>_<T>K_s<seed>; runs of the same pot/X/T are pooled.
# Per run: grown distance per interface d(t) = (Ncryst(t) - Ncryst(0.5 ps)) / (2 A n_cryst) -> velocity v.
# An X atom freezes when >= half of its neighbours within 4 A are crystalline, for good (last crossing).
# Cumulative number of frozen X vs d is fitted with the integral of the Tiller initial transient
#   x_s(d)/x0 = 1 - (1-k) exp(-d/lam),   lam = D/(k v),  x0 = NX / N_liquid(0),
# over d where >= LREM of liquid per side is left (no final transient). D (liquid X diffusivity) from the X MSD
# gives a second, 1-parameter fit with lam = D/(k v).  -> segregation_<tags>.png + printed table.
import sys, numpy as np, matplotlib.pyplot as plt
from scipy.optimize import curve_fit, brentq

LREM, FRZ, LAG = 50.0, 0.5, 10          # A of liquid left per side; frozen fraction; MSD lag in frames (0.5 ps each)

def info(tag):
    w = open(f"info_{tag}.txt").read().split()
    return {w[i]: float(w[i + 1]) for i in range(0, len(w) - 1, 2)}

def read_x(tag):
    fr = []
    with open(f"X_{tag}.dump") as f:
        while f.readline():
            step = int(f.readline()); f.readline(); n = int(f.readline())
            for _ in range(5): f.readline()
            fr.append((step, np.array([f.readline().split() for _ in range(n)], float)))
    order = np.argsort(fr[0][1][:, 0])
    ids = fr[0][1][order, 0]
    steps = np.array([s for s, _ in fr])
    a = np.stack([d[np.argsort(d[:, 0])] for _, d in fr])        # frame, atom, (id type xu yu zu nncr nn ap)
    assert (a[:, :, 0] == ids).all()
    return steps, a

def run(tag):
    I = info(tag)
    g = np.loadtxt(f"grow_{tag}.dat")
    t, Nc = g[:, 0] * 1e-3, g[:, 4]                                  # ps, crystalline atoms
    ok = t > 0
    t, Nc = t[ok], Nc[ok]
    A, n = I["A"], I["ncryst"]
    d = (Nc - Nc[0]) / (2 * A * n)                                    # A per interface
    Lrem = (I["N"] - Nc) / (2 * A * n)
    fc = Nc / I["N"]
    m = (fc > fc[0] + 0.1) & (fc < 0.9)
    v = np.polyfit(t[m], d[m], 1)[0] * 100 if m.sum() > 2 else np.nan   # A/ps -> m/s
    steps, a = read_x(tag)
    tx = steps * 1e-3
    frac = np.where(a[:, :, 6] > 0, a[:, :, 5] / np.maximum(a[:, :, 6], 1), 0)
    froz = frac >= FRZ
    dX, liq_end = [], 0
    for j in range(froz.shape[1]):
        if not froz[-1, j]:
            liq_end += 1; continue
        k = np.where(~froz[:, j])[0]
        tf = tx[k[-1] + 1] if len(k) else tx[0]
        dX.append(np.interp(tf, t, d))
    dX = np.sort(dX)
    # liquid X diffusivity: displacements over LAG frames with the atom liquid (frac < 0.1) throughout
    r = a[:, :, 2:5]
    liq = frac < 0.1
    win = np.array([liq[i:i + LAG + 1].all(0) for i in range(len(tx) - LAG)], bool).reshape(-1, r.shape[1])
    dr2 = ((r[LAG:] - r[:-LAG]) ** 2).sum(-1)[win] if len(win) else np.array([])
    D = dr2.mean() / (6 * LAG * (tx[1] - tx[0])) * 1e-4 if dr2.size else np.nan   # A^2/ps -> cm^2/s
    dmax = np.interp(-LREM, -Lrem, d) if Lrem[-1] < LREM else d[-1]
    x0 = I["NX"] / (I["N"] - I["Ncryst0"])
    return dict(tag=tag, I=I, t=t, d=d, v=v, dX=dX, nliq=liq_end, D=D, dmax=dmax, pref=x0 * 2 * A * n, NX=int(I["NX"]))

def F(d, k, lam):                                                     # cumulative frozen X per (x0 * 2 A n)
    return d - (1 - k) * lam * (1 - np.exp(-d / lam))

def fit(R, lamfix=None):
    xs, ys, pre = [], [], []
    for R_ in R:
        x = R_["dX"][R_["dX"] <= R_["dmax"]]
        xs.append(x); ys.append(np.arange(1, len(x) + 1)); pre.append(np.full(len(x), R_["pref"]))
    x, y, p = map(np.concatenate, (xs, ys, pre))
    if lamfix is None:
        f = lambda X, k, lam: p * F(X, k, lam)
        (k, lam), cov = curve_fit(f, x, y, p0=(0.5, 30.0), bounds=([1e-4, 1.0], [1.0, 1e4]))
        return k, lam, np.sqrt(np.diag(cov))
    f = lambda X, k: p * F(X, k, lamfix(k))
    (k,), cov = curve_fit(f, x, y, p0=(0.5,), bounds=([1e-3], [1.0]))
    return k, lamfix(k), np.sqrt(np.diag(cov))

tags = sys.argv[1:]
R = [run(t) for t in tags]
groups = {}
for R_ in R:
    groups.setdefault(R_["tag"].rsplit("_s", 1)[0], []).append(R_)
fig, ax = plt.subplots(1, 3, figsize=(11, 3.4))
print(f"{'group':22s} {'runs':>4s} {'NX':>4s} {'v m/s':>6s} {'D cm2/s':>9s} {'k(2par)':>13s} {'lam A':>7s} {'k(D)':>13s} {'lam=D/kv':>8s} {'liq@end':>7s}")
for gi, (gname, G) in enumerate(groups.items()):
    c = f"C{gi}"
    v = np.nanmean([g["v"] for g in G]); D = np.nanmean([g["D"] for g in G])
    k2, l2, e2 = fit(G)
    lamD = lambda k: D * 1e4 / (k * v * 1e-2)                        # cm^2/s -> A^2/ps, m/s -> A/ps
    try:
        k1, l1, e1 = fit(G, lamD)
    except Exception:
        k1, l1, e1 = np.nan, np.nan, [np.nan]
    print(f"{gname:22s} {len(G):4d} {sum(g['NX'] for g in G):4d} {v:6.2f} {D:9.2e} {k2:6.3f}±{e2[0]:5.3f} {l2:7.1f} {k1:6.3f}±{e1[0]:5.3f} {l1:8.1f} {sum(g['nliq'] for g in G):7d}")
    for j, g in enumerate(G):
        ax[0].plot(g["t"], g["d"] / 10, color=c, label=gname if j == 0 else None)
        y = np.arange(1, len(g["dX"]) + 1) / g["pref"]
        ax[1].step(g["dX"] / 10, y / 10, where="post", color=c, alpha=0.6)
        ax[1].axvline(g["dmax"] / 10, color=c, ls=":", lw=0.8)
    dd = np.linspace(0, max(g["dmax"] for g in G), 200)
    ax[1].plot(dd / 10, F(dd, k2, l2) / 10, color=c, lw=2, ls="--", label=f"k'={k2:.2f}")
    x = np.concatenate([g["dX"][g["dX"] <= g["dmax"]] for g in G])
    h, e = np.histogram(x, bins=np.linspace(0, dd[-1], 9))
    pre = sum(g["pref"] for g in G)
    ax[2].errorbar(0.5 * (e[1:] + e[:-1]) / 10, h / (pre * np.diff(e)), yerr=np.sqrt(np.maximum(h, 1)) / (pre * np.diff(e)), fmt="o", color=c)
    ax[2].plot(dd / 10, 1 - (1 - k2) * np.exp(-dd / l2), color=c, ls="--")
dd = np.linspace(0, ax[1].get_xlim()[1] * 10, 50)
ax[1].plot(dd / 10, dd / 10, "k:", lw=0.8, label="k'=1")
ax[0].set(xlabel="t (ps)", ylabel="grown per interface (nm)")
ax[1].set(xlabel="grown per interface d (nm)", ylabel="frozen X / (x$_0$ 2A n) (nm)")
ax[2].set(xlabel="d (nm)", ylabel="x$_s$/x$_0$", ylim=(0, 1.3))
ax[0].legend(fontsize=7); ax[1].legend(fontsize=7)
fig.tight_layout()
fig.savefig("segregation_" + "+".join(groups) + ".png", dpi=150)
