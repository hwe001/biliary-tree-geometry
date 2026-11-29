import re, numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spl
import os
D = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data", "exnode-exelem")

# ---- parse exnode
nodes = {}
cur = None; buf = []
for ln in open(D + r"\FLOW.exnode"):
    if ln.startswith("\\nGroup"):
        break
    if "\\nGroup" in ln:
        ln = ln.split("\\nGroup")[0]
        buf += [float(v) for v in ln.split()]
        continue
    if ln.startswith("Node:"):
        if cur is not None: nodes.setdefault(cur, buf)
        cur = int(ln.split()[1]); buf = []
    elif cur is not None and not ln.startswith(("Group", " #", " ")):
        buf += [float(v) for v in ln.split()]
if cur is not None: nodes.setdefault(cur, buf)
print("nodes", len(nodes), {len(v) for v in nodes.values()})

# ---- parse exelem
elems = []
L = open(D + r"\FLOW.exelem").read().splitlines()
i = 0
while i < len(L):
    if L[i].strip().startswith("Element:"):
        eid = int(L[i].split()[1])
        n = [int(v) for v in L[i + 2].split()]
        sf = [float(v) for v in L[i + 4].split()]
        elems.append((eid, n, sf)); i += 5
    else:
        i += 1
print("elems", len(elems))

ids = sorted(nodes); idx = {n: k for k, n in enumerate(ids)}
N = len(ids); M = len(elems)
X = np.array([[nodes[n][0], nodes[n][2], nodes[n][4]] for n in ids])
DX = np.array([[nodes[n][1], nodes[n][3], nodes[n][5]] for n in ids])
R = np.array([nodes[n][6] for n in ids])
FLOW = np.array([nodes[n][7] for n in ids])
SPD = np.array([nodes[n][8] for n in ids])

# ---- element geometry (Hermite arc length)
def hermite_len(x0, d0, x1, d1, k=200):
    s = np.linspace(0, 1, k + 1)[:, None]
    h = lambda a, b, c, e: (a * (2*s**3 - 3*s**2 + 1) + b * (s**3 - 2*s**2 + s)
                           + c * (-2*s**3 + 3*s**2) + e * (s**3 - s**2))
    dh = lambda a, b, c, e: (a * (6*s**2 - 6*s) + b * (3*s**2 - 4*s + 1)
                            + c * (-6*s**2 + 6*s) + e * (3*s**2 - 2*s))
    v = np.linalg.norm(dh(x0, d0, x1, d1), axis=1)
    return np.trapezoid(v, dx=1.0 / k)

mu = 1.5e-3; rho = 1000.0
edges = []
for eid, (a, b), sf in elems:
    ia, ib = idx[a], idx[b]
    # derivative scale factors sf[1], sf[3]
    La = hermite_len(X[ia], DX[ia] * sf[1], X[ib], DX[ib] * sf[3])
    Lc = np.linalg.norm(X[ib] - X[ia])
    edges.append((ia, ib, La, Lc))
edges_a = np.array([(e[0], e[1]) for e in edges])
LA = np.array([e[2] for e in edges]) * 1e-3
LC = np.array([e[3] for e in edges]) * 1e-3
print("tree length mm: hermite %.1f chord %.1f" % (LA.sum() * 1e3, LC.sum() * 1e3))
print("element chord mean/sd/min/max", LC.mean()*1e3, LC.std(ddof=1)*1e3, LC.min()*1e3, LC.max()*1e3)
print("radius mean/sd/min/max", R.mean(), R.std(ddof=1), R.min(), R.max())

# ---- orient toward outlet (element order is outlet -> periphery in file)
deg = np.zeros(N, int)
for a, b in edges_a: deg[a] += 1; deg[b] += 1
outlet = idx[8020]
print("deg-1 nodes", (deg == 1).sum(), "branching(>=3)", (deg >= 3).sum())
ends = [k for k in range(N) if deg[k] == 1 and k != outlet]
print("endpoints", len(ends))

def solve(radius_nodes, Lm, qend, mu=mu, reff="mean", edge_r=None):
    ra = radius_nodes[edges_a[:, 0]]; rb = radius_nodes[edges_a[:, 1]]
    if edge_r is not None: r = edge_r
    elif reff == "mean": r = 0.5 * (ra + rb)
    elif reff == "p4": r = (0.5 * (ra**4 + rb**4)) ** 0.25
    else: r = np.minimum(ra, rb)
    r = r * 1e-3
    G = np.pi * r**4 / (8 * mu * Lm)
    # B: column i, -1 at upstream (periphery), +1 at downstream (outlet side)
    # file order is (outlet-side node, peripheral node)
    up = edges_a[:, 1]; dn = edges_a[:, 0]
    B = sp.csr_matrix((np.r_[-np.ones(M), np.ones(M)], (np.r_[up, dn], np.r_[np.arange(M), np.arange(M)])), shape=(N, M))
    K = (B @ sp.diags(G) @ B.T).tocsc()
    f = np.zeros(N)       # net external inflow
    for k, q in qend.items(): f[k] += q
    f[outlet] -= sum(qend.values())
    free = [k for k in range(N) if k != outlet]
    # q = -G B^T p ; B q = -K p = -f?? derive: flow balance B q + f = 0 -> K p = f
    p = np.zeros(N)
    p[free] = spl.spsolve(K[free][:, free], f[free])
    q = -G * (B.T @ p)            # flow along up->dn is positive
    return p, q, r, G

qend = {k: FLOW[k] * 1e-9 / 60.0 for k in ends}   # uL/min -> m3/s  (1 uL = 1e-9 m3)
print("sum endpoint flow uL/min", sum(FLOW[k] for k in ends), "outlet", FLOW[outlet])
p, q, r, G = solve(R, LA, qend)
print("peak p Pa %.4f (%.5f cmH2O) ; mean over endpoints %.3f" % (p.max(), p.max() / 98.0665, np.mean([p[k] for k in ends])))
u = np.abs(q) / (np.pi * r**2)
Re = rho * u * 2 * r / mu
print("max u mm/s %.3f  max Re %.3f" % (u.max() * 1e3, Re.max()))
vol = (np.pi * r**2 * LA).sum()
print("tree volume mL %.3f" % (vol * 1e6))
print("L/r range", (LA / r).min(), (LA / r).max(), np.median(LA / r))

# Table 1 scenarios
def peak(**kw):
    radius = kw.get("radius", R); Lm = kw.get("Lm", LA); q_ = kw.get("q", qend)
    return solve(radius, Lm, q_, mu=kw.get("mu", mu), reff=kw.get("reff", "mean"))[0].max()
base = p.max()
print("chord", peak(Lm=LC), "p4", peak(reff="p4"), "min", peak(reff="min"))
print("mu1.0", peak(mu=1e-3), "mu3.0", peak(mu=3e-3))
print("0.5x flow", peak(q={k: v * .5 for k, v in qend.items()}))
s = 830 / 312.043
print("0.83 mL/min", peak(q={k: v * s for k, v in qend.items()}))
for re_ in (0.3, 0.5, 0.65):
    rr = R.copy(); rr[ends] = re_
    print("endpoint r", re_, peak(radius=rr))

# transit times (plug flow) from each endpoint to outlet
par = {}
for ei, (a, b) in enumerate(edges_a): par[b] = (a, ei)
tt = []
for k in ends:
    t = 0; n = k
    while n != outlet:
        a, ei = par[n]; t += np.pi * r[ei]**2 * LA[ei] / abs(q[ei]); n = a
    tt.append(t)
print("transit s min/max", min(tt), max(tt), "min", min(tt)/60, max(tt)/60)

