import os, runpy, numpy as np
g = runpy.run_path(os.path.join(os.path.dirname(os.path.abspath(__file__)), "biliary_solver_rebuild.py"))
solve=g["solve"]; R=g["R"]; LA=g["LA"]; qend=g["qend"]; ea=g["edges_a"]; ends=g["ends"]; N=g["N"]; outlet=g["outlet"]
import scipy.sparse as sp, scipy.sparse.linalg as spl
M=len(ea); at04=[k for k in range(N) if abs(R[k]-0.4)<1e-9]
par={b:(a,i) for i,(a,b) in enumerate(ea)}   # b = peripheral node, a = outlet-side node
def path(k):
    out=[]; n=k
    while n!=outlet:
        a,i=par[n]; out.append(i); n=a
    return out
paths={k:path(k) for k in ends}
def metrics(Rn):
    p,q,r,G=solve(Rn,LA,qend)
    vol_e=np.pi*r**2*LA
    tt=[sum(vol_e[i]/abs(q[i]) for i in paths[k]) for k in ends]
    # retrograde: outlet p=1, all endpoints p=0 (internal nodes free)
    B=sp.csr_matrix((np.r_[-np.ones(M),np.ones(M)],(np.r_[ea[:,1],ea[:,0]],np.r_[np.arange(M),np.arange(M)])),shape=(N,M))
    K=(B@sp.diags(G)@B.T).tocsc()
    fixed=set(ends)|{outlet}; free=[k for k in range(N) if k not in fixed]
    pr=np.zeros(N); pr[outlet]=1
    rhs=-K[free][:,[outlet]].toarray().ravel()
    pr[free]=spl.spsolve(K[free][:,free],rhs)
    qr=G*(pr[ea[:,0]]-pr[ea[:,1]])        # flow outlet-side -> periphery
    Qin=qr[[i for i,(a,b) in enumerate(ea) if a==outlet]].sum()
    fv=[Qin*sum(vol_e[i]/qr[i] for i in paths[k]) for k in ends]
    return dict(peak=p.max(), vol=vol_e.sum()*1e6, tmin=min(tt)/60, tmax=max(tt)/60,
                fmin=min(fv)*1e6, fmax=max(fv)*1e6, fmed=np.median(fv)*1e6)
b=metrics(R)
print("BASE", {k:round(v,3) for k,v in b.items()})
def with_end(v, nodes=at04):
    rr=R.copy(); rr[nodes]=v; return rr
print("SWEEP (16 floor nodes)")
for v in (0.20,0.25,0.30,0.40,0.50,0.65):
    m=metrics(with_end(v)); print(v, {k:round(x,3) for k,x in m.items()})
print("SWEEP (14 endpoints only)")
for v in (0.20,0.30,0.65):
    m=metrics(with_end(v,ends)); print(v, round(m["peak"],3), round(m["vol"],3))
# sampling uniform 0.2-0.65 on floor nodes
rng=np.random.default_rng(1); S=[]
for _ in range(1000):
    S.append(metrics(with_end(rng.uniform(0.20,0.65))))
for k in ("peak","vol","tmin","tmax","fmin","fmax"):
    a=np.array([s[k] for s in S]); print("U[0.2,0.65]",k, np.round(np.percentile(a,[5,50,95]),3))
# per-node independent uniform
S2=[]
for _ in range(1000):
    rr=R.copy(); rr[at04]=rng.uniform(0.20,0.65,len(at04)); S2.append(metrics(rr))
for k in ("peak","vol","tmax","fmax"):
    a=np.array([s[k] for s in S2]); print("indep U",k, np.round(np.percentile(a,[5,50,95]),3))
# break-even radius for peak 1 cmH2O = 98.07 Pa and for 10 percent of Ps (98 Pa is 1 cmH2O)
for target in (98.0665, 9.80665):
    lo,hi=0.01,0.4
    for _ in range(60):
        m=(lo+hi)/2
        if metrics(with_end(m))["peak"]>target: lo=m
        else: hi=m
    print("peak reaches",target,"Pa at floor radius %.4f mm"%m)
