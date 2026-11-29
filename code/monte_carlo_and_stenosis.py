import os, runpy, numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spl
b = runpy.run_path(os.path.join(os.path.dirname(os.path.abspath(__file__)), "redistribution_model.py"))
solve=b["solve"]; R=b["R"]; LA=b["LA"]; qend=b["qend"]; ea=b["ea"]; ends=b["ends"]; N=b["N"]; outlet=b["outlet"]
paths=b["paths"]; eff_r=b["eff_r"]; calib=b["calib"]; redistribute=b["redistribute"]; br=b["br"]; subs=b["subs"]; Qtot=b["Qtot"]
M=len(ea); PS0=10*98.0665
print("=====OUT")
def core(Rn, er=None):
    er = eff_r(Rn) if er is None else er
    p,q,r,G=solve(Rn,LA,qend,edge_r=er)
    ve=np.pi*r**2*LA
    tt=[sum(ve[i]/abs(q[i]) for i in paths[k]) for k in ends]
    B=sp.csr_matrix((np.r_[-np.ones(M),np.ones(M)],(np.r_[ea[:,1],ea[:,0]],np.r_[np.arange(M),np.arange(M)])),shape=(N,M))
    K=(B@sp.diags(G)@B.T).tocsc(); fixed=set(ends)|{outlet}; free=[k for k in range(N) if k not in fixed]
    pr=np.zeros(N); pr[outlet]=1; pr[free]=spl.spsolve(K[free][:,free],-K[free][:,[outlet]].toarray().ravel())
    qr=G*(pr[ea[:,0]]-pr[ea[:,1]]); Qin=qr[[i for i,(a,c) in enumerate(ea) if a==outlet]].sum()
    fv=[Qin*sum(ve[i]/qr[i] for i in paths[k]) for k in ends]
    # trunk radius reduction for +1 cmH2O
    Rt=8*1.5e-3*LA[0]/(np.pi*(r[0]*1)**4); Rn_=Rt+98.0665/Qtot
    red=1-(Rt/Rn_)**0.25
    return dict(peak=p.max(), pend=np.mean([p[k] for k in ends]), vol=ve.sum()*1e6, tmin=min(tt)/60, tmax=max(tt)/60,
                fmin=min(fv)*1e6, fmax=max(fv)*1e6, red1=red*100)
rng=np.random.default_rng(2026)
keys=["peak","pend","vol","tmin","tmax","fmin","fmax","red1","tot90_8009","sh90_8009","sh95_8009"]
for sd in (0.1,0.2,0.3):
    rows=[]
    for _ in range(1000):
        Rn=np.maximum(R+rng.normal(0,sd,len(R)),0.15)
        m=core(Rn); rs=calib(Rn)
        t9,s9=b["branch_results"](Rn,br[0],0.90,rs); _,s95=b["branch_results"](Rn,br[0],0.95,rs)
        m.update(tot90_8009=t9*100, sh90_8009=s9*100, sh95_8009=s95*100); rows.append(m)
    print("SD",sd)
    for k in keys:
        a=np.array([r[k] for r in rows]); print("  %-10s mean %.3f  p5 %.3f  p50 %.3f  p95 %.3f"%(k,a.mean(),*np.percentile(a,[5,50,95])))
# baseline reference for the new keys
t9,s9=b["branch_results"](R,br[0],0.90); _,s95=b["branch_results"](R,br[0],0.95)
print("BASE",{k:round(float(v),3) for k,v in core(R).items()}, round(t9*100,1),round(s9*100,1),round(s95*100,1))
# ---- two-stenosis scenarios
er=eff_r(R); rs=calib(R); base=core(R)["peak"]
def scen(name, reds):
    e=er.copy()
    for i,x in reds.items(): e[i]*=1-x
    pk=solve(R,LA,qend,edge_r=e)[0].max()
    qe=redistribute(R,rs,e); tot=sum(qe.values())
    sh={ids_:sum(qe[k] for k in subs[i])/tot for ids_,i in zip((8009,8036),br)}
    print("%-34s peak %.3f Pa (%.4f cmH2O) | total flow %.1f%% | share 8009 %.1f%% 8036 %.1f%%"%(name,pk,pk/98.0665,tot/Qtot*100,sh[8009]*100,sh[8036]*100))
scen("baseline",{})
scen("trunk 75 + 8009 75",{0:.75,br[0]:.75})
scen("trunk 50 + 8009 90",{0:.5,br[0]:.9})
scen("trunk 90 + 8009 90",{0:.9,br[0]:.9})
scen("8009 90 + 8036 90",{br[0]:.9,br[1]:.9})
scen("trunk 75 + 8036 90",{0:.75,br[1]:.9})
scen("8009 95 + 8036 75",{br[0]:.95,br[1]:.75})
scen("trunk 95 only",{0:.95})
