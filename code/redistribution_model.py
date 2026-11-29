import os, runpy, numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spl
g = runpy.run_path(os.path.join(os.path.dirname(os.path.abspath(__file__)), "biliary_solver_rebuild.py"))
solve=g["solve"]; R=g["R"]; LA=g["LA"]; qend=g["qend"]; ea=g["edges_a"]; ends=g["ends"]; N=g["N"]; outlet=g["outlet"]; ids=g["ids"]; idx=g["idx"]
M=len(ea); par={b:(a,i) for i,(a,b) in enumerate(ea)}
def path(k):
    o=[]; n=k
    while n!=outlet: a,i=par[n]; o.append(i); n=a
    return o
paths={k:path(k) for k in ends}
Qtot=sum(qend.values()); PS=10*98.0665
def eff_r(Rn): return 0.5*(Rn[ea[:,0]]+Rn[ea[:,1]])
# ---- redistribution (secretory-pressure) model
def calib(Rn):
    p=solve(Rn,LA,qend)[0]
    return {k:(PS-p[k])/qend[k] for k in ends}      # endpoint resistance
def redistribute(Rn,rs,edge_r):
    p0,q0,r,G=solve(Rn,LA,qend,edge_r=edge_r)       # for G only
    B=sp.csr_matrix((np.r_[-np.ones(M),np.ones(M)],(np.r_[ea[:,1],ea[:,0]],np.r_[np.arange(M),np.arange(M)])),shape=(N,M))
    K=(B@sp.diags(G)@B.T).tolil(); f=np.zeros(N)
    for k in ends: K[k,k]+=1/rs[k]; f[k]+=PS/rs[k]
    free=[k for k in range(N) if k!=outlet]; K=K.tocsc()
    p=np.zeros(N); p[free]=spl.spsolve(K[free][:,free],f[free])
    qe={k:(PS-p[k])/rs[k] for k in ends}
    return qe
# identify the two main branches below first bifurcation (node 8011)
n8011=idx[8011]
br=[i for i,(a,b) in enumerate(ea) if a==n8011]
print("branch edges (peripheral node ids):",[ids[ea[i][1]] for i in br], "trunk edge 0:", ids[ea[0][0]],ids[ea[0][1]])
def subtree_ends(edge):
    node=ea[edge][1]; out=[]
    for k in ends:
        if node in [ea[i][1] for i in paths[k]]: out.append(k)
    return out
subs={i:subtree_ends(i) for i in br}
def branch_results(Rn, ei, red, rs=None):
    er=eff_r(Rn); rs=rs or calib(Rn)
    e=er.copy(); e[ei]*=1-red
    qe=redistribute(Rn,rs,e); tot=sum(qe.values())
    share=sum(qe[k] for k in subs[ei])/tot if tot>0 else np.nan
    return tot/Qtot, share
print("Redistribution baseline check (Ps=10):")
for ei in br:
    print(" branch peripheral node",ids[ea[ei][1]],"endpoints",len(subs[ei]),"baseline share",round(sum(qend[k] for k in subs[ei])/Qtot,3))
    for red in (0.75,0.9,0.95,0.99):
        t,s=branch_results(R,ei,red); print("   red",red,"total %.3f share %.3f"%(t,s))
er=eff_r(R); rs=calib(R)
for red in (.75,.9,.95):
    e=er.copy(); e[0]*=1-red; qe=redistribute(R,rs,e); print("trunk",red,"total %.3f"%(sum(qe.values())/Qtot))
for ps in (5,20):
    PSsave=PS; PS=ps*98.0665; rs2=calib(R)
    out=[]
    for ei in br[:1]:
        e=er.copy(); e[ei]*=0.05; qe=redistribute(R,rs2,e); out.append(sum(qe.values())/Qtot)
    e=er.copy(); e[0]*=0.05; qe=redistribute(R,rs2,e); out.append(sum(qe.values())/Qtot)
    print("Ps",ps,"branch95 total, trunk95 total",np.round(out,3)); PS=PSsave
