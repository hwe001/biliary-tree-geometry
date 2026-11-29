import os, runpy, numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spl
b = runpy.run_path(os.path.join(os.path.dirname(os.path.abspath(__file__)), "redistribution_model.py"))
solve=b["solve"]; R=b["R"]; LA=b["LA"]; qend=b["qend"]; ea=b["ea"]; ends=b["ends"]; N=b["N"]; outlet=b["outlet"]; X=b["g"]["X"]
paths=b["paths"]; eff_r=b["eff_r"]; br=b["br"]; subs=b["subs"]; Qtot=b["Qtot"]; M=len(ea)
CM=98.0665; PS0=10*CM; rho=1000.0; mu0=1.5e-3
print("=====OUT")
er0=eff_r(R)
p0,q0,r0,G0=solve(R,LA,qend,edge_r=er0); base=p0.max()
# ---------- 1. sub-resolved classification
pix=0.646
sub=er0<pix; Rres=8*mu0*LA/(np.pi*(er0*1e-3)**4)
kpk=max(ends,key=lambda k:p0[k]); pth=paths[kpk]
dp=Rres*np.abs(q0)
print("1) elements with mean radius < 1 px (0.646 mm):",sub.sum(),"of",M)
print("   length share %.1f%%  volume share %.1f%%  resistance share %.1f%%"%(100*LA[sub].sum()/LA.sum(),100*(np.pi*(er0*1e-3)**2*LA)[sub].sum()/(np.pi*(er0*1e-3)**2*LA).sum(),100*Rres[sub].sum()/Rres.sum()))
print("   path to peak endpoint: %d elements, %.1f%% of its drop in sub-resolved ones"%(len(pth),100*dp[[i for i in pth if sub[i]]].sum()/dp[pth].sum()))
print("   nodes with radius < 0.646:",(R<pix).sum(),"of",N, "; elements with r<0.8:",(er0<0.8).sum())
# ---------- 2. hydrostatic effect
def redis_src(rs,edge_r,src):
    p_,q_,r_,G=solve(R,LA,qend,edge_r=edge_r)
    B=sp.csr_matrix((np.r_[-np.ones(M),np.ones(M)],(np.r_[ea[:,1],ea[:,0]],np.r_[np.arange(M),np.arange(M)])),shape=(N,M))
    K=(B@sp.diags(G)@B.T).tolil(); f=np.zeros(N)
    for k in ends: K[k,k]+=1/rs[k]; f[k]+=src[k]/rs[k]
    free=[k for k in range(N) if k!=outlet]; K=K.tocsc(); p=np.zeros(N); p[free]=spl.spsolve(K[free][:,free],f[free])
    return {k:(src[k]-p[k])/rs[k] for k in ends}
print("2) hydrostatic (axes of the stored coordinates; scanner orientation of the vertical is unknown)")
for ax,nm in enumerate("xyz"):
    ext=X[:,ax].max()-X[:,ax].min()
    for sgn in (1,-1):
        h=sgn*(X[:,ax]-X[outlet,ax])*1e-3          # m, height above outlet
        src={k:PS0+rho*9.81*h[k] for k in ends}
        rs={k:(src[k]-p0[k])/qend[k] for k in ends}   # recalibrated with gravity
        e=er0.copy(); e[br[0]]*=0.05; t_b=sum(redis_src(rs,e,src).values())/Qtot
        e=er0.copy(); e[0]*=0.05; t_t=sum(redis_src(rs,e,src).values())/Qtot
        e=er0.copy(); e[br[0]]*=0.05; qe=redis_src(rs,e,src); sh=sum(qe[k] for k in subs[br[0]])/sum(qe.values())
        # not recalibrated (calibrated without gravity), baseline shift
        rs0={k:(PS0-p0[k])/qend[k] for k in ends}
        qb=redis_src(rs0,er0,src); shift=max(abs(qb[k]/qend[k]-1) for k in ends)*100
        print("   %s%s: height range %+.0f..%+.0f mm (rho g h up to %.2f cmH2O) | recal: branch95 total %.3f share %.3f, trunk95 total %.3f | uncalibrated baseline max endpoint flow change %.0f%%"%(
            "+" if sgn>0 else "-",nm,h.min()*1e3,h.max()*1e3,rho*9.81*abs(h).max()/CM,t_b,sh,t_t,shift))
# ---------- 3. compliance (radius strain beta per cmH2O)
def solve_comp(beta,red=0.0,stenosed_compliant=True,edge0=None):
    e0=er0.copy() if edge0 is None else edge0.copy()
    if red: e0[0]*=1-red
    e=e0.copy()
    for _ in range(300):
        p,q,r,G=solve(R,LA,qend,edge_r=e)
        pm=0.5*(p[ea[:,0]]+p[ea[:,1]])
        # pressure at element midpoint above outlet is transmural pressure
        en=e0*(1+beta*pm/CM)
        if not stenosed_compliant: en[0]=e0[0]
        if np.max(np.abs(en-e))<1e-10: break
        e=0.5*e+0.5*en
    return p.max(), e
print("3) wall compliance, radius strain beta per cmH2O (assumed parameter)")
for beta in (0.005,0.02,0.05):
    pb,_=solve_comp(beta)
    row=[]
    for red in (0.90,0.95):
        row.append((solve_comp(beta,red,False)[0],solve_comp(beta,red,True)[0]))
    # threshold: reduction giving +1 cmH2O above compliant baseline, stenosed segment rigid / compliant
    th=[]
    for sc in (False,True):
        lo,hi=0.5,0.995
        for _ in range(40):
            m=(lo+hi)/2
            if solve_comp(beta,m,sc)[0]-pb<CM: lo=m
            else: hi=m
        th.append(m*100)
    print("   beta %.3f: baseline %.4f Pa | 90%%: rigid-stenosis %.1f / all-compliant %.1f Pa | 95%%: %.1f / %.1f Pa | +1 cmH2O threshold %.1f%% (stenosis rigid) %.1f%% (compliant)"%(beta,pb,row[0][0],row[0][1],row[1][0],row[1][1],th[0],th[1]))
print("   rigid reference: 90%%: 58.7 Pa, 95%%: 931.9 Pa, threshold 91.2%%")
# ---------- 4. non-Newtonian (Carreau, assumed parameters bounded by 1.0-3.0 mPa.s)
gam=4*np.abs(q0)/(np.pi*(er0*1e-3)**3)
print("4) wall shear rate 4Q/(pi r^3): min %.2f max %.2f s^-1 (median %.2f)"%(gam.min(),gam.max(),np.median(gam)))
def carreau(g,mu0_,muinf,lam,n): return muinf+(mu0_-muinf)*(1+(lam*g)**2)**((n-1)/2)
for (m0,minf,lam,n) in ((3e-3,1e-3,1.0,0.5),(3e-3,1e-3,10.0,0.5),(3e-3,1.5e-3,1.0,0.5)):
    mu_e=np.full(M,1.5e-3)
    for _ in range(100):
        G=np.pi*(er0*1e-3)**4/(8*mu_e*LA)
        p,q,r,_g=solve(R,LA,qend,edge_r=er0,mu=1.0)    # placeholder to get geometry
        # solve with element-wise viscosity: scale lengths (R ∝ mu*L) -> use effective length
        p,q,r,_g=solve(R,LA*mu_e/mu0,qend,edge_r=er0)
        g=4*np.abs(q)/(np.pi*(er0*1e-3)**3); new=carreau(g,m0,minf,lam,n)
        if np.max(np.abs(new-mu_e))<1e-9: break
        mu_e=0.5*mu_e+0.5*new
    print("   Carreau mu0=%.1f muinf=%.1f lambda=%g n=%.1f: peak %.3f Pa (constant 1.0/1.5/3.0 mPa.s: 0.318/0.477/0.955)"%(m0*1e3,minf*1e3,lam,n,p.max()))
# ---------- 5. inertia / unsteadiness along each path
u=np.abs(q0)/(np.pi*(er0*1e-3)**2)
print("5) max dynamic pressure rho u^2/2 = %.2e Pa (%.2f%% of baseline)"%(0.5*rho*u.max()**2,100*0.5*rho*u.max()**2/base))
w=2*np.pi*0.25
inert=[sum(rho*LA[i]*abs(q0[i])/(np.pi*(er0[i]*1e-3)**2) for i in paths[k]) for k in ends]
print("   inertial pressure for +-50%% flow oscillation at 0.25 Hz: max over paths %.2e Pa (%.1f%% of baseline)"%(0.5*w*max(inert),100*0.5*w*max(inert)/base))
rt=er0[0]*1e-3; print("   Womersley number trunk at 0.25 Hz: %.2f ; at 0.05 Hz: %.2f"%(rt*np.sqrt(w*rho/mu0),rt*np.sqrt(2*np.pi*0.05*rho/mu0)))
Re=rho*u*2*er0*1e-3/mu0; Le=0.06*Re*2*er0*1e-3
print("   entrance length / element length: max %.3f"%np.max(Le/LA))
# ---------- 6. elliptical cross-section
for k in (1.25,1.5,2.0,3.0): print("6) axis ratio",k,"resistance ratio vs equal-area circle %.3f"%((k*k+1)/(2*k)))
