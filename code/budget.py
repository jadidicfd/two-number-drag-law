
"""Energy balance of the flow through a periodic voxel cell: the pressure drop from the body force, and the same drag from the exact relation,
R = 1 + <S_v:S_v>/<S_0:S_0> + <S':S'>/<S_0:S_0>. S is the strain rate; <2 S:S> = <|grad u|^2> in a periodic cell with no-slip walls.
All parts come from the same run, with the fluctuations averaged in time."""
import ctypes, numpy as np, os, time, json, sys
HERE=os.path.dirname(os.path.abspath(__file__))
L=ctypes.CDLL(HERE+'/lbm_budget.so'); fp=np.ctypeslib.ndpointer(np.float32,flags='C'); dp=np.ctypeslib.ndpointer(np.float64,flags='C'); I=ctypes.c_int; D=ctypes.c_double
L.steps.argtypes=[fp,fp,fp,I,I,I,I,D,D,D,I]; L.steps.restype=None; L.budget.argtypes=[fp,fp,fp,I,I,I,D,D,D,I,dp]; L.budget.restype=D
CX=np.array([0,1,-1,0,0,0,0,1,-1,1,-1,1,-1,1,-1,0,0,0,0]);CY=np.array([0,0,0,1,-1,0,0,1,-1,-1,1,0,0,0,0,1,-1,1,-1]);CZ=np.array([0,0,0,0,0,1,-1,0,0,0,0,1,-1,-1,1,1,-1,-1,1]); WT=np.array([1/3]+[1/18]*6+[1/36]*12)
SW=np.array([1,1,1,2,2,2.])
class Run:
    def __init__(s,solid):
        s.solid=solid; s.n=n=solid.shape; s.fl=np.zeros([a+2 for a in n],np.float32); s.fl[1:-1,1:-1,1:-1]=~solid; s.f=np.zeros((19,)+s.fl.shape,np.float32); s.h=np.zeros_like(s.f); s.V=solid.size; s.w=np.zeros((10,)+n,np.float32)
    def go(s,k,G,nu,cs=0.,inert=1): k+=k%2; L.steps(s.f,s.h,s.fl,*s.n,k,G,nu,cs,inert); return k
    def sample(s,G,nu,cs=0.,inert=1,acc=None):
        if acc is None: acc=np.zeros((19,)+s.n)
        return L.budget(s.f,s.fl,s.w,*s.n,G,nu,cs,inert,acc),acc
    def start(s,u):
        s.f[:]=0
        for i in range(19): s.f[i,1:-1,1:-1,1:-1]=3*WT[i]*(CX[i]*u[0]+CY[i]*u[1]+CZ[i]*u[2])
def dd(a,b): return (SW[:,None]*(a*b).reshape(6,-1)).sum()/a[0].size
def stokes(solid,tol=2e-6):
    r=Run(solid); nu=1/6; G=1e-6; prev=0
    for it in range(400):
        r.go(500,G,nu,0.,0); U,a=r.sample(G,nu,0.,0)
        if abs(U-prev)<tol*abs(U) and it>3: break
        prev=U
    N=solid.size**(1/3); return dict(u=a[:3]/U,S=a[3:9]/U*N,SF=a[9:15]/U*N,K=nu*U/G/N**2,D0=dd(a[3:9],a[9:15])*2*nu/(G*U),steps=(it+1)*500)
def inertial(solid,st,Re,R0,cells=1,peak=.18,cs=0.,spin=8,avg=10,every=40,start=None,keep=None):
    """solid, st: one cell and its Stokes flow; the box holds cells^3 of them. The body force is adjusted every `every` steps so that the flow rate stays at Re = U N/nu.
    R0: first guess of the drag ratio (sets the first force only). start: velocity field over its mean (else the Stokes flow with a small disturbance).
    spin, avg: flow-through times of one cell before and during averaging. peak: largest lattice velocity of the start field.
    Every part of the dissipation is the product of the stress (strain rate from the populations) and the velocity gradient (central differences).
    R_mom and R_fd use one of the two alone; they lie above and below and meet on a fine grid."""
    N=solid.size**(1/3); tl=lambda a:np.tile(a,(1,)*(a.ndim-3)+(cells,)*3); box=tl(solid); u0=tl(st['u']) if start is None else start; pk=np.sqrt((u0**2).sum(0)).max(); U0=peak/pk; nu=U0*N/Re; G=nu*U0*R0/(st['K']*N*N); r=Run(box); u=u0*U0*(~box)
    if start is None:
        g=np.random.default_rng(0); X=np.meshgrid(*[2*np.pi*np.arange(n)/n for n in box.shape],indexing='ij')
        for c in range(3): p,q=[d for d in range(3) if d!=c]; u[c]=u[c]+.02*U0*np.sin(X[p]+g.uniform(0,6))*np.sin(X[q]+g.uniform(0,6))*(~box)
    r.start(u); T=N/U0; t0=time.time(); done=0; steady=False; phi=(~box).mean(); Up=float(u[0].mean()); fc=lambda G:G*st['K']*N*N/(nu*U0); hist=[]; Us=[]
    def step(G,Up,acc=None):
        k=r.go(every,G,nu,cs); U,a=r.sample(G,nu,cs,1,acc); return k,U,max(G-(U-Up)/(phi*k)+(U0-U)/(phi*k*8),0.)
    n=int(avg*T/every); nT=int(T/every)
    for i in range(int(spin*T/every)):
        k,U,G2=step(G,Up); done+=k; Up=U; G=.7*G+.3*G2; hist.append(fc(G)); Us.append(U/U0)
        if not np.isfinite(U) or U>10*U0: return dict(mode='diverged',hist=hist)
        if i>3*nT and np.ptp(hist[-2*nT:])<2e-4*hist[-1] and abs(U/U0-1)<1e-4: steady=True; break
    acc=np.zeros((19,)+box.shape); us=[]; Gs=[]; n=1 if steady else n
    for i in range(n):
        k,U,G2=step(G,Up,acc); done+=k; us.append(U); Gs.append(G*U); Up=U; G=G if steady else .7*G+.3*G2
    a=acc/n; U=np.mean(us); q=N/U; Gm=np.mean(Gs)/U; Sm,Sf=a[3:9]*q,a[9:15]*q; mm,ff,mf=[a[i]*q*q for i in (15,16,17)]; s0,s1=tl(st['S']),tl(st['SF']); d0=dd(s0,s1); Vm,Vf=Sm-s0,Sf-s1
    dens=lambda p,s:(SW[:,None,None,None]*(p*s)).sum(0); fr=np.array(Gs)/U*st['K']*N*N/(nu*U)
    out=dict(mode='steady' if steady else 'averaged',Re=U*N/nu,R=Gm*st['K']*N*N/(nu*U),R_total=mf.mean()/d0+a[18].mean()*q*q/nu/d0,mean_flow=dd(Vm,Vf)/d0,cross=(dd(Vm,s1)+dd(s0,Vf))/d0,fluctuation=(mf.mean()-dd(Sm,Sf))/d0,
        model=a[18].mean()*q*q/nu/d0,R_mom=mm.mean()/dd(s0,s0),R_fd=ff.mean()/dd(s1,s1),K=st['K'],D0=st['D0'],N=round(N),cells=cells,steps=done,seconds=time.time()-t0,peak=float(np.sqrt((a[:3]**2).sum(0)).max()*3**.5),
        R_first=float(np.mean(fr[:max(1,n//2)])),R_second=float(np.mean(fr[n//2:])),U_rms=float(np.std(us))/U,smag=cs,avg_turnovers=0 if steady else avg)
    out['R_exact']=1+out['mean_flow']+out['fluctuation']+out['model']; out={k:(float(v) if isinstance(v,np.floating) else v) for k,v in out.items()}; out['hist']=[round(float(v),4) for v in (hist+list(fr))[::4]]
    M=solid.shape[0]; fold=lambda q:q.reshape(q.shape[:-3]+(cells,solid.shape[0],cells,solid.shape[1],cells,solid.shape[2])).mean((-6,-4,-2))
    if keep: r.sample(G,nu,cs); np.savez_compressed(keep,u=fold(a[:3]/U).astype(np.float32),inst=(r.w[:3]/U).astype(np.float32),mean_part=fold(dens(Vm,Vf)/d0).astype(np.float32),fluct_part=fold((mf-dens(Sm,Sf))/d0).astype(np.float32),solid=solid)
    return out
