"""Independent spot check of the interpolated policy: direct evaluation (integrator ev.c, numpy interpolation, plain bisection)
of the symmetrised surplus at random pairs of positions and many ranks."""
import numpy as np,ctypes,os,sys
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from check import fends
lib=ctypes.CDLL(os.path.join(os.path.dirname(os.path.abspath(__file__)),'libev.so')); DP=ctypes.POINTER(ctypes.c_double)
lib.eval.restype=ctypes.c_double; lib.eval.argtypes=[ctypes.c_double]*3+[ctypes.c_int,DP,DP,ctypes.c_int,DP,DP]
d=np.load(sys.argv[1]); c=float(sys.argv[2]); nodes=d['nodes']; AC=d['AC']; RC=d['post']; q0=d['q0']; K=len(q0); BC=len(nodes)
fe=np.array(fends()); F=len(fe)-1; pos=np.where(np.isinf(nodes),4.0,nodes); fin=nodes[:-1]
def ev(pre,post,z,tau,p):
    pre=np.ascontiguousarray(pre);post=np.ascontiguousarray(post);p=np.ascontiguousarray(p,float);out=np.empty(len(p))
    A=lib.eval(1e9,min(z,1e9),tau,K,pre.ctypes.data_as(DP),post.ctypes.data_as(DP),len(p),p.ctypes.data_as(DP),out.ctypes.data_as(DP)); return out,A
def capbr(cap):
    i=int(np.searchsorted(fin,cap,side='left'))
    if np.isinf(cap) or i>=len(fin): return BC-1,BC-1,0.0
    if abs(fin[i]-cap)<1e-12 or i==0: return i,i,0.0
    return i-1,i,(cap-fin[i-1])/(fin[i]-fin[i-1])
def posbr(z):
    if z>=4.0: return BC-1,BC-1,0.0
    if z<pos[0]: return 0,1,0.0   # below the first node the policy uses the first node (as in check.py)
    i=int(np.searchsorted(pos,z,side='right'))-1; i=min(max(i,0),BC-2)
    return i,i+1,(z-pos[i])/(pos[i+1]-pos[i])
def Kfun(m,z,p):
    f=min(int(np.searchsorted(fe,m,side='right'))-1,F-1); cap=fe[f+1]; pre=np.minimum(q0,cap)
    a0,a1,ta=capbr(cap); b0,b1,tb=posbr(z)
    w=[((1-ta)*(1-tb),a0,b0),((1-ta)*tb,a0,b1),(ta*(1-tb),a1,b0),(ta*tb,a1,b1)]
    tgt=sum(x*AC[a,b] for x,a,b in w); post=sum(x*np.minimum(RC[a,b],min(z,1e9)) for x,a,b in w)
    if ev(pre,post,z,0.0,[1.0])[1]<=tgt: tau=0.0
    else:
        lo,hi=0.0,1.0
        for _ in range(50):
            mid=(lo+hi)/2
            if ev(pre,post,z,mid,[1.0])[1]>=tgt: lo=mid
            else: hi=mid
        tau=lo
    S,A=ev(pre,post,z,tau,p); cnt=(z<=p); return S+A*cnt, 1-np.exp(-p)*(~cnt)
rng=np.random.default_rng(int(sys.argv[3]) if len(sys.argv)>3 else 1); worst=(9,None); N=int(sys.argv[4]) if len(sys.argv)>4 else 3000
for it in range(N):
    m=rng.choice([rng.uniform(0,0.8),rng.uniform(0,4.5),rng.exponential(0.3),rng.uniform(0,0.05),np.inf],p=[.4,.2,.2,.15,.05])
    z=abs(m+rng.normal(0,0.01)) if (np.isfinite(m) and rng.random()<0.25) else rng.choice([rng.uniform(0,0.8),rng.uniform(0,4.5),rng.uniform(0,0.05),np.inf],p=[.5,.25,.15,.1])
    finp=[x for x in (m,z) if np.isfinite(x)]
    p=np.unique(np.concatenate([rng.uniform(0,1,40),rng.uniform(0,5,15),np.geomspace(1e-6,0.1,12),finp,[x*(1-1e-13) for x in finp],[x+rng.uniform(0,0.02) for x in finp],[50.0]]))
    h1,t1=Kfun(m,z,p); h2,t2=Kfun(z,m,p); r=(h1+h2)/(t1+t2); i=int(np.argmin(r))
    if r[i]<worst[0]: worst=(r[i],(m,z,p[i]))
print(f"{N} random pairs of positions, about 80 ranks each: smallest ratio of achieved to target probability {worst[0]:.5f} (claimed constant {c}) at (reference, position, rank) = {tuple(round(float(x),6) for x in worst[1])}")
