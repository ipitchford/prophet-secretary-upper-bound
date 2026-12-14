"""Sparse schedule LP with several pre-arrival branches.
branches: list of lists of positions (scenarios attached to that branch's pre-arrival policy).
combos:   list of lists of (weight, branch, scenario index); each combo must satisfy dominance on its weighted sum.
Flows piecewise constant in time, uniform within rank cells. mid=True uses a second-order capacity rule (estimates);
mid=False uses endpoint capacities (every feasible point is then a genuine policy)."""
import numpy as np, scipy.sparse as sp
from scipy.optimize import linprog
def cells(spec=((0.8,0.02),(1.5,0.05),(4.0,0.25))):
    e=[0.0]
    for top,w in spec:
        while e[-1]<top-1e-12: e.append(round(e[-1]+w,10))
    return np.array(e)
class LP:
    def __init__(s): s.n=0; s.r=0; s.R=[];s.C=[];s.V=[];s.lo=[];s.hi=[];s.free=[]
    def var(s,m=1,free=False):
        i=np.arange(s.n,s.n+m); s.n+=m
        if free: s.free.extend(i)
        return i
    def add(s,cs,vs,l,h):
        s.R.extend([s.r]*len(cs)); s.C.extend(cs); s.V.extend(vs); s.lo.append(l); s.hi.append(h); s.r+=1
    def run(s,obj,method='highs'):
        A=sp.csr_matrix((s.V,(s.R,s.C)),shape=(s.r,s.n)); c=np.zeros(s.n); c[obj]=-1
        lo=np.array(s.lo);hi=np.array(s.hi); eq=lo==hi; ge=(~eq)&np.isfinite(lo); le=(~eq)&np.isfinite(hi)
        b=[(0,None)]*s.n
        for i in s.free: b[i]=(None,None)
        res=linprog(c,A_ub=sp.vstack([A[le],-A[ge]]),b_ub=np.concatenate([hi[le],-lo[ge]]),A_eq=A[eq],b_eq=lo[eq],bounds=b,method=method)
        return res
def build(branches,K=40,edges=None,mid=True,fixpre=None):
    edges=cells() if edges is None else edges
    R=len(edges)-1; w=np.diff(edges); D=1.0/K; P=LP(); g=P.var()[0]
    tw=[D*(1-k*D-D/2) for k in range(K)]
    B=[]
    for bi,zs in enumerate(branches):
        U=P.var(K+1); QU=P.var(K*R).reshape(K,R); Hpre=P.var(R+1)
        P.add([U[0]],[1.0],1,1); P.add([Hpre[0]],[1.0],0,0)
        for k in range(K):
            P.add([U[k+1],U[k]]+list(QU[k]),[1.0,-1.0]+[D]*R,0,0)
            for c in range(R):
                if mid: P.add([QU[k,c],U[k],U[k+1]],[1.0,-w[c]/2,-w[c]/2],-np.inf,0)
                else: P.add([QU[k,c],U[k+1]],[1.0,-w[c]],-np.inf,0)
        for c in range(R): P.add([Hpre[c+1],Hpre[c]]+list(QU[:,c]),[1.0,-1.0]+[-x for x in tw],0,0)
        if fixpre is not None and fixpre[bi] is not None:
            for k in range(K):
                for c in range(R): P.add([QU[k,c]],[1.0],fixpre[bi][k,c],fixpre[bi][k,c])
        sc=[]
        for z in zs:
            cz=R if np.isinf(z) else int(np.argmin(abs(edges-z))); assert np.isinf(z) or abs(edges[cz]-z)<1e-9
            J=P.var(K); V=P.var(K+1); SS=P.var(K*cz).reshape(K,cz); Hpost=P.var(cz+1); A=P.var()[0]
            P.add([V[0]],[1.0],0,0); P.add([Hpost[0]],[1.0],0,0)
            for k in range(K):
                if mid: P.add([J[k],U[k],U[k+1]],[1.0,-.5,-.5],-np.inf,0)
                else: P.add([J[k],U[k+1]],[1.0,-1.0],-np.inf,0)
                P.add([V[k+1],V[k],J[k]]+list(SS[k]),[1.0,-1.0,-D]+[D]*cz,0,0)
                for c in range(cz):
                    if mid: P.add([SS[k,c],V[k],V[k+1]],[1.0,-w[c]/2,-w[c]/2],-np.inf,0)
                    else:
                        P.add([SS[k,c],V[k]],[1.0,-w[c]],-np.inf,0); P.add([SS[k,c],V[k+1]],[1.0,-w[c]],-np.inf,0)
            for c in range(cz): P.add([Hpost[c+1],Hpost[c]]+list(SS[:,c]),[1.0,-1.0]+[-D]*K,0,0)
            P.add([A]+list(U)+list(J),[1.0]+[-D/2]+[-D]*(K-1)+[-D/2]+[D]*K,0,0)
            sc.append(dict(z=z,cz=cz,J=J,V=V,SS=SS,Hpost=Hpost,A=A))
        B.append(dict(U=U,QU=QU,Hpre=Hpre,sc=sc))
    return P,g,B,edges
def dominance(P,g,B,edges,combo,extra=None):
    """combo: list of (weight, branch, scenario). extra(rowid)->(cols,vals) appended to each row."""
    R=len(edges)-1; W=sum(x[0] for x in combo)
    def H(c,incl):
        cs=[];vs=[]
        for (wt,b,s),inc in zip(combo,incl):
            S=B[b]['sc'][s]; cs+=[B[b]['Hpre'][c],S['Hpost'][min(c,S['cz'])]]; vs+=[wt,wt]
            if inc: cs.append(S['A']); vs.append(wt)
        return cs,vs
    zs=[B[b]['sc'][s]['z'] for _,b,s in combo]
    for c in range(R):
        a,b_=edges[c],edges[c+1]
        bar=sum(wt for (wt,_,_),z in zip(combo,zs) if z>=b_-1e-9)
        incl=[z<=a+1e-9 for z in zs]; m=0.0 if c==0 else (a+b_)/2
        L=lambda p: W-bar*np.exp(-m)*(1-(p-m))
        e=extra(2*c) if extra else ([],[])
        if c>0 or bar<W-1e-12:
            cs,vs=H(c,incl); P.add(cs+[g]+e[0],vs+[-L(a)]+e[1],0,np.inf)
        e=extra(2*c+1) if extra else ([],[])
        cs,vs=H(c+1,incl); P.add(cs+[g]+e[0],vs+[-L(b_)]+e[1],0,np.inf)
        if bar<1e-12 and extra is None: return
    e=extra(2*R) if extra else ([],[])
    cs,vs=H(R,[bool(np.isfinite(z)) for z in zs]); P.add(cs+[g]+e[0],vs+[-W]+e[1],0,np.inf)   # an offer at position infinity never counts
def mixture(zs,lam,K=40,mid=True):
    P,g,B,e=build([list(zs)],K=K,mid=mid); dominance(P,g,B,e,[(l,0,i) for i,l in enumerate(lam)]); return -P.run(g).fun
def pair(z1,z2,K=40,mid=True,ret=False):
    """reference drawn from the law itself: branch 0 (ref z1) faces z1 and z2; branch 1 (ref z2) faces z2 and z1."""
    P,g,B,e=build([[z1,z2],[z2,z1]],K=K,mid=mid)
    dominance(P,g,B,e,[(1,0,0)]); dominance(P,g,B,e,[(1,1,0)]); dominance(P,g,B,e,[(1,0,1),(1,1,1)])
    res=P.run(g); return (-res.fun,res.x,B) if ret else -res.fun
if __name__=="__main__":
    import time; t=time.time()
    print("check single 0.4:",round(mixture([0.4],[1.0],K=60),6),f"{time.time()-t:.1f}s")
    print("check mix .36/.44:",round(mixture([0.36,0.44],[.5,.5],K=60),6),f"{time.time()-t:.1f}s")
    for z1,z2 in [(0.4,0.42),(0.36,0.44),(0.2,0.6),(0.1,1.0),(0.4,np.inf)]:
        print("pair",z1,z2, round(pair(z1,z2,K=40),6), f"{time.time()-t:.1f}s",flush=True)
