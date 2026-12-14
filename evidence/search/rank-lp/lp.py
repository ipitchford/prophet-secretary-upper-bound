"""Exact schedule LP: one distinguished offer at stream-rank position zeta (law Lambda), homogeneous Poisson stream.
Flows are piecewise constant in time and uniform within rank cells; states are piecewise linear, so every feasible
point is a genuine randomised policy. Dominance is imposed through tangent lines of the concave target on each cell,
which is sufficient on the whole cell. Hence the LP value is a true guarantee (up to solver tolerance).
mode 'mix'  : policy may depend on Lambda; dominance against gamma*(1-exp(-p)*Lambda(p,inf]).
mode 'point': one pre-arrival policy; dominance for every listed position separately."""
import numpy as np, scipy.sparse as sp
from scipy.optimize import linprog
def cells(spec=((0.8,0.02),(1.5,0.05),(4.0,0.25))):
    e=[0.0]
    for top,w in spec:
        while e[-1]<top-1e-12: e.append(round(e[-1]+w,10))
    return np.array(e)
def solve(zetas,lam=None,mode='mix',K=100,edges=None,ret=False,fixU=None,mid=False,psi=None,psim=None):
    edges=cells() if edges is None else edges
    R=len(edges)-1; w=np.diff(edges); D=1.0/K; S_=len(zetas)
    lam=np.ones(S_)/S_ if lam is None else np.asarray(lam,float)
    cz=[R if np.isinf(z) else int(np.argmin(abs(edges-z))) for z in zetas]
    for z,c in zip(zetas,cz): assert np.isinf(z) or abs(edges[c]-z)<1e-9
    n=0
    def blk(m):
        nonlocal n; i=np.arange(n,n+m); n+=m; return i
    g=blk(1)[0]; U=blk(K+1); QU=blk(K*R).reshape(K,R)
    J=[blk(K) for _ in zetas]; V=[blk(K+1) for _ in zetas]; SS=[blk(K*c).reshape(K,c) for c in cz]
    nm=0 if psi is None else len(psi[0]); KAP=blk((2*R+1)*nm).reshape(2*R+1,nm) if mode=='slice' else None
    rows=[];cols=[];vals=[];lo=[];hi=[];r=0
    def add(cs,vs,l,h):
        nonlocal r
        rows.extend([r]*len(cs)); cols.extend(cs); vals.extend(vs); lo.append(l); hi.append(h); r+=1
    add([U[0]],[1.0],1,1)
    for k in range(K):
        add([U[k+1],U[k]]+list(QU[k]),[1.0,-1.0]+[D]*R,0,0)
        for c in range(R):
            if mid: add([QU[k,c],U[k],U[k+1]],[1.0,-w[c]/2,-w[c]/2],-np.inf,0)
            else: add([QU[k,c],U[k+1]],[1.0,-w[c]],-np.inf,0)
    for s in range(S_):
        add([V[s][0]],[1.0],0,0)
        for k in range(K):
            if mid: add([J[s][k],U[k],U[k+1]],[1.0,-0.5,-0.5],-np.inf,0)
            else: add([J[s][k],U[k+1]],[1.0,-1.0],-np.inf,0)
            add([V[s][k+1],V[s][k],J[s][k]]+list(SS[s][k]),[1.0,-1.0,-D]+[D]*cz[s],0,0)
            for c in range(cz[s]):
                if mid: add([SS[s][k,c],V[s][k],V[s][k+1]],[1.0,-w[c]/2,-w[c]/2],-np.inf,0)
                else:
                    add([SS[s][k,c],V[s][k]],[1.0,-w[c]],-np.inf,0); add([SS[s][k,c],V[s][k+1]],[1.0,-w[c]],-np.inf,0)
    tw=[D*(1-k*D-D/2) for k in range(K)]
    def Hcoef(c,wts,incl):
        """coefficients of pre(c)+sum_s wts[s]*(post_s(c)+incl[s]*item_s) at rank edges[c]"""
        cs=[];vs=[]
        for cc in range(c): cs.extend(QU[:,cc]); vs.extend(tw)
        for s in range(S_):
            if wts[s]==0: continue
            for cc in range(min(c,cz[s])): cs.extend(SS[s][:,cc]); vs.extend([wts[s]*D]*K)
            if incl[s]:
                cs+=list(U)+list(J[s]); vs+=[wts[s]*x for x in ([D/2]+[D]*(K-1)+[D/2]+[-D]*K)]
        return cs,vs
    def dominance(wts,sc=None):
        def extra(row):
            if sc is None: return [],[]
            return list(KAP[row]),[-(psi[sc][j]-psim[j]) for j in range(nm)]
        for c in range(R):
            a,b=edges[c],edges[c+1]
            bar=sum(wts[s] for s in range(S_) if zetas[s]>=b-1e-9)
            incl=[zetas[s]<=a+1e-9 for s in range(S_)]
            m=0.0 if c==0 else (a+b)/2
            L=lambda p: 1-bar*np.exp(-m)*(1-(p-m))
            if c>0 or bar<1-1e-12:
                cs,vs=Hcoef(c,wts,incl); e1,e2=extra(2*c); add(cs+[g]+e1,vs+[-L(a)]+e2,0,np.inf)
            cs,vs=Hcoef(c+1,wts,incl); e1,e2=extra(2*c+1); add(cs+[g]+e1,vs+[-L(b)]+e2,0,np.inf)
            if bar<1e-12 and sc is None: return
        cs,vs=Hcoef(R,wts,[True]*S_); e1,e2=extra(2*R); add(cs+[g]+e1,vs+[-1.0]+e2,0,np.inf)
    if mode=='point':
        for s in range(S_): dominance([1.0 if j==s else 0.0 for j in range(S_)])
    elif mode=='slice':
        for s in range(S_): dominance([1.0 if j==s else 0.0 for j in range(S_)],sc=s)
    else: dominance(list(lam))
    if fixU is not None:
        for k in range(K+1): add([U[k]],[1.0],fixU[k],fixU[k])
    A=sp.csr_matrix((vals,(rows,cols)),shape=(r,n)); cost=np.zeros(n); cost[g]=-1
    bnds=[(0,None)]*n
    if KAP is not None:
        for i in KAP.ravel(): bnds[i]=(None,None)
    lo=np.array(lo);hi=np.array(hi); eq=lo==hi; ge=(~eq)&np.isfinite(lo); le=(~eq)&np.isfinite(hi)
    Aub=sp.vstack([A[le],-A[ge]]); bub=np.concatenate([hi[le],-lo[ge]])
    res=linprog(cost,A_ub=Aub,b_ub=bub,A_eq=A[eq],b_eq=lo[eq],bounds=bnds,method='highs-ipm')
    if res.status!=0: return (np.nan,None,None) if ret else np.nan
    if ret: return -res.fun,res.x,dict(U=U,QU=QU,J=J,V=V,SS=SS,edges=edges,cz=cz,K=K)
    return -res.fun
