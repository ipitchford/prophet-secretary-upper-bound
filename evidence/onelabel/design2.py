"""Design on nodes. Node i has position x_i; as a reference it uses the pre-arrival cap x_i (path min(q0,x_i)).
For each pair of nodes one LP fixes how the branch of i treats position x_j and how the branch of j treats position x_i.
Output design2.npz: nodes, q0, pre[B][K], post[B][B][K] (1e300 = 'the actual position'), tau[B][B], AC[B][B], val[B][B]."""
import numpy as np,time,sys,ctypes,os
from lp2 import build,dominance,cells
K=40; D=1/K; E=cells(((0.8,0.01),(1.6,0.05),(4.0,0.2))); R=len(E)-1; W=np.diff(E); tm=(np.arange(K)+.5)/K
nodes=[0,0.01,0.02,0.03,0.04,0.06,0.08,0.1]+[round(0.12+0.02*i,2) for i in range(30)]+[0.74,0.78,0.85,0.9,1.0,1.1,1.2,1.4,1.6,2.0,2.4,3.0,3.4,np.inf]
B=len(nodes)
lib=ctypes.CDLL(os.path.join(os.path.dirname(os.path.abspath(__file__)),'libev.so')); DP=ctypes.POINTER(ctypes.c_double)
lib.eval.restype=ctypes.c_double; lib.eval.argtypes=[ctypes.c_double]*3+[ctypes.c_int,DP,DP,ctypes.c_int,DP,DP]
def exactA(pre,post,z,tau):
    pre=np.ascontiguousarray(pre,float);post=np.ascontiguousarray(post,float);p=np.array([1.0]);out=np.empty(1)
    return lib.eval(1e9,min(z,1e9),tau,K,pre.ctypes.data_as(DP),post.ctypes.data_as(DP),1,p.ctypes.data_as(DP),out.ctypes.data_as(DP))
def preflows(cut):
    QU=np.zeros((K,R)); U=1.0
    for k in range(K):
        frac=np.clip((cut[k]-E[:-1])/W,0,1); q=(frac*W).sum(); U1=U*(1-D*q/2)/(1+D*q/2); QU[k]=frac*W*(U+U1)/2; U=U1
    return QU
def extract(x,Br,cap):
    U=x[Br['U']]; Um=(U[1:]+U[:-1])/2; S=Br['sc'][0]; V=x[S['V']]; Vm=(V[1:]+V[:-1])/2
    tot=x[S['SS']].sum(1) if S['cz']>0 else np.zeros(K)
    r=np.where(Vm>1e-9,tot/np.maximum(Vm,1e-15),min(cap,4.0)); r=np.minimum(r,min(cap,4.0))
    if np.isfinite(cap): r=np.where(r>=cap-1e-6,1e300,r)
    return r,D*np.clip(x[S['J']]/Um,0,1).sum()
def q0path(slope=0.85):
    P,g,Bq,e=build([[0.6]],K=K,edges=E); dominance(P,g,Bq,e,[(1,0,0)]); x=P.run(g,'highs-ipm').x
    U=x[Bq[0]['U']]; Um=(U[1:]+U[:-1])/2; q=x[Bq[0]['QU']].sum(1)/Um; k0=int(np.argmax(q>0.6-1e-6)); q0=q.copy()
    for k in range(k0,K): q0[k]=0.6+slope*(tm[k]-tm[k0])
    return np.maximum.accumulate(q0)
if __name__=="__main__":
    t=time.time(); q0=q0path(); pre=np.array([np.minimum(q0,x) for x in nodes]); fl=[preflows(p) for p in pre]
    post=np.zeros((B,B,K)); tau=np.zeros((B,B)); val=np.full((B,B),np.nan)
    for a in range(B):
        P,g,Br,e=build([[nodes[a]]],K=K,edges=E,fixpre=[fl[a]]); dominance(P,g,Br,e,[(1,0,0)]); res=P.run(g,'highs-ipm')
        post[a,a],tau[a,a]=extract(res.x,Br[0],nodes[a]); val[a,a]=-res.fun
        for b in range(a+1,B):
            P,g,Br,e=build([[nodes[b]],[nodes[a]]],K=K,edges=E,fixpre=[fl[a],fl[b]]); dominance(P,g,Br,e,[(1,0,0),(1,1,0)]); res=P.run(g,'highs-ipm')
            post[a,b],tau[a,b]=extract(res.x,Br[0],nodes[b]); post[b,a],tau[b,a]=extract(res.x,Br[1],nodes[a]); val[a,b]=val[b,a]=-res.fun
        print(f"node {nodes[a]}: single {val[a,a]:.5f}  min pair {np.nanmin(val[a,a+1:]) if a<B-1 else np.nan:.5f}  {time.time()-t:.0f}s",flush=True)
    AC=np.array([[exactA(pre[a],post[a,b],nodes[b],tau[a,b]) for b in range(B)] for a in range(B)])
    np.savez('design2.npz',nodes=np.array(nodes),pre=pre,post=post,tau=tau,AC=AC,val=val,q0=q0)
    print("LP estimate: min single",np.nanmin(np.diag(val)),"min pair",np.nanmin(val),"at",[nodes[i] for i in np.unravel_index(np.nanargmin(val),val.shape)],f"{time.time()-t:.0f}s")
