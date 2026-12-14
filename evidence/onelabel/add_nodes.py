import numpy as np,time
import design2 as d2
from lp2 import build,dominance,cells
d=dict(np.load('design2.npz')); old=list(d['nodes']); K=d2.K; t=time.time(); q0=d['q0']
new=[0.002,0.004,0.006]
E=cells(((0.02,0.002),(0.8,0.01),(1.6,0.05),(4.0,0.2))); d2.E=E; d2.R=len(E)-1; d2.W=np.diff(E)   # finer LP cells near zero
nodes=sorted([x for x in old if x>0]+new); B=len(nodes); idx={x:i for i,x in enumerate(nodes)}
pre=np.array([np.minimum(q0,x) for x in nodes]); post=np.zeros((B,B,K)); tau=np.zeros((B,B)); AC=np.zeros((B,B)); val=np.full((B,B),np.nan)
for i,x in enumerate(old):
    if x==0: continue
    for j,y in enumerate(old):
        if y==0: continue
        post[idx[x],idx[y]]=d['post'][i,j]; tau[idx[x],idx[y]]=d['tau'][i,j]; AC[idx[x],idx[y]]=d['AC'][i,j]; val[idx[x],idx[y]]=d['val'][i,j]
fl={x:d2.preflows(np.minimum(q0,x)) for x in nodes}
for x in new:
    a=idx[x]
    P,g,Br,e=build([[x]],K=K,edges=E,fixpre=[fl[x]]); dominance(P,g,Br,e,[(1,0,0)]); res=P.run(g,'highs-ipm')
    post[a,a],tau[a,a]=d2.extract(res.x,Br[0],x); val[a,a]=-res.fun
    for y in nodes:
        b=idx[y]
        if b==a or (y in new and b<a): continue
        P,g,Br,e=build([[y],[x]],K=K,edges=E,fixpre=[fl[x],fl[y]]); dominance(P,g,Br,e,[(1,0,0),(1,1,0)]); res=P.run(g,'highs-ipm')
        post[a,b],tau[a,b]=d2.extract(res.x,Br[0],y); post[b,a],tau[b,a]=d2.extract(res.x,Br[1],x); val[a,b]=val[b,a]=-res.fun
    for y in nodes:
        b=idx[y]; AC[a,b]=d2.exactA(pre[a],post[a,b],y,tau[a,b]); AC[b,a]=d2.exactA(pre[b],post[b,a],x,tau[b,a])
    print(f"node {x}: single {val[a,a]:.5f}, min pair {np.nanmin(np.delete(val[a],a)):.5f}  {time.time()-t:.0f}s",flush=True)
np.savez('design3.npz',nodes=np.array(nodes),pre=pre,post=post,tau=tau,AC=AC,val=val,q0=q0)
print("nodes",B,"overall min single",round(np.nanmin(np.diag(val)),5),"min pair",round(np.nanmin(val),5))
