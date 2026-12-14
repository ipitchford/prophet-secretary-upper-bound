import numpy as np,time
import design2 as d2
from lp2 import build,dominance
d=dict(np.load('design2.npz'))   # output of design2.py; nodes=list(d['nodes']); B=len(nodes); K=d2.K; t=time.time()
pre=d['pre']; fl=[d2.preflows(p) for p in pre]; b=B-1
P,g,Br,e=build([[nodes[b]]],K=K,edges=d2.E,fixpre=[fl[b]]); dominance(P,g,Br,e,[(1,0,0)]); res=P.run(g,'highs-ipm')
d['post'][b,b],d['tau'][b,b]=d2.extract(res.x,Br[0],nodes[b]); d['val'][b,b]=-res.fun
for a in range(B-1):
    P,g,Br,e=build([[nodes[b]],[nodes[a]]],K=K,edges=d2.E,fixpre=[fl[a],fl[b]]); dominance(P,g,Br,e,[(1,0,0),(1,1,0)]); res=P.run(g,'highs-ipm')
    d['post'][a,b],d['tau'][a,b]=d2.extract(res.x,Br[0],nodes[b]); d['post'][b,a],d['tau'][b,a]=d2.extract(res.x,Br[1],nodes[a]); d['val'][a,b]=d['val'][b,a]=-res.fun
for a in range(B):
    d['AC'][a,b]=d2.exactA(pre[a],d['post'][a,b],nodes[b],d['tau'][a,b]); d['AC'][b,a]=d2.exactA(pre[b],d['post'][b,a],nodes[a],d['tau'][b,a])
np.savez('design2.npz',**d)
print("pairs with the node at infinity: single",round(d['val'][b,b],5),"min pair",round(np.nanmin(d['val'][b,:b]),5),"at node",nodes[int(np.nanargmin(d['val'][b,:b]))],"; overall min pair",round(np.nanmin(d['val']),5),f"{time.time()-t:.0f}s")
print("acceptance of the offer at infinity, by branch:",np.round(d['AC'][:,b],4)[:8],"...")
