import sys; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__))); from mix import *
from opt3 import objA,objB,objC,L
from scipy.optimize import minimize
rng=np.random.default_rng(7); res={}
for name,obj,ne in [("B",objB,1),("C",objC,2),("A",objA,2)]:
    vals=[]
    for t in range(12):
        a=rng.uniform(.3,1.5); top=a*rng.uniform(1.2,3)
        xs=np.sort(rng.uniform(a*1.02,top,L)); ps=rng.dirichlet(np.ones(L))*rng.uniform(.2,1.2)
        ex=[np.log(rng.uniform(.2,3))]+([rng.normal(-1,1.5)] if ne==2 else [])
        th=np.concatenate([[np.log(a)],np.log(np.maximum(np.diff(np.concatenate([[a],xs])),1e-4)),np.log(ps),ex])
        r=minimize(obj,th,method='L-BFGS-B',options=dict(maxiter=300,eps=1e-7)); vals.append(r.fun)
    print(name,"restarts min",min(vals),"median",np.median(vals),flush=True)
