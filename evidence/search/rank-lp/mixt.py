import time,numpy as np
from lp import solve
t=time.time(); K=60; base=0.7226072
tests=[([0.36,0.44],[.5,.5]),([0.3,0.5],[.5,.5]),([0.2,0.6],[.5,.5]),([0.1,1.0],[.5,.5]),([0.4,np.inf],[.9,.1]),([0.4,np.inf],[.5,.5]),
       ([0.4,0.0],[.9,.1]),([0.2,0.4,0.6],[1/3]*3),([0.3,0.36,0.4,0.44,0.5],[.2]*5),([0.38,0.4,0.42],[.25,.5,.25]),([0.4,0.42],[.5,.5])]
for z,l in tests:
    v=solve(z,l,K=K,mid=True)
    print(f"positions {z} weights {np.round(l,3).tolist()}: {v:.6f}  (above the single-position minimum by {v-base:+.6f})  {time.time()-t:.0f}s",flush=True)
