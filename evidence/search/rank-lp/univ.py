import time,numpy as np
from lp import solve
t=time.time(); K=60
Z=[0.1,0.2,0.3,0.36,0.4,0.44,0.5,0.6,0.8,1.0,1.5,np.inf]
single={z:solve([z],K=K,mid=True) for z in Z}
print("each position alone:"," ".join(f"{z}:{v:.5f}" for z,v in single.items()),flush=True)
print("family minimum on this grid:",min(single.values()), f"{time.time()-t:.0f}s",flush=True)
gu=solve(Z,mode='point',K=K,mid=True)
print("one pre-arrival policy for every position (position hidden until arrival):",round(gu,6), f"{time.time()-t:.0f}s",flush=True)
