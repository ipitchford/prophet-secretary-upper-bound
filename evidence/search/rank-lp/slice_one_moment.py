import time,sys,numpy as np
from lp import solve
t=time.time(); K=int(sys.argv[1]) if len(sys.argv)>1 else 40
Z=[0.02,0.1,0.2,0.3,0.36,0.4,0.44,0.5,0.6,0.8,1.0,1.5,2.5,np.inf]
psi=[[np.exp(-z)] for z in Z]
print("K",K,"single 0.4:",round(solve([0.4],K=K,mid=True),6),flush=True)
for m in [0.4,0.2,0.8]:
    v=solve(Z,mode='slice',K=K,mid=True,psi=psi,psim=[np.exp(-m)])
    print(f"slice with generalised mean at position {m}: {v:.6f}  {time.time()-t:.0f}s",flush=True)
