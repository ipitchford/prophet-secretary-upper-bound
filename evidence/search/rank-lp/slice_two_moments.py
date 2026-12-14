import time,sys,numpy as np
from lp import solve
t=time.time(); K=30
Z=[0.02,0.1,0.2,0.3,0.36,0.38,0.4,0.42,0.44,0.5,0.6,0.8,1.0,1.5,2.5,np.inf]
f=lambda z:[np.exp(-z),np.exp(-2*z)]
psi=[f(z) for z in Z]
refs={'a':([0.36,0.44],[.5,.5]),'c':([0.2,0.6],[.5,.5]),'d':([0.1,1.0],[.5,.5]),'e':([0.4,0.42],[.5,.5]),'f':([0.4,np.inf],[.5,.5]),
      'g':([0.4,np.inf],[.2,.8]),'h':([0.02,1.5],[.3,.7]),'i':([0.38,0.4,0.42],[.25,.5,.25]),'j':([0.4,0.42],[.9,.1])}
for which in sys.argv[1:]:
    ref=refs[which]; pm=[sum(l*f(z)[j] for z,l in zip(*ref)) for j in range(2)]
    own=solve(ref[0],ref[1],K=K,mid=True)
    v=solve(Z,mode='slice',K=K,mid=True,psi=psi,psim=pm)
    print(f"{which}: law {ref}: own {own:.5f}; shared pre-arrival policy over the two-moment slice {v:.5f}  {time.time()-t:.0f}s",flush=True)
