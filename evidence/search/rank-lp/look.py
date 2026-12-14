import numpy as np
from lp import solve
K=60
def show(z,l):
    v,x,ix=solve(z,l,K=K,mid=True,ret=True)
    U=x[ix['U']]; Um=(U[1:]+U[:-1])/2; q=x[ix['QU']].sum(1)/Um
    print(f"positions {z} weights {l}: value {v:.5f}")
    print("  t        :"," ".join(f"{(k+.5)/K:5.2f}" for k in range(2,K,6)))
    print("  pre cutoff:"," ".join(f"{q[k]:5.3f}" for k in range(2,K,6)))
    for s in range(len(z)):
        J=x[ix['J'][s]]; V=x[ix['V'][s]]; Vm=np.maximum((V[1:]+V[:-1])/2,1e-12); r=x[ix['SS'][s]].sum(1)/Vm
        print(f"  pos {z[s]}: reject prob:"," ".join(f"{J[k]/Um[k]:5.2f}" for k in range(2,K,6)))
        print(f"  pos {z[s]}: post cutoff:"," ".join(f"{r[k]:5.3f}" if Vm[k]>1e-6 else "  -  " for k in range(2,K,6)))
show([0.4],[1.0]); show([0.36,0.44],[.5,.5]); show([0.2,0.6],[.5,.5])
