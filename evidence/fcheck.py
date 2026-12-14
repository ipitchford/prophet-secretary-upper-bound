import sys; sys.path.insert(0,'.'); from policy import calc
from math import exp, expm1
import numpy as np
def sched_margin(P,c,b,d,g,N=100):
    S=calc(P,c,b,d,g,N,save=True)
    h=P/N/2  # verifier grid: q,r in multiples of P/(2N)
    U=1.;V=0.;T=0.;M=np.zeros(2*N+1)
    for l,q,r,a in S:
        i=round(2*q*N/P); j=round(2*r*N/P); y=l-T; t=T; T=l
        q=i*h; r=j*h; e=exp(-q*y); f=exp(-r*y)
        I=(1-e)/q if i else y; J=(I-y*e)/q if i else y*y/2; K=(1-f)/r if j else y
        M[i]+=U*((1-t)*I-J); M[j]+=V*K+a*U*((I-K)/(r-q) if j!=i else J)
        V=V*f+a*U*((e-f)/(r-q) if j!=i else y*e); U*=e
    ps=np.linspace(P/4000,P,4000)
    lev=np.arange(2*N+1)*h
    H=np.minimum(lev[None,:],ps[:,None])@M
    return min(1-V, np.min(H/(-np.expm1(-ps)))), 1-V
def best_d(P,c,b,g,N=100):
    from scipy.optimize import minimize_scalar
    r=minimize_scalar(lambda d:-sched_margin(P,c,b,d,g,N)[0],bounds=(0.2,0.6),method='bounded',options=dict(xatol=1e-6))
    return -r.fun,r.x
if __name__=="__main__":
    import sys
    P=float(sys.argv[1])
    for g in [0.7226,0.72262,0.72264,0.72266]:
        print(P,g,best_d(P,.31,1.6,g),flush=True)
