import sys,json,math; sys.path.insert(0,'.')
from fcheck import sched_margin
from policy import calc
from scipy.optimize import minimize_scalar
G=0.72263; N=100
def best(P):
    out=None
    for gb in (0.72262,0.72263,0.72264):
        r=minimize_scalar(lambda d:-sched_margin(P,.31,1.6,d,gb,N)[0],bounds=(0.0,1.0),method='bounded',options=dict(xatol=1e-7))
        m,F=sched_margin(P,.31,1.6,r.x,gb,N)
        if out is None or m>out[0]: out=(m,F,r.x,gb)
    return out
p=4000000000
with open('schedule.jsonl','w') as f:
    while p:
        P=p/1e9; m,F,d,gb=best(P)
        if m<G+2e-9: print("FAIL",P,m,F,flush=True); sys.exit(1)
        delta=min(.15,math.log((1-G)/(1-F))*0.97)
        L=max(0,math.ceil((P-delta)*1e9))
        s=calc(P,.31,1.6,d,gb,N,save=True)
        print(json.dumps([L,p,[[round(t*10**12),round(2*q*N/P),round(2*r*N/P),a] for t,q,r,a in s]],separators=(',',':')),file=f,flush=True)
        p=L
print("done")
