import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "search"))
from mix import *
from scipy.optimize import minimize
def obj(th,N=1500):
    a=th[0]; x=a+np.exp(th[1]); p=np.exp(th[2]); return ratio([x],[p],[([a],[1.0])],N)
best=None
for a0,x0,p0 in [(0.82,1.3,0.4),(0.8,1.25,0.5),(0.85,1.4,0.3)]:
    r=minimize(obj,[a0,np.log(x0-a0),np.log(p0)],method='Nelder-Mead',options=dict(xatol=1e-7,fatol=1e-10,maxiter=2000))
    v=obj(r.x,8000)
    if best is None or v<best[0]: best=(v,r.x)
a=best[1][0]; print("one intermediate level, limiting ratio %.6f at a=%.4f x=%.4f rate=%.4f"%(best[0],a,a+np.exp(best[1][1]),np.exp(best[1][2])))
