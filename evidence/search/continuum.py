import sys,time
from mk import *
from scipy.optimize import minimize
def inst(th,Lv,K):
    a=np.exp(th[0]); lo=a+np.exp(th[1]); wd=np.exp(th[2]); dens=np.exp(th[3:3+K])
    edges=lo+wd*np.linspace(0,1,Lv+1); x=(edges[1:]+edges[:-1])/2
    rho=np.interp((x-lo)/wd,np.linspace(0,1,K),dens); return a,x,rho*wd/Lv
def obj(th,Lv,K,N=3000):
    a,x,p=inst(th,Lv,K); return ratio(x,p,[([a],[1.0])],N)
if __name__=="__main__":
    t=time.time(); th=None
    for K in [4,8,12]:
        if th is None: th0=np.concatenate([[np.log(.8222),np.log(1.2277-.8222),np.log(1.4378-1.2277)],np.log(np.linspace(2.2,1.78,K))])
        else:
            d=np.interp(np.linspace(0,1,K),np.linspace(0,1,len(th)-3),th[3:]); th0=np.concatenate([th[:3],d])
        r=minimize(obj,th0,args=(128,K),method='L-BFGS-B',options=dict(maxiter=400,eps=1e-7,ftol=1e-15,gtol=1e-12)); th=r.x
        vals=[obj(th,Lv,K,12000) for Lv in (128,256,512)]
        print(f"knots {K}: levels 128/256/512 -> {vals[0]:.10f} {vals[1]:.10f} {vals[2]:.10f}   a={np.exp(th[0]):.5f} support [{np.exp(th[0])+np.exp(th[1]):.5f},{np.exp(th[0])+np.exp(th[1])+np.exp(th[2]):.5f}] mass {inst(th,128,K)[2].sum():.5f}  {time.time()-t:.0f}s",flush=True)
    np.save('cont.npy',th)
