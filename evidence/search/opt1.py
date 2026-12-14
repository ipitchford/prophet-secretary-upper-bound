import sys,time; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__))); from mix import *
from scipy.optimize import minimize
def unpack(th,L):
    a=th[0]; inc=np.exp(th[1:L+1]); x=a+np.cumsum(inc); p=np.exp(th[L+1:2*L+1]); return a,x,p
def obj(th,L,N=1500):
    a,x,p=unpack(th,L); return ratio(x,p,[([a],[1.0])],N)
Xs=np.array([123071,124399,125730,127121,128467,129835,131275,132722,134181,135579,136983,138397,139717,140953,142221,143439])/1e5
Ps=np.array([2825,2808,2739,2767,2497,2823,2686,2777,2615,2540,2575,2377,2244,2198,2078,2104])/1e5
if __name__=="__main__":
  t=time.time()
  for L in [16,32]:
      # init by interpolating the 16-level solution
      xs=np.interp(np.linspace(0,15,L),np.arange(16),Xs); ps=np.interp(np.linspace(0,15,L),np.arange(16),Ps)*16/L
      th=np.concatenate([[0.822],np.log(np.diff(np.concatenate([[0.822],xs]))),np.log(ps)])
      r=minimize(obj,th,args=(L,),method='L-BFGS-B',options=dict(maxiter=300,eps=1e-7))
      a,x,p=unpack(r.x,L); print(L, "ratio",obj(r.x,L,8000), "a",a,"rate sum",p.sum(),"span",x[0],x[-1], f"{time.time()-t:.0f}s",flush=True)
      np.save(f'fam{L}.npy',r.x)
