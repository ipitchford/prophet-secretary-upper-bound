from mk import *
from continuum import inst
from scipy.optimize import minimize
th=np.load('cont.npy'); K=len(th)-3; Lv=128
def obj(z,N=3000):
    a,x,p=inst(z[:3+K],Lv,K); ex=z[3+K:]
    xs=np.concatenate([x,a+np.exp(ex[0::2])]); ps=np.concatenate([p,np.exp(ex[1::2])])
    return ratio(xs,ps,[([a],[1.0])],N)
base=obj(np.concatenate([th,[0.,-40.]]),12000)
best=9
for pos in [0.05,0.2,0.402,0.6177,0.9,2.0,6.0]:
    z=np.concatenate([th,[np.log(pos),np.log(0.01)]])
    r=minimize(obj,z,method='L-BFGS-B',options=dict(maxiter=300,eps=1e-7,ftol=1e-15,gtol=1e-12)); best=min(best,obj(r.x,12000))
print(f"smooth density alone {base:.10f}; best with an extra free atom anywhere above the sure offer {best:.10f}")
