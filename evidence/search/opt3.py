import sys,time; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__))); from mix import *
from opt1 import unpack
from scipy.optimize import minimize
base=np.load('fam16.npy') if False else None
Xs=np.array([123071,124399,125730,127121,128467,129835,131275,132722,134181,135579,136983,138397,139717,140953,142221,143439])/1e5
Ps=np.array([2825,2808,2739,2767,2497,2823,2686,2777,2615,2540,2575,2377,2244,2198,2078,2104])/1e5
L=16
def sig(z): return 1/(1+np.exp(-z))
# model A: one distinguished offer with atoms (a, c) probs (1-e, e) -- c free
def objA(th,N=1500):
    x=np.exp(th[0])+np.cumsum(np.exp(th[1:L+1])); p=np.exp(th[L+1:2*L+1])
    a=np.exp(th[0]); c=np.exp(th[2*L+1]); e=sig(th[2*L+2])
    return ratio(x,p,[([a,c],[1-e,e])],N)
# model B: two sure offers a1,a2
def objB(th,N=1500):
    x=np.exp(th[0])+np.cumsum(np.exp(th[1:L+1])); p=np.exp(th[L+1:2*L+1])
    a=np.exp(th[0]); a2=np.exp(th[2*L+1])
    return ratio(x,p,[([a],[1.]),([a2],[1.])],N)
# model C: two distinguished, sure a + Bernoulli c w.p. e
def objC(th,N=1500):
    x=np.exp(th[0])+np.cumsum(np.exp(th[1:L+1])); p=np.exp(th[L+1:2*L+1])
    a=np.exp(th[0]); c=np.exp(th[2*L+1]); e=sig(th[2*L+2])
    return ratio(x,p,[([a],[1.]),([c],[e])],N)
th0=np.concatenate([[np.log(.822)],np.log(np.diff(np.concatenate([[.822],Xs]))),np.log(Ps)])
rng=np.random.default_rng(0)
if __name__=="__main__":
 for name,obj,extras in [("A random distinguished",objA,[[np.log(c),np.log(e/(1-e))] for c in [0.5,1.0,1.6,3.0] for e in [0.05,0.3]]),
                         ("B two sure",objB,[[np.log(c)] for c in [0.3,0.6,0.9,1.1,1.3]]),
                         ("C sure+Bernoulli",objC,[[np.log(c),np.log(e/(1-e))] for c in [0.9,1.3,2.0,4.0] for e in [0.05,0.3]])]:
     best=(9,None)
     for ex in extras:
         th=np.concatenate([th0,ex]); r=minimize(obj,th,method='L-BFGS-B',options=dict(maxiter=200,eps=1e-7))
         if r.fun<best[0]: best=(r.fun,r.x)
     print(name, "best", obj(best[1],8000), flush=True); np.save(f'{name[0]}.npy',best[1])
