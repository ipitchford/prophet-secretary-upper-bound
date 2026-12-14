import sys,time
from mk import *
from scipy.optimize import minimize
Xs=np.array([123071,124399,125730,127121,128467,129835,131275,132722,134181,135579,136983,138397,139717,140953,142221,143439])/1e5
Ps=np.array([2825,2808,2739,2767,2497,2823,2686,2777,2615,2540,2575,2377,2244,2198,2078,2104])/1e5
L=8
x0=np.array([Xs[i:i+2].mean() for i in range(0,16,2)]); p0=np.array([Ps[i:i+2].sum() for i in range(0,16,2)])
sig=lambda z:1/(1+np.exp(-z)); lg=lambda e:np.log(e/(1-e))
def build(th,kind):
    a=np.exp(th[0]); x=a+np.cumsum(np.exp(th[1:L+1])); p=np.exp(th[L+1:2*L+1]); ex=th[2*L+1:]
    if kind=='bern':      # sure + k Bernoulli (c_i,e_i)
        offers=[([a],[1.0])]+[([np.exp(ex[2*i])],[sig(ex[2*i+1])]) for i in range(len(ex)//2)]
    elif kind=='bottom':  # bottom offer pays a w.p. e, else c<a  (c may go to 0)
        offers=[([a,a*sig(ex[0])],[sig(ex[1]),1-sig(ex[1])])]
    elif kind=='bottom0': # bottom offer pays a w.p. e, else nothing
        offers=[([a],[sig(ex[0])])]
    elif kind=='two':     # no sure offer: two general 2-atom offers
        offers=[([np.exp(ex[0]),np.exp(ex[1])],[sig(ex[2])*sig(ex[3]),sig(ex[2])*(1-sig(ex[3]))]),
                ([a,np.exp(ex[4])],[sig(ex[5]),1-sig(ex[5])])]
    return x,p,offers
def obj(th,kind,N=800):
    x,p,o=build(th,kind); return ratio(x,p,o,N)
base=np.concatenate([[np.log(.822)],np.log(np.diff(np.concatenate([[.822],x0]))),np.log(p0)])
print("8-level family baseline", minimize(lambda t:obj(np.concatenate([t,[np.log(1.3),-30.]]),'bern'),base,method='L-BFGS-B',options=dict(maxiter=200)).fun,flush=True)
runs=[]
for c in [0.9,1.1,1.3,1.6,2.5]:
    for e in [0.5,0.8,0.95]: runs.append(('bern',[np.log(c),lg(e)],f"sure+Bernoulli c={c} e={e}"))
for e in [0.6,0.9,0.99]:
    runs.append(('bottom0',[lg(e)],f"bottom pays a w.p. {e} else 0"))
    for cf in [0.3,0.7]: runs.append(('bottom',[lg(cf),lg(e)],f"bottom a w.p. {e} else {cf}a"))
runs.append(('bern',[np.log(1.0),lg(.6),np.log(1.3),lg(.6)],"sure+2 Bernoulli e=.6"))
runs.append(('bern',[np.log(0.95),lg(.8),np.log(1.2),lg(.5),np.log(1.6),lg(.3)],"sure+3 Bernoulli"))
runs.append(('two',[np.log(1.5),np.log(1.1),lg(.6),lg(.5),np.log(.5),lg(.8)],"two 2-atom offers, no sure"))
runs.append(('two',[np.log(2.0),np.log(.9),lg(.9),lg(.3),np.log(.6),lg(.6)],"two 2-atom offers, no sure (b)"))
t=time.time()
for kind,ex,name in runs:
    th=np.concatenate([base,ex]); f0=obj(th,kind)
    r=minimize(obj,th,args=(kind,),method='L-BFGS-B',options=dict(maxiter=250,eps=1e-7))
    x,p,o=build(r.x,kind)
    desc=" ".join(f"({','.join(f'{v:.3f}' for v in ys)}|{','.join(f'{w:.3g}' for w in ws)})" for ys,ws in o)
    print(f"{name:34s} start {f0:.6f} -> {ratio(x,p,o,6000):.7f}  offers {desc}",flush=True)
print(f"{time.time()-t:.0f}s")
