import numpy as np,sys,time,ctypes,os
if not __debug__: raise RuntimeError("Requires assertions")
lib=ctypes.CDLL(os.path.join(os.path.dirname(os.path.abspath(__file__)),'libverify2.so')); DP=ctypes.POINTER(ctypes.c_double); IP=ctypes.POINTER(ctypes.c_int)
lib.verify2.argtypes=[ctypes.c_int,ctypes.c_int,DP,DP,IP,IP,DP,DP,ctypes.c_int,DP,DP,DP,ctypes.c_double,ctypes.c_int,DP,DP,DP,DP,DP]
lib.paircheck.restype=ctypes.c_double; lib.paircheck.argtypes=[ctypes.c_int,ctypes.c_int,DP,DP,DP,DP,DP]
lib.pairsummary.argtypes=[ctypes.c_int,ctypes.c_int,DP,DP,DP,DP,DP,DP]
P=lambda x:x.ctypes.data_as(DP)
def grid(h1=2e-4,h2=1e-3): return np.concatenate([np.round(np.arange(0,1.2,h1),10),np.round(np.arange(1.2,4.0+h2/2,h2),10)])
def fends(w1=0.01,w2=0.05,w0=0.002): return [round(x,6) for x in np.arange(0,0.04-1e-9,w0)]+[round(x,6) for x in np.arange(0.04,1.0-1e-9,w1)]+[round(x,6) for x in np.arange(1.0,2.0-1e-9,w2)]+[2.0,2.4,3.0,4.0,np.inf]
def coarse(design):
    d=np.load(design); s=slice(1,None) if d['nodes'][0]==0 else slice(0,None)
    return dict(capc=d['nodes'][s],repc=d['nodes'][s],AC=np.ascontiguousarray(d['AC'][s,s]),RC=np.ascontiguousarray(d['post'][s,s]),q0=d['q0'],K=d['pre'].shape[1])
def check(C,fe,c,g=None,verbose=True,ret=False):
    g=np.ascontiguousarray(grid() if g is None else g); n=len(g)-1; F=len(fe)-1; K=C['K']; capc=C['capc']; BC=len(capc)
    for e in list(fe[:-1])+list(C['repc'][:-1]): assert np.min(abs(g-e))<1e-12,e
    pre=np.ascontiguousarray([np.minimum(C['q0'],fe[f+1]) for f in range(F)])
    a0=np.zeros(F,np.int32);a1=np.zeros(F,np.int32);tha=np.zeros(F);thaP=np.zeros(F)
    for f in range(F):
        cap=fe[f+1]
        fin=capc[:-1]; i=int(np.searchsorted(fin,cap,side='left'))
        if np.isinf(cap) or i>=len(fin): a0[f]=a1[f]=BC-1
        elif abs(fin[i]-cap)<1e-12: a0[f]=a1[f]=i
        elif i==0: a0[f]=a1[f]=0
        else: a0[f]=i-1; a1[f]=i; tha[f]=thaP[f]=(cap-fin[i-1])/(fin[i]-fin[i-1])
    fe_=np.ascontiguousarray(np.where(np.isinf(fe),1e300,fe)); repc=np.ascontiguousarray(np.where(np.isinf(C['repc']),4.0,C['repc']))   # the design for 'infinity' is used from position 4 on
    GL=np.empty(F*F*n);GR=np.empty(F*F*n);TN=np.empty(F*F);TC=np.empty(F*F);W=np.empty(F*F); t=time.time()
    lib.verify2(F,K,P(fe_),P(pre),a0.ctypes.data_as(IP),a1.ctypes.data_as(IP),P(tha),P(thaP),BC,P(repc),P(np.ascontiguousarray(C['AC'])),P(C['RC']),c,n,P(g),P(GL),P(GR),P(TN),P(TC))
    m=lib.paircheck(F,n,P(GL),P(GR),P(TN),P(TC),P(W)); W=W.reshape(F,F); sm=np.empty(3); lib.pairsummary(F,n,P(g),P(GL),P(GR),P(TN),P(TC),P(sm))
    if verbose:
        bad=np.argwhere(np.triu(W<0)); print(f"c={c}: cells {F}, minimum pair margin {m:+.3e}, failing cell pairs {len(bad)} of {F*(F+1)//2}; slope margin at rank 0: {sm[0]:+.3e}, smallest margin on later intervals {sm[1]:+.3e}, tail {sm[2]:+.3e}  ({time.time()-t:.0f}s)",flush=True)
        if len(bad):
            idx=np.dstack(np.unravel_index(np.argsort(W,axis=None)[:12:2],W.shape))[0]
            print("   worst:"," ".join(f"([{fe[a]:.2f},{fe[a+1]:.2f}],[{fe[b]:.2f},{fe[b+1]:.2f}]):{W[a,b]:+.1e}" for a,b in idx))
    return (m,W,GL.reshape(F,F,n),GR.reshape(F,F,n),TN.reshape(F,F),TC.reshape(F,F),g) if ret else (m,W)
if __name__=="__main__":
    C=coarse(sys.argv[1]); fe=fends(float(sys.argv[2]))
    for c in [float(x) for x in sys.argv[3:]]: check(C,fe,c)
