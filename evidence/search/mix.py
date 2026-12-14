import ctypes, numpy as np
lib=ctypes.CDLL(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'libmix.so')); D=ctypes.POINTER(ctypes.c_double); I=ctypes.POINTER(ctypes.c_int)
lib.solve.restype=ctypes.c_double
def arr(a,t=np.float64): return np.ascontiguousarray(a,dtype=t)
def online(x,p,offers,N=4000):
    x=arr(x);p=arr(p); na=arr([len(o[0]) for o in offers],np.int32)
    y=arr(np.concatenate([o[0] for o in offers]) if offers else [0.]); w=arr(np.concatenate([o[1] for o in offers]) if offers else [0.])
    return lib.solve(len(x),x.ctypes.data_as(D),p.ctypes.data_as(D),len(offers),na.ctypes.data_as(I),y.ctypes.data_as(D),w.ctypes.data_as(D),N,None)
def prophet(x,p,offers):
    pts=sorted(set([0.0]+list(x)+[v for o in offers for v in o[0]]))
    D=1.0
    for lo,hi in zip(pts[:-1],pts[1:]):
        mid=(lo+hi)/2
        Fs=np.exp(-sum(pj for xj,pj in zip(x,p) if xj>mid))
        for ys,ws in offers: Fs*=1-sum(wi for yi,wi in zip(ys,ws) if yi>mid)
        D+=(hi-lo)*(1-Fs)
    return D
def ratio(x,p,offers,N=4000): return online(x,p,offers,N)/prophet(x,p,offers)
