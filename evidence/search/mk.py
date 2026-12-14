import ctypes, numpy as np, os
lib=ctypes.CDLL(os.path.join(os.path.dirname(os.path.abspath(__file__)),'libmixk.so')); D=ctypes.POINTER(ctypes.c_double); I=ctypes.POINTER(ctypes.c_int)
lib.solve.restype=ctypes.c_double
lib.solve.argtypes=[ctypes.c_int,D,D,ctypes.c_double,ctypes.c_int,I,D,D,ctypes.c_int]
def arr(a,t=np.float64): return np.ascontiguousarray(a,dtype=t)
def online(x,p,offers,N=2000,jw=1.0):
    x=arr(x if len(x) else [0.]);p=arr(p if len(p) else [0.]); na=arr([len(o[0]) for o in offers] or [0],np.int32)
    y=arr(np.concatenate([o[0] for o in offers]) if offers else [0.]); w=arr(np.concatenate([o[1] for o in offers]) if offers else [0.])
    return lib.solve(len(x),x.ctypes.data_as(D),p.ctypes.data_as(D),jw,len(offers),na.ctypes.data_as(I),y.ctypes.data_as(D),w.ctypes.data_as(D),N)
def prophet(x,p,offers,jw=1.0):
    pts=sorted(set([0.0]+[float(v) for v in x]+[float(v) for o in offers for v in o[0]]))
    Dv=jw
    for lo,hi in zip(pts[:-1],pts[1:]):
        mid=(lo+hi)/2
        Fs=np.exp(-sum(pj for xj,pj in zip(x,p) if xj>mid))
        for ys,ws in offers: Fs*=1-sum(wi for yi,wi in zip(ys,ws) if yi>mid)
        Dv+=(hi-lo)*(1-Fs)
    return Dv
def ratio(x,p,offers,N=2000,jw=1.0): return online(x,p,offers,N,jw)/prophet(x,p,offers,jw)
