"""Alternative integration by conservation and exact convex minimisation."""
import json
from flint import arb, ctx
if not __debug__:
    raise RuntimeError("Requires assertions")
ctx.prec=180
gamma=arb(72263)/100000
mins=[arb(10),arb(10),arb(10)]
previous=4*10**9
steps=0
for row in open("schedule.jsonl"):
    low,high,controls=json.loads(row)
    assert previous==high and 0<=low<high
    previous=low
    h=arb(high)/(200*10**9)
    mass=[arb(0) for _ in range(201)]
    u,w,v=arb(1),arb(1),arb(0)
    start=0
    for end,i,j,d in controls:
        steps+=1
        assert 0<i<=j<=200 and start<=end<=10**12 and d in (0,1)
        length=arb(end-start)/10**12
        q,r=i*h,j*h
        u1=u*(-q*length).exp()
        w1=(1-arb(end)/10**12)*u1
        v1=v*(-r*length).exp()
        if d:
            v1+=length*u1 if i==j else (u1-u*(-r*length).exp())/(r-q)
        area=(u-u1)/q
        mass[i]+=(w-w1-area)/q
        mass[j]+=(v-v1+d*area)/r
        u,w,v,start=u1,w1,v1,end
    assert start==10**12
    e0=1-v*(arb(high-low)/10**9).exp()-gamma; assert e0>0; mins[0]=min(mins[0],e0)
    slope=sum(mass)
    e1=slope-gamma; assert e1>0; mins[1]=min(mins[1],e1)
    height=arb(0)
    for i in range(200):
        a=i*h
        b=(i+1)*h
        if i:
            if slope>=gamma*(-a).exp():
                x=a
            elif slope<=gamma*(-b).exp():
                x=b
            else:
                x=(gamma/slope).log()
            e2=height+(x-a)*slope-gamma*(1-(-x).exp()); assert e2>0; mins[2]=min(mins[2],e2)
        height+=h*slope
        slope-=mass[i+1]
    if high==4*10**9:
        assert height-gamma>arb("0.03134798")
assert previous==0
print("PASS",steps,"steps at 180 bits; smallest slacks base, first slope, gap:",*[m.mid().str(6) for m in mins])
