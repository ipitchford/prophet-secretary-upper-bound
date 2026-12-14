import math
from math import exp,expm1
def calc(P,c=.31,b=1.6,d=.37,g=.7226,N=120,save=False):
 h=P/N
 u=1.;v=t=pre=post=fall=0.
 R=[0.]*(N+1)
 sched=[]
 j=0
 while t<1:
  q=min(P,(j+.5)*h)
  rj=min(N,max(j,int((c+b*t)/h+.00000001)))
  r=min(P,(rj+1)*h)
  l=min(1.,d if t<d else 1.,((rj+1)*h-c)/b if rj<N else 1.)
  a=int(t<d)
  def I(x,y):
   return -expm1(-x*y)/x if x else y
  def J(x,y):
   return y*y*(.5-x*y/3+(x*y)**2/8-(x*y)**3/30) if x*y<.001 else (I(x,y)-y*exp(-x*y))/x
  def step(y):
   i=I(q,y)
   A=u*((1-t)*i-J(q,y))
   B=v*I(r,y)+a*u*((i-I(r,y))/(r-q) if r!=q else J(q,y))
   return A,B
  y=l-t
  A,B=step(y)
  inc=False
  if j<N:
   goal=g*(-expm1(-(j+1)*h))-pre-sum(R[:j+1])
   if A+(B if rj==j else 0)>=goal:
    inc=True
    lo=0.;hi=y
    for _ in range(28):
     mid=(lo+hi)/2
     A,B=step(mid)
     if A+(B if rj==j else 0)>=goal:hi=mid
     else:lo=mid
    y=lo;l=t+y;A,B=step(y)
  if save and y>0:sched.append((l,q,r,a))
  pre+=A;post+=B;R[rj]+=B;fall+=(1-a)*u*I(q,y)
  v=v*exp(-r*y)+a*u*exp(-q*y)*I(r-q,y)
  u*=exp(-q*y)
  t=l;j+=inc
 if save:return sched
 return pre+post,1-v,fall
def solve(P,c=.31,b=1.6,g=.7226,N=120):
 d=.36
 for _ in range(10):
  E,F,f=calc(P,c,b,d,g,N)
  d=min(1.,max(0.,d+(F-g)*exp(P*(1-d))))
 return E,F,d
if __name__=='__main__':
 for P in [.1,.25,.35,.4,.42,.5,.6,.8,1,1.4,2,3,3.6]:
  print(P,solve(P),flush=True)
