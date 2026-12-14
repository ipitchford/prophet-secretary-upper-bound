if not __debug__: raise RuntimeError("Requires assertions")
from flint import arb,ctx
import json
ctx.prec=110
G=arb(72263)/100000
def check(l,p,s):
 h=arb(p)/(2*10**11)
 U=arb(1);V=arb(0);T=0
 M=[arb(0) for _ in range(201)]
 for end,i,j,a in s:
  assert all(type(k)==int for k in (end,i,j,a))
  assert T<=end<=10**12 and 0<=i<=j<=200 and a in (0,1)
  t=arb(T)/10**12
  y=arb(end-T)/10**12
  T=end
  q=i*h;r=j*h
  e=(-q*y).exp();f=(-r*y).exp()
  I=(1-e)/q if i else y
  J=(I-y*e)/q if i else y*y/2
  K=(1-f)/r if j else y
  M[i]+=U*((1-t)*I-J)
  M[j]+=V*K+a*U*((I-K)/(r-q) if j!=i else J)
  V=V*f+a*U*((e-f)/(r-q) if j!=i else y*e)
  U*=e
 assert T==10**12
 assert 1-V*(arb(p-l)/10**9).exp()>G,('base',l,p,V)
 slope=sum(M[1:])
 val=arb(0)
 for i in range(200):
  # supporting quadratic on interval
  w=G*(-i*h).exp()
  A=val-G+w
  B=slope-w
  C=w*(1-h/3)/2
  if i==0:assert B>0,(i,p,B)
  elif B>=0:assert A>0
  elif B+2*C*h<=0:assert A+h*(B+C*h)>0
  else:assert 4*C*A>B*B,(i,p,A,B,C,4*C*A-B*B)
  val+=h*slope
  slope-=M[i+1]
 if p==4000000000:assert val>G
if __name__=='__main__':
 prev=4000000000
 for n,line in enumerate(open('schedule.jsonl'),1):
  l,p,s=json.loads(line)
  assert type(l)==type(p)==int and p==prev and 0<=l<p
  check(l,p,s)
  prev=l
 assert prev==0
 print('PASS',n,'intervals',200*n,'quadratics')
