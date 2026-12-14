if not __debug__: raise RuntimeError("Requires assertions")
# Integer upper on both continuation values and lower on expected maximum
from decimal import Decimal
n=250000
S=10**40
M=100000
a=82221
pairs=[(123086, 1412), (123729, 1408), (124372, 1404), (125016, 1388), (125660, 1372), (126329, 1375), (127002, 1382), (127657, 1331), (128309, 1266), (128968, 1306), (129630, 1385), (130315, 1389), (131012, 1356), (131711, 1356), (132411, 1378), (133114, 1368), (133820, 1328), (134512, 1299), (135189, 1281), (135866, 1273), (136546, 1282), (137227, 1272), (137911, 1224), (138583, 1180), (139221, 1148), (139852, 1120), (140450, 1109), (141050, 1095), (141664, 1066), (142276, 1039), (142865, 1046), (143454, 1052)]
J=n*n
# premises used in the text: payoffs strictly increasing above the sure offer, and sum of rates < n (monotone upper maps)
assert a < pairs[0][0] and all(x < y for (x, _), (y, _) in zip(pairs, pairs[1:])) and pairs[-1][0] < J * M
assert sum(p for _, p in pairs) < M  # rates sum to 0.40690 < 1
def ceil(x,y):return -(-x//y)
def check():
 A=0
 B=S*a
 d=n*M
 for k in range(1,n+1):
  f=S*M*M+sum(p*max(0,x*S-A) for x,p in pairs)
  g=k*S*M*M+sum(p*max(0,k*x*S-B) for x,p in pairs)
  A+=ceil(f,d)
  B+=ceil(g,d)+max(a*S,A)
 # jackpot 1/n^3, price n^2, ignore lost continuation in upper
 Q=n**3*M
 tail=M
 last=J*M
 L=0
 for x,p in reversed([(a,0)]+pairs):
  surv=S
  for i in range(n):surv=ceil(surv*(Q-tail),Q)
  L+=(last-x)*(S-surv)
  tail+=p*n*n
  last=x
 L+=a*S
 print(n,B,L,Decimal(B)/((n+1)*L))
 assert B*10000000<7226370*(n+1)*L
if __name__=='__main__':check()

def limit_check(n=1000000):
 # upper rectangle bound for all refined horizons multiple of n
 A=B=0
 for k in range(1,n+1):
  A+=ceil(S*M*M+sum(p*max(0,x*S-A) for x,p in pairs),n*M)
  B+=ceil(k*S*M*M+sum(p*max(0,k*x*S-B) for x,p in pairs),n*M)+max(a*S,A)
 # 1-exp(-u) >= 1-(1+u/n)^(-n)
 tail=0
 L=S*(M+a)
 last=0
 for x,p in reversed([(a,0)]+pairs):
  if tail:
   surv=S
   for _ in range(n):surv=ceil(surv*n*M,n*M+tail)
   L+=(last-x)*(S-surv)
  tail+=p
  last=x
 print('limit',B,L,Decimal(B)/(n*L))
 assert B*10000000<7226370*n*L
if __name__=='__main__':limit_check()
