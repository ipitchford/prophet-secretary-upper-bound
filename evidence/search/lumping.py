from mk import *
Xs=np.array([123071,124399,125730,127121,128467,129835,131275,132722,134181,135579,136983,138397,139717,140953,142221,143439])/1e5
Ps=np.array([2825,2808,2739,2767,2497,2823,2686,2777,2615,2540,2575,2377,2244,2198,2078,2104])/1e5
a=0.822; sure=([a],[1.0])
print("family (stream)      ", ratio(Xs,Ps,[sure],8000))
# merge stream levels into g Bernoulli items, prophet law preserved per group (value = group mean, prob 1-exp(-sum p))
for g in [1,2,4,8]:
    offers=[sure]; 
    for idx in np.array_split(np.arange(16),g):
        pm=Ps[idx].sum(); offers.append(([float((Xs[idx]*Ps[idx]).sum()/pm)],[float(1-np.exp(-pm))]))
    xs=[float(o[0][0]) for o in offers[1:]]; ps=[float(-np.log(1-o[1][0])) for o in offers[1:]]
    print(f"{g} levels: stream {ratio(xs,ps,[sure],8000):.9f}   one Bernoulli item per level {ratio([],[],offers,8000):.9f}")
