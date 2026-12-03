exec(open('cbcheck.py').read().split("D=F(1,13)")[0])
import sys
D=F(sys.argv[1]); GAM=D/(1-D); TAU=1/(F(1,2)+D)
cb=[tuple(map(int,l.split())) for l in open(sys.argv[2])]
hits=[]; miss=[]
for t in cb:
    mem=[pp(x) for x in t]
    R=[F(p,e) for p,e in mem]; Ssum=sum(R)
    T=1
    for p,e in mem: T=lcm(T, e//gcd(e,p))
    g=0
    for p,e in mem: g=gcd(g, e*p**(e-1))
    K=T*T*g; Rm=max(R); Rs=sorted(R)
    terms=[K*Rm*R[i]*(Ssum-R[i])/t[i] for i in range(3)]
    if Rs[1]>=GAM*Rs[2] and min(terms)>=2*D and min(terms)<=TAU:
        hits.append(t)
        if t not in S: miss.append(t)
print('N1&N2-&N2+ hits',len(hits),'missing from reduction',len(miss),'max c hit',max((h[2] for h in hits),default=None))
print(hits[:30]); print('MISSING',miss[:30])
