from fractions import Fraction as F
from math import gcd
import sys
S=set()
for l in open('C:/Dev/group1-lab/precode/runs/frontier/gap_1_13/classb_reduce_1_13.txt',encoding='utf-8'):
    if l.startswith('TRIPLE'):
        f=l.split('\t')[1]; ab,c=f.split('='); a,b=ab.split('+'); S.add((int(a),int(b),int(c)))
def pp(n):
    p=2
    while p*p<=n:
        if n%p==0:
            e=0
            while n%p==0: n//=p; e+=1
            assert n==1; return p,e
        p+=1 if p==2 else 2
    return n,1
def lcm(a,b): return a*b//gcd(a,b)
D=F(1,13)
cb=[tuple(map(int,l.split())) for l in open('classb.txt')]
worst=None; nwin=0; minmiss=None; out=[]
for t in cb:
    mem=[pp(x) for x in t]
    R=[F(p,e) for p,e in mem]; Ssum=sum(R)
    T=1
    for p,e in mem: T=lcm(T, e//gcd(e,p))
    g=0
    for p,e in mem: g=gcd(g, e*p**(e-1))
    K=T*T*g; Rm=max(R)
    terms=[K*Rm*R[i]*(Ssum-R[i])/t[i] for i in range(3)]
    tt=min(terms); Rs=sorted(R); c=Rs[1]/(Rs[2]+Rs[1])
    bd=max(F(1),min(1/tt+c,1+c*tt))
    win = (c>=D) and (D/c<=tt<=1/(1+D-c))
    if win: nwin+=1
    if worst is None or bd>worst[0]: worst=(bd,t)
    inS = t in S
    if not inS and (minmiss is None or t[2]<minmiss[2]): minmiss=t
    if win and not inS: out.append((t,bd))
    if bd>=1+D: out.append(('BOUNDHIGH',t,bd))
print('n',len(cb),'window-satisfying',nwin,'max A2 bound',worst,'min c missing',minmiss)
print('window-satisfying but not in reduction / bound>=14/13:',out[:20], len(out))
L=[]
for t in cb:
    mem=[pp(x) for x in t]
    R=[F(p,e) for p,e in mem]; Ssum=sum(R)
    T=1
    for p,e in mem: T=lcm(T, e//gcd(e,p))
    g=0
    for p,e in mem: g=gcd(g, e*p**(e-1))
    K=T*T*g; Rm=max(R)
    tt=min(K*Rm*R[i]*(Ssum-R[i])/t[i] for i in range(3)); Rs=sorted(R); c=Rs[1]/(Rs[2]+Rs[1])
    bd=max(F(1),min(1/tt+c,1+c*tt))
    if bd>1: L.append((bd,t))
L.sort(reverse=True); print('bound>1 count',len(L)); print([(str(b),float(b),t) for b,t in L[:15]])
