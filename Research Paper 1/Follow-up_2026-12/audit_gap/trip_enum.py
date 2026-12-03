import numpy as np, sys
X = int(sys.argv[1]); X1 = int(sys.argv[2])  # X for fam2, X1 for fam1 list
N = X + 2
spf = np.zeros(N, dtype=np.int64)
for i in range(2, int(N**0.5)+1):
    if spf[i] == 0:
        blk = spf[i*i::i]
        blk[blk == 0] = i
        spf[i*i::i] = blk
idx = np.arange(N); pr = (spf == 0) & (idx >= 2); spf[pr] = idx[pr]
# omega and prime-power flag
om = np.zeros(N, dtype=np.int8); n = idx.copy(); 
# compute omega by repeated division by spf
rem = idx.copy(); last = np.zeros(N, dtype=np.int64)
act = rem > 1
while act.any():
    ii = np.nonzero(act)[0]
    p = spf[rem[ii]]
    new = p != last[ii]
    om[ii[new]] += 1
    last[ii] = p
    rem[ii] //= p
    act = rem > 1
ispp = (om == 1)
np.save('om.npy', om)
# family 1: 1 + b = c, c <= X1
b = np.arange(1, X1)
f1 = b[(om[b] + om[b+1]) == 3]
print('fam1 count c<=%d: %d' % (X1, len(f1)))
# family 2: a+b=c all prime powers, all >1, coprime, c<=X ; one is power of 2
trip = set()
q = np.nonzero(ispp[:X+1] & (idx[:X+1] % 2 == 1))[0]
k = 1
while 2**k <= X:
    T = 2**k
    # q + T = c
    m = q + T <= X; qq = q[m]; c = qq + T; ok = ispp[c] & (c % 2 == 1)
    for a_, c_ in zip(qq[ok], c[ok]):
        if spf[a_] != spf[c_]: trip.add((min(int(a_), T), max(int(a_), T), int(c_)))
    # q - T = x (odd pp), triple x + T = q : covered as q'+T=c with q'=x. T - q = x: x + q = T
    m = q < T; qq = q[m]; x = T - qq; ok = ispp[x] & (x % 2 == 1) & (x <= qq)
    for a_, x_ in zip(qq[ok], x[ok]):
        if spf[a_] != spf[x_]: trip.add((int(x_), int(a_), T))
    k += 1
print('fam2 count c<=%d: %d' % (X, len(trip)))
def fac_exps(v):
    e = []; 
    while v > 1:
        p = spf[v]; c = 0
        while v % p == 0: v //= p; c += 1
        e.append(c)
    return e
cb = []; f2p = []
for (a_, b_, c_) in sorted(trip, key=lambda t: t[2]):
    ex = fac_exps(a_) + fac_exps(b_) + fac_exps(c_)
    if sum(1 for z in ex if z == 1) <= 1: cb.append((a_, b_, c_))
    else: f2p.append((a_,b_,c_))
print('classb', len(cb), 'fam2 >=2 primes', len(f2p))
with open('fam1.txt','w') as fh:
    for v in f1: fh.write('%d\n' % v)
with open('classb.txt','w') as fh:
    for t in cb: fh.write('%d %d %d\n' % t)
with open('fam2p.txt','w') as fh:
    for t in f2p: fh.write('%d %d %d\n' % t)
