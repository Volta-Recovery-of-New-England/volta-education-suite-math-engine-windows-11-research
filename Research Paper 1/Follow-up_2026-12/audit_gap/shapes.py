from fractions import Fraction as F
D=F(1,13); RHO=(1-D)/D
LIM=10**5
s=bytearray([1])*(LIM+1); s[0]=s[1]=0
for i in range(2,int(LIM**.5)+1):
    if s[i]: s[i*i::i]=bytearray(len(s[i*i::i]))
P=[p for p in range(3,LIM) if s[p]]
rows=[]
for e1 in range(1,30):
  for e2 in range(1,30):
    bd=2*F(e1*e2)/D+F(1,9)
    if (e1,e2)==(1,1) or F(3)**(e1+e2-2)>bd: continue
    for r1 in P:
      if e1>=2 and F(r1)**(e1-1)>bd: break
      if e1==1 and r1>RHO*e1*1000: break  # r1 <= rho*e1*r2/e2, r2 bounded below
      for r2 in P:
        if r2==r1: continue
        if e2>=2 and F(r2)**(e2-1)>bd: break
        if e2==1 and r2>RHO*e2*r1/e1: break
        if F(r1)**(e1-1)*F(r2)**(e2-1)>bd: continue
        if e2*r1>RHO*e1*r2 or e1*r2>RHO*e2*r1: continue
        rows.append((e1,e2,r1,r2,r1**e1*r2**e2))
print(len(rows), max(r[4] for r in rows), max(max(r[2],r[3]) for r in rows), max(max(r[0],r[1]) for r in rows))
