/* Independent exact certificate (PARI/GP), follow-up v1, 2026-12-02.
   From the raw triple (a,b,c) only: Pasten's lin, w (c_p(n) = n v_p(n)/p), the integer plane
   (matkerint + LLL), the exact Delta (gcd of W on a basis), the exact L1 (max of W over the
   vertices of the section {lin.z=0, |z|_inf<=1}; every vertex has two coordinates = +-1), and
   the exact M' (min sup-norm over lattice points with W != 0) and lambda_1 (min sup-norm over
   nonzero lattice points) by COMPLETE enumeration: a point with sup-norm <= B has squared
   Euclidean norm <= 3B^2, and enum2 (exact integer arithmetic) lists all of those.
   ratio = M' / max(Delta/L1, lambda_1).  No Python code or closed form is used for the ratio. */
default(parisizemax, 2^32);
cpn(n,p) = n*valuation(n,p)/p;
supn(x) = vecmax(apply(abs, x));
pdata(a,b,c) = {my(P = factor(a*b*c)[,1]~);
  if (#P != 3, error("omega != 3"));
  [P, vector(3,i, cpn(a,P[i]) + cpn(b,P[i]) - cpn(c,P[i])), vector(3,i, a*cpn(b,P[i]) - b*cpn(a,P[i]))]};
/* enum2(G, N): ALL nonzero integer (x1,x2) with x~*G*x <= N, for a positive definite integral 2x2
   Gram matrix G, by exact integer arithmetic (completing the square:
   G11*Q = (G11 x1 + G12 x2)^2 + det*x2^2).  Replaces qfminim, whose floating-point step raised
   "precision too low" on a class-(b) triple with large entries. */
enum2(G, N) = {my(a = G[1,1], h = G[1,2], d = matdet(G), X = sqrtint(a*N \ d), L = List(), R, r, lo, hi);
  for (x2 = -X, X, R = a*N - d*x2^2; if (R < 0, next); r = sqrtint(R);
    lo = ceil((-r - h*x2) / a); hi = floor((r - h*x2) / a);
    for (x1 = lo, hi, if (x1 != 0 || x2 != 0, listput(L, [x1, x2]~))));
  Mat(Vec(L))};
exact(a,b,c) = {my(D = pdata(a,b,c), lin = D[2], w = D[3], K, Dl, L1 = 0, Bm = oo, Bl, B, V, Mp = oo, lam = oo, z, jk, x, s);
  if (a + b != c || gcd(a,b) != 1, error("not a coprime sum"));
  K = matkerint(Mat(lin)); K = K * qflll(K);
  if (lin*K[,1] != 0 || lin*K[,2] != 0, error("kernel"));
  Dl = abs(gcd(w*K[,1], w*K[,2]));
  for (i = 1, 3, jk = setminus([1,2,3], [i]);
    for (s1 = 0, 1, for (s2 = 0, 1,
      z = vector(3); z[jk[1]] = 2*s1 - 1; z[jk[2]] = 2*s2 - 1;
      z[i] = -(lin[jk[1]]*z[jk[1]] + lin[jk[2]]*z[jk[2]]) / lin[i];
      if (abs(z[i]) <= 1, L1 = max(L1, w*z~)))));
  for (j = 1, 2, if (w*K[,j] != 0, Bm = min(Bm, supn(K[,j]))));
  Bl = min(supn(K[,1]), supn(K[,2])); B = max(Bm, Bl);
  V = enum2(K~*K, 3*B^2);
  for (j = 1, #V, x = K*V[,j]; s = supn(x);
    lam = min(lam, s); if (w*x != 0, Mp = min(Mp, s)));
  [Mp / max(Dl/L1, lam), Mp, lam, Dl, L1, lin, w]};
/* Lean's closed forms (ClosedF2.lean): TF, gF, vaF.., DeltaCF, L1CF, sig1CF, sig2CF, F5Ineq. */
cf2(a,b,c) = {my(fa = factor(a), fb = factor(b), fc = factor(c), p, q, s, al, be, ga, Ap, Aq, As, T, g, va, vb, vc, Dcf, L1cf, v, s1, s2, Ls);
  if (#fa~ != 1 || #fb~ != 1 || #fc~ != 1, return(0));
  p = fa[1,1]; al = fa[1,2]; q = fb[1,1]; be = fb[1,2]; s = fc[1,1]; ga = fc[1,2];
  Ap = al*p^(al-1); Aq = be*q^(be-1); As = ga*s^(ga-1);
  T = lcm([al/gcd(al,p), be/gcd(be,q), ga/gcd(ga,s)]); g = gcd([Ap, Aq, As]);
  va = T*p/al; vb = T*q/be; vc = T*s/ga;
  Dcf = Ap*Aq*As/(g*T); L1cf = min(min(b*Ap + a*Aq, c*Aq + b*As), c*Ap + a*As);
  v = vecsort([va, vb, vc]); s1 = v[3]; s2 = v[2]; Ls = Dcf/L1cf;
  [(Ls + s1*s2/(s1 + s2)) / max(Ls, s1), gcd([va, vb, vc]), Dcf, L1cf]};
run(file, out, isfam2) = {my(T = read(file), n = #T, best = 0, arg = [], gt1 = List(), bad = 0, e, cf, maxA = 0, cfbad = 0);
  for (k = 1, n, my(a = T[k][1], b = T[k][2], c = T[k][3]);
    e = exact(a, b, c);
    if (e[1] > best, best = e[1]; arg = [a,b,c]);
    if (e[1] > 1, listput(gt1, [a, b, c, e[1]]));
    if (e[1] > 819/704, bad++);
    if (isfam2, cf = cf2(a, b, c);
      if (cf == 0, cfbad++,
        maxA = max(maxA, cf[1]);
        if (cf[2] != 1 || cf[3] != e[4] || cf[4] != e[5] || cf[1] > 819/704, cfbad++; write(out, "CFBAD\t", [a,b,c], "\t", cf, "\t", e[4..5]))));
    write(out, a, "+", b, "=", c, "\tratio=", e[1], "\tM'=", e[2], "\tlam=", e[3], "\tDelta=", e[4], "\tL1=", e[5]));
  write(out, "SUMMARY\tfile=", file, "\ttriples=", n, "\tmax_ratio=", best, "\tat=", arg, "\tratio>1=", Vec(gt1), "\tratio>819/704=", bad,
    if (isfam2, Str("\tclosedform_checks_failed=", cfbad, "\tmax_Lean_A2bound=", maxA), ""));
  print("SUMMARY ", n, " max ", best, " at ", arg, " gt1 ", #gt1, " bad ", bad, if (isfam2, Str(" cfbad ", cfbad, " maxA ", maxA), ""))};
