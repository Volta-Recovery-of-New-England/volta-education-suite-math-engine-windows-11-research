\\ Independent checker for R10.6 minimal-norm certificates (PARI/GP, exact integer and rational arithmetic only).
\\ Claim checked for a + b = c: n = min max_i |x_i| over integer x with lin.x = 0 and w.x != 0, where for each prime p | abc
\\   c_p(t) = t v_p(t) / p,  lin_p = c_p(a) + c_p(b) - c_p(c),  w_p = a c_p(b) - b c_p(a).
\\ Nothing is taken from the certificate file except a, b, n and the objects whose properties are verified here.
\\ Usage: gp -q check_cert.gp, then chkfile("certs/a_b.gp")  (returns 1, or raises an error naming the failed check).

cp(t, p) = t * valuation(t, p) / p;
need(ok, msg) = if(!ok, error(msg));

\\ lam >= 0 with sum lam_i G[i, 1..j] = target; returns sum lam_i hp_i.
\\ (A top-level function on purpose: in GP a function defined inside another one absorbs the rest of the outer body.)
lamchk(cs, target, G, hp, j) =
{
  my(s = vector(j), v = 0);
  for(t = 1, #cs,
    need(cs[t][1] >= 1 && cs[t][1] <= #hp, "multiplier row out of range");
    need(cs[t][2] >= 0, "negative multiplier");
    for(l = 1, j, s[l] += cs[t][2] * G[cs[t][1], l]);
    v += cs[t][2] * hp[cs[t][1]]);
  need(s == target, "multipliers do not give the required combination");
  v;
}

\\ Proof of one slice node. G: 2r x d integer matrix, h: 2r vector, yf: values fixed for indices > j.
node(T, k, x0, B, G, h, yf, m) =
{
  my(j = T[2], r = #x0, d = #G[1,], hp, U, L, lo, hi, ch, yy, x);
  need(j >= 1 && j <= d, "node depth out of range");
  hp = vector(2*r, i, h[i] - sum(l = j+1, d, G[i,l] * yf[l]));
  if(T[1] == "F",
    need(lamchk(T[3], vector(j), G, hp, j) < 0, "Farkas certificate does not give a contradiction");
    return(1));
  need(T[1] == "B", "unknown node");
  U = lamchk(T[3], vector(j, l, l == j), G, hp, j);
  L = -lamchk(T[4], -vector(j, l, l == j), G, hp, j);
  lo = ceil(L); hi = floor(U); ch = T[5];
  if(j == 1,
    need(#ch == 0, "leaf with children");
    for(v = lo, hi,
      yy = yf; yy[1] = v; x = k * x0 + yy * B;
      need(normlp(x) > m, "point of norm <= n - 1 inside a slice"));
    return(1));
  need(#ch == max(0, hi - lo + 1), "children do not cover the range");
  for(t = 1, #ch,
    need(ch[t][1] == lo + t - 1, "children out of order");
    yy = yf; yy[j] = ch[t][1];
    need(ch[t][2][2] == j - 1, "child at wrong depth");
    node(ch[t][2], k, x0, B, G, h, yy, m));
  1;
}

chk(C) =
{
  my(a = C[1], b = C[2], n = C[3], x0 = C[4], B = C[5], wit = C[6], S = C[7], c, P, r, lin, w, M, g, D, L1, K, d, m, G, h);
  need(a >= 1 && b >= 1 && gcd(a, b) == 1, "not a coprime pair");
  c = a + b;
  P = factor(a * b * c)[,1]~; r = #P;
  lin = vector(r, i, cp(a, P[i]) + cp(b, P[i]) - cp(c, P[i]));
  w = vector(r, i, a * cp(b, P[i]) - b * cp(a, P[i]));
  \\ 1. witness: n is attained
  need(#wit == r && lin * wit~ == 0 && w * wit~ != 0 && normlp(wit) == n, "witness fails");
  \\ 2. [x0; B] is a Z-basis of {x in Z^r : lin.x = 0}: rank r - 1, lin vanishes on it, maximal minors coprime
  if(#B == 0, B = matrix(0, r), if(type(B) != "t_MAT", B = Mat(B)));
  d = matsize(B)[1];
  need(d == r - 2 && #x0 == r, "wrong dimensions");
  M = matconcat([x0; B])~;                      \\ r x (r - 1), columns x0, B_1..B_d
  need(lin * M == vector(r - 1), "basis not in kernel of lin");
  g = 0; for(i = 1, r, g = gcd(g, matdet(M[^i,])));
  need(g == 1, "not a basis of the kernel lattice (maximal minors not coprime)");
  \\ 3. w vanishes on B and w.x0 = D > 0, so w.x = k D for x = k x0 + y B; by x -> -x, k >= 1 suffices
  need(w * B~ == vector(d) && (D = w * x0~) > 0, "w not adapted to the basis");
  \\ 4. slice bound: |w.x| <= L1 |x|_inf for lin.x = 0 (eliminate x_j), so |x| >= k D / L1
  L1 = vecmin(vector(r, j, if(lin[j], sum(i = 1, r, abs(w[i] - w[j] * lin[i] / lin[j])), oo)));
  K = floor((n - 1) * L1 / D);
  need(#S == K, "wrong number of slices");
  m = n - 1;
  G = matconcat([B~; -B~]);                     \\ 2r x d
  for(t = 1, K,
    my(k = S[t][1], T = S[t][2]);
    need(k == t, "slice index");
    h = concat(vector(r, p, m - k * x0[p]), vector(r, p, m + k * x0[p]));
    if(d == 0, need(normlp(k * x0) > m, "slice point"),
      need(T[2] == d, "root at wrong depth");
      node(T, k, x0, B, G, h, vector(d), m)));
  1;
}

chkfile(f) = read(f); chk(C);
