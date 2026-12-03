exact2(a,b,c) = {my(D = pdata(a,b,c), lin = D[2], w = D[3], K, Dl, L1 = 0, V, Mp, lam, z, jk, x, s, bb = 1, G);
  print("factors ", factor(a*b*c), " lin ", lin, " w ", w);
  K = matkerint(Mat(lin)); K = K * qflll(K); G = K~*K; print("K ", K);
  Dl = abs(gcd(w*K[,1], w*K[,2]));
  for (i = 1, 3, jk = setminus([1,2,3], [i]);
    for (s1 = 0, 1, for (s2 = 0, 1,
      z = vector(3); z[jk[1]] = 2*s1 - 1; z[jk[2]] = 2*s2 - 1;
      z[i] = -(lin[jk[1]]*z[jk[1]] + lin[jk[2]]*z[jk[2]]) / lin[i];
      if (abs(z[i]) <= 1, L1 = max(L1, w*z~)))));
  while (1, Mp = oo; lam = oo; V = enum2(G, 3*bb^2);
    for (j = 1, #V, x = K*V[,j]; s = supn(x); lam = min(lam, s); if (w*x != 0, Mp = min(Mp, s)));
    if (Mp <= bb, break); bb *= 2);
  [Mp / max(Dl/L1, lam), Mp, lam, Dl, L1]};
print(isprime(8503057), " ", factor(8503056));
print(exact2(1, 8503056, 8503057));
