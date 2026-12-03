sweep(LIM, E2, outf) = {my(cnt = 0, best = 0, arg = 0, e, P, N);
  forprime (p = 3, sqrtint(LIM), P = p^2; ee = 2;
    while (P + 1 <= LIM,
      foreach ([P - 1, P + 1], N,
        if (omega(N) == 2, my(t = if (N < P, [1, N, P], [1, P, N]));
          e = exact(t[1], t[2], t[3]); cnt++;
          if (e[1] > best, best = e[1]; arg = t);
          if (e[1] > 1, write(outf, "GT1\t", t, "\t", e[1]))));
      P *= p));
  for (k = 2, E2, P = 2^k;
    foreach ([P - 1, P + 1], N,
      if (N > 1 && omega(N) == 2, my(t = if (N < P, [1, N, P], [1, P, N]));
        e = exact(t[1], t[2], t[3]); cnt++;
        if (e[1] > best, best = e[1]; arg = t);
        if (e[1] > 1, write(outf, "GT1\t", t, "\t", e[1])))));
  write(outf, "SUMMARY\tLIM=", LIM, "\tE2=", E2, "\tn=", cnt, "\tmax=", best, "\tat=", arg);
  print("SUMMARY n=", cnt, " max=", best, " at=", arg)};
sweep(10^12, 64, "out_ppsweep.txt");
