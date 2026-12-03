runf2(file, outf) = {my(T = readvec(file), n = #T, best = 0, arg = 0, cnt = 0, fail = 0, e);
  for (k = 1, n, my(t = T[k], a = t[1], b = t[2], c = t[3]);
    e = iferr(exact(a, b, c), E, fail++; write(outf, "FAIL\t", t, "\t", errname(E)); 0);
    if (e == 0, next); cnt++;
    if (e[1] > best, best = e[1]; arg = [a,b,c]);
    if (e[1] > 1, write(outf, "GT1\t", a, "+", b, "=", c, "\t", e[1], "\t", e[2..5])));
  write(outf, "SUMMARY\t", file, "\tn=", cnt, "\tfail=", fail, "\tmax=", best, "\tat=", arg);
  print("SUMMARY ", file, " n=", cnt, " fail=", fail, " max=", best, " at=", arg)};
