LIM = 10^12; f = "cb12.txt"; cnt = 0;
ex(n) = my(q); if (n == 1, 0, if (isprimepower(n, &q), valuation(n, q), -1));
{forprime (p = 3, sqrtint(LIM), my(y = p^2);
  while (y <= LIM,
    for (k = 1, logint(2*LIM, 2) + 1, my(T = 2^k);
      foreach ([[y, T, y + T], [y - T, T, y], [T - y, y, T]], t,
        my(a = t[1], b = t[2], c = t[3]);
        if (a >= 3 && c <= LIM && a % 2 == 1, my(r, ea = ex(a), eb, ec);
          if (ea > 0 && gcd(a, b*c) == 1,
            eb = ex(b); ec = ex(c);
            if (eb > 0 && ec > 0 && (ea == 1) + (eb == 1) + (ec == 1) <= 1,
              write(f, vecsort([a, b]), " ", c); cnt++)))));
    y *= p))};
print("done ", cnt);
