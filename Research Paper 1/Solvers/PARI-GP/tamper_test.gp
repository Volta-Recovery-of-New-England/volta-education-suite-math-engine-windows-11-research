\\ Tamper tests for check_cert.gp: each corrupted copy of a valid certificate must be rejected.
\\ Usage: gp -q check_cert.gp tamper_test.gp, then tamper("certs/a_b.gp")

try1(name, D) =
{
  my(e = iferr(chk(D); "ACCEPTED", E, Str(component(E, 1))));
  printf("%-46s %s\n", name, if(e == "ACCEPTED", "ACCEPTED  <-- CHECKER FAILED", Str("rejected: ", e)));
  e != "ACCEPTED";
}

tamper(f) =
{
  my(ok = 1, D, T, k = 0, u);
  read(f);
  if(#C[5] && type(C[5]) != "t_MAT", C[5] = Mat(C[5]));
  printf("original certificate: %s\n", if(chk(C), "accepted", "?"));
  D = C; D[3] = C[3] - 1; ok *= try1("claimed norm n - 1", D);
  D = C; D[3] = C[3] + 1; ok *= try1("claimed norm n + 1", D);
  D = C; D[1] = C[1] + 2; ok *= try1("different triple (a + 2)", D);
  D = C; D[6][1] += 1; ok *= try1("witness entry changed", D);
  D = C; D[4][1] += 1; ok *= try1("x0 changed", D);
  if(#C[5],
    D = C; D[5][1, 1] += 1; ok *= try1("basis entry changed", D);
    D = C; D[5][1, ] = 2 * D[5][1, ]; ok *= try1("basis row doubled (index-2 sublattice)", D));
  D = C; D[7] = D[7][1 .. #D[7] - 1]; ok *= try1("last slice dropped", D);
  D = C; D[7][1][2][3][1][2] *= 2; ok *= try1("upper-bound multiplier doubled", D);
  D = C; D[7][1][2][3][1][2] = -D[7][1][2][3][1][2]; ok *= try1("multiplier made negative", D);
  D = C; D[7][1][2][4][1][2] /= 2; ok *= try1("lower-bound multiplier halved", D);
  for(t = 1, #C[7], if(C[7][t][2][1] == "B" && #C[7][t][2][5] > 0, k = t; break));
  if(k,
    D = C; T = D[7][k][2]; T[5] = T[5][2 .. #T[5]]; D[7][k][2] = T; ok *= try1("first child of a slice root removed", D);
    D = C; T = D[7][k][2]; T[5] = T[5][1 .. #T[5] - 1]; D[7][k][2] = T; ok *= try1("last child of a slice root removed", D);
    if(#C[7][k][2][5] > 1,
      D = C; T = D[7][k][2]; u = T[5]; T[5] = vector(#u, i, u[#u + 1 - i]); D[7][k][2] = T;
      ok *= try1("children reversed", D)));
  printf("all tampered copies rejected: %s\n", if(ok, "YES", "NO"));
  ok;
}
