/* gap certificate (follow-up v1, 2026-12-02): run as  gp.exe -q ratio_cert.gp gap_cert.gp  */
foreach([[1,64,65],[1,2047,2048],[4,9,13],[8,9,17],[4,25,29],[2,25,27]], t, my(e = exact(t[1],t[2],t[3])); print(t, "	ratio=", e[1], "	M1=", e[2], "	lambda1=", e[3], "	Delta=", e[4], "	L1=", e[5]));
quit;
