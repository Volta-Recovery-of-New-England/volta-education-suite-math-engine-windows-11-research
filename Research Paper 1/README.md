# Research Paper 1: Computational Values and Solvers

Data, code and theory for the R10.6 work on minimal norms of Pasten arithmetic derivations of abc triples.

- `LIMITATIONS.md` covers:
  - AI involvement and verification status (including what Lean does and does not check);
  - deferred work;
  - what the computations do and do not show;
  - corrected claims.
- `CITATION.cff` gives the citation details.

## Theoretical Mathematics

- `R10.6_theory.md`: the theorems and their proofs, with notation, test results, literature and open questions.
  - Results: Theorems A, A′, B, S; Corollary B′; Lemmas E, R, V, P; Propositions G, Q; Conjecture C (refuted for the constant 2).
  - Appendix: proofs that the algorithms behind the data are exact.
  - Math is written in LaTeX and renders on GitHub.
- `R10.6_adversarial_review.md`: the record of the review of those proofs: what was checked, the corrections (all now made in `R10.6_theory.md`) and the test runs.

## Lean

- `Lean/`: Lean 4 (Mathlib v4.36.0) proofs of parts of the theory. 80 theorems, no `sorry`, standard axioms only.
  - `Lean/README.md` maps each paper section to its Lean theorems and lists what is not formalised.
  - Build: `cd Lean && lake exe cache get && lake build`. `lake env lean Axioms.lean` reprints `AXIOMS.txt`.

## Computational Values

- `R10.6 Minimal Derivation Norms/`
  - `R10.6_certified_minimal_derivation_norms.xlsx`: the manuscript table.
  - `R10.6_all_certified_rows_sorted.tsv` / `.xlsx`: every certified row, sorted by c.
  - `R10.6_new_certified_rows.tsv` / `.xlsx`: 448 certified rows, none in Laniewski–Müller Table 1.
    These are the rows of the sorted table outside the manuscript table, plus 4 manuscript-table rows (56 of the 60 manuscript rows are left out).
    All 499 rows not in Laniewski–Müller Table 1 are the rows of `R10.6_all_certified_rows_sorted.tsv` with `Reported in L-M Table 1` = No.
  - `cert_check_long.tsv`: PARI/GP check of each certificate (`a b n status seconds`).
  - Every row in these tables but one has its certificate in `abc Triples/certs/`, under the name `<a>_<b>.gp` that the tables give.
    The exception is 33480783 + 445068860000000: writing its certificate took over 7,200 s, so there is no certificate file and no PARI/GP check (the tables say so in their last two columns).
- `abc Triples/`
  - `q1_100000.tsv` … `q1_1000000000.tsv`: every abc triple (quality > 1) with c up to 10^5 … 10^9 (`a b X`).
  - `merged_all.out`: the certified minimal norm of 22,630 triples, one line each.
    - This is every abc triple with c < 10^9 (22,316 triples).
    - It also has 314 triples with larger c, up to 963,839,402,659.
  - `va_now.tsv`: per-triple analysis: M, L*, Delta, sigma, Pasten's rho, and others.
  - `l0_now.tsv`: lambda_1 of Lambda and of Lambda_0 for each triple.
  - `gp_check_all.tsv`: PARI/GP verdict on each certificate, 22,784 rows: the 22,630 above, the 153 R10.6 table triples not among them, and one further triple (1361889 + 540775242778736).
    22,773 are GP CHECKED. 11 were skipped because the certificate took over 120 s; 9 of these have no certificate file.
  - `certs/`: PARI/GP certificate files, named `<a>_<b>.gp` (22,775 files).
- `Theorem Checks/`
  - `theorem_check_now.txt`: Theorems A, A′, S and B and Corollary B′ tested on all 22,630 rows.
  - `bprime.tsv`: exact Corollary B′ test on the 8,699 rows the cheap test did not settle.
    8,217 hold, 0 violations, 482 hit the search budget (untested).
  - `gen_r3.txt`, `gen_r4.txt`, `fam1_e30.txt`: independent generic tests (r = 3, r = 4, family (1) to 10^30).

`SHA256SUMS` lists a SHA-256 hash for every file under `Computational Values/`.

## Solvers

- `CSharp/`: .NET 10 solvers (`Solvers.slnx`).
  - `src/Ves.Precode.NumberTheory`: the shared library (lattices, LLL, factoring, arithmetic derivative).
  - `frontier/Ves.Precode.Frontier`: the exact slice branch-and-bound solver for minimal norms.
  - `frontier/Ves.Precode.Theory`: the theory checks (dual face, successive minima, mu).
  - `vendor/VoltaMathEngine`: a frozen copy of the VES:ME V2027 engine these projects build on (see `vendor/FROZEN.md`).
    `vendor/VESME_V2027_FILES.txt` lists every VES:ME V2027 file in this folder.
- `PARI-GP/`: the independent certificate checker.
  - `check_cert.gp`: checks one certificate.
  - `tamper_test.gp`: checks that corrupted certificates are rejected.
- `Python/`: the certification, verification and theory scripts.
  - `route3.py`, `route3cert.py`, `slice.py`: solving and certificate writing.
  - `gp_check.py`, `make_certs.py`: running the PARI/GP checker over many certificates.
  - `verify_analyze.py`, `lambda0.py`, `merge_certs.py`, `theorem_check.py`, `bprime.py`: analysis of the certified set.
  - `dual_face.py`, `r3_exact.py`, `r3_sharp.py`, `gen_check.py`, `fam1.py`: theory checks.

## Reproducing and verifying

Requirements:
- the .NET 10 SDK, version 10.0.400 or later (`Solvers/CSharp/global.json` pins it; .NET only reads that file when you run `dotnet` from `Solvers/CSharp/` or below);
- Python 3 with `pip install -r Solvers/Python/requirements.txt` (where there is no `python` command, use `python3`);
- PARI/GP, with `gp` on PATH or the `GP` environment variable set.

Run each command from this folder (`Research Paper 1/`).

```
# build the C# solvers
dotnet build Solvers/CSharp/Solvers.slnx -c Release

# check one certificate with PARI/GP (prints 1 if valid)
(cd "Computational Values/abc Triples" && echo 'read("../../Solvers/PARI-GP/check_cert.gp"); print(chkfile("certs/1_80.gp"))' | gp -q -s 2000000000)

# check that corrupted copies of a certificate are rejected (ends "all tampered copies rejected: YES")
(cd "Computational Values/abc Triples" && echo 'tamper("certs/100000000_387420489.gp")' | gp -q -s 2000000000 ../../Solvers/PARI-GP/check_cert.gp ../../Solvers/PARI-GP/tamper_test.gp)

# check the dataset hashes
sha256sum -c SHA256SUMS

# rerun the theorem checks on the certified set and compare with the stored output
python Solvers/Python/theorem_check.py "Computational Values/abc Triples/va_now.tsv" "Computational Values/abc Triples/l0_now.tsv" | diff --strip-trailing-cr - "Computational Values/Theorem Checks/theorem_check_now.txt"
```

Notes:
- `-s 2000000000` gives PARI/GP a 2 GB stack, as `make_certs.py` does. At gp's default 8 MB stack the largest certificate, `567487_43046721.gp`, fails with a stack overflow; with the larger stack it checks.
- gp exits with code 0 even when a script errors, so read its output, not its exit code.
- `tamper_test.gp` needs a certificate with at least one slice. `1_80.gp` has none, so use another, such as the one above.
- `theorem_check.py` also writes `l0_now_Bprime_unsettled.tsv` next to `l0_now.tsv` (the rows `bprime.py` then tests). That file is not in `SHA256SUMS`; delete it afterwards to leave the folder as published.
- `theorem_check_now.txt` has Windows (CRLF) line endings, hence `--strip-trailing-cr`. No output from `diff` means the results match.
- The vendored engine is not in `Solvers.slnx`, so it builds in its default Debug configuration.

Scripts that read solver logs look for them in `Solvers/Python/runs/`. Set the `RUNS` environment variable to use another folder.
