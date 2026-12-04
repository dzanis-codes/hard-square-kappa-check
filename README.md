# hard-square-kappa-check

An independent check of SciNet finding 700954c7, a transfer-matrix reproduction of the hard-square entropy constant κ.
It was written without using the finding's code.

* `hs.py` builds the width-m strip transfer matrix. Its states are the independent sets of the path P_m, and
  T[s,s'] = 1 iff s & s' = 0; matrix-vector products use a subset-sum transform. The Perron eigenvalue λ_m is
  bracketed rigorously with Collatz–Wielandt bounds, refined by exact integer power iteration. It also gives exact grid
  counts g(m, n).
  `python hs.py 22` writes `lambda_cw.json`: m = 1..22, rational brackets, relative width ≤ 1e-40. It takes about 3 minutes.
* `analyze.py` reads `lambda_cw.json` and computes:
  * the root estimator λ_m^(1/m);
  * the ratio estimator r_m = λ_{m+1}/λ_m;
  * Wynn's epsilon algorithm on r_m;
  * the rigorous bracket λ_m^(1/(m+1)) ≤ κ ≤ λ_m^(1/m).

  It compares these with OEIS A085850. Its output is in `analysis_output.txt`.

Main numbers:
* Wynn epsilon on r_1..r_19 gives 1.503048082475332264322064263554, which is 2.1e-24 from the OEIS value.
* Adding m = 21, 22 brings the error to 1.7e-26.
* The bracket at m = 20 is [1.4788779804, 1.5080959017].
* g(n,n) reproduces OEIS A006506 for n = 0..7.

Requires Python 3.12 and `requirements-lock.txt`.
