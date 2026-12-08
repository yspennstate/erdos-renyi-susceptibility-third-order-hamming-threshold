# Programs accompanying the paper

All programs are checks; the proofs do not depend on them. Run them from the
directory that contains `code/` and `data/`. Each one writes its output to `data/`.

| program | needs | runtime | output | checks |
|---|---|---|---|---|
| `coefficients.py` | Python 3 with sympy (tested with Python 3.13, sympy 1.14) | ~15 s | `data/coefficients_out.txt` | It computes N(k,s) for k<=12 from the exponential formula and checks them against W_0, W_1, W_2 (Lemma 2.2). It checks A_s and B_s (Lemma 2.5), the derivative table and the hand computation of g in the proof of Theorem 1.3, f, g and h, and g against FvdHdHH (1.15). It also checks a(d) and b(d) (solving (d-1)(S-1)=1), f'(1/d), the m-normalisation (Corollary 1.2), the d=7 values and Gamma_k/k. |
| `er_exact.py` | Python 3 with mpmath (tested with mpmath 1.3) | ~5 s | `data/er_exact_out.txt` | It computes S(n,c) for G(n,c/n) exactly by breadth-first exploration at 50 digits, with a rigorous bound on the truncation. It checks n^2(S-f-g/n) -> h(c) and the stabilization of n^3(S-f-g/n-h/n^2) at c = 1/7, 1/4, 1/3 (Remark 2.6). |
| `block_exact.py` | Python 3 (standard library only) | ~4 min | `data/block_exact_out.txt` | It computes q_k exactly as a rational function of N = n-1. It checks that 1-q_k has no N^0 or N^-1 term and that its N^-2 coefficient is exactly Gamma_k (Remark 3.4). |
| `check_returns.py` | Python 3 (standard library only) | ~1 s | `data/return_check.txt` (stdout) | It enumerates all five-step compressed walks with a fixed first step and checks 1-q_5 = 2/Q^2+(n-3)/Q^3 with Q=(d-1)(n-1). This program is copied unchanged from the original research files. |

Commands used:

    python3.13 code/coefficients.py
    python3.13 code/er_exact.py
    python3.13 code/block_exact.py
    python3 code/check_returns.py > data/return_check.txt
