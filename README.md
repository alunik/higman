[Growth and polynomiality of unitriangular class numbers](Higman.pdf)

[Nilradical](https://nilradical.ai) · Research draft · 15 December 2026

Does a single polynomial in $q$ count the conjugacy classes of $U_n(q)$ over all finite fields? The answer is no at $n=40$. The smallest counterexample remains open. We also prove that $\log_q k_n(q)/n^2$ tends to $1/12$ uniformly in $q$, and that at most 346 nonnegative integers $n$ admit such a polynomial.

The counterexample at $n=40$ passed the [human statement acceptance gate](acceptance.json). The decision was confirmed on 18 December 2026.

Section 2 of the [paper](Higman.pdf) describes the work of the AI agents, the mathematical sources and the scope of verification.

---

Check the calculation without Lean

From this directory on 64-bit Linux, use Python 3.10 or newer and GNU C++20 (tested with GCC 13). No additional Python packages are needed. The program compiles a temporary executable in the current directory.

```sh
python3 -B check/run.py
python3 -B check/run.py --full -j 4
```

The first command checks 76 terms, including the first unequal pair. Run the second command on its own to recompute all 200 terms. Use `-j` to set the number of workers. With 32 workers on a shared server the full check took about ten minutes.

The input is [40 labels and their matrices](check/labels.txt). The program [constructs the algebras](check/rotation.py), [counts flags](check/count.cpp) and [computes the size-ten term](check/ten.py). Seven pairs differ. After summing, the normalized counts are

$$L_{40}(4)\equiv 0,\qquad L_{40}(9)\equiv 3\pmod 5.$$

This checks the finite calculation. Theorem 12 explains why a polynomial would force equality. Separately, [`python3 check/growth.py`](check/growth.py) checks the two five-variable quadratic identities in Section 5.

---

Check the proof in Lean

Download `Higman-Lean.tar.zst` from [Releases](https://github.com/alunik/higman/releases) (978 MiB, 31.9 GB unpacked). Run `tar --zstd -xf Higman-Lean.tar.zst` and follow the enclosed README. The theorem `Higman.forty` is in `lean/Manuscript.lean`. The full build needs substantial memory.

SHA-256 of the download

`d560360f5175294817c7b222a381e9dd2a539282082f965cc0048f0163cde098`
