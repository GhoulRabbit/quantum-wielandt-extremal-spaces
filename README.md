# The sharp quantum Wielandt inequality and its equality cases over arbitrary fields

Zirun Nie · Qiuzhen College, Tsinghua University · Version 1.0 · 26 December 2026

[Paper (PDF)](paper.pdf) · [XeLaTeX source](paper.tex) · [Exact finite checks](check.py) · [Recorded output](check-output.txt)

## The problem and results

For a primitive matrix space $S$ over a field $F$, how many factors of **exactly the same prescribed length** suffice to span $M_n(F)$? Which spaces require the largest length?

* Theorems 1.1 and 1.2 give the sharp index $n^2-n+1$ over every field and classify the maximizers up to similarity over that field. In size two there is one class. In each size $n\ge3$ there are two, both pencils containing a rank-one matrix.
* Theorem 11.1 gives the sharp value $n^2-n$ under the exclusion of rank-one matrices for $n\ge3$. The examples still exclude rank-one matrices over the algebraic closure.
* Corollary 12.1 counts all extremal spaces over a finite field. Theorem 13.1 classifies extremal quantum channels up to unitary conjugacy for both the strict-positivity index and the full Choi-rank index.

The main problem is [Shitov's Question 2](https://rxiv.org/pdf/2308.0028v1.pdf). [Yu's December 2026 preprint](https://doi.org/10.5281/zenodo.25127616) gives the complex upper bound and leaves the arbitrary-field bound and equality classification open in Section 10. The two families are those of [Vats, Theorem 4.1](https://doi.org/10.5281/zenodo.24796244). The manuscript gives the proof, full attributions and an acknowledgment of AI assistance.

## Reproduction

Run from the directory containing these five files with Python 3.10 or newer. The program uses only the standard library.

```sh
python -B check.py
```

Compare stdout with [check-output.txt](check-output.txt), ignoring platform line endings. A failed assertion terminates the program.

The program enumerates every two-dimensional subspace over the binary field in sizes two and three and tests its exact powers. It separately generates the similarity orbits and compares the entire sets of extremal pencils. It also checks the two normal forms, the examples without rank-one generators, their deficient columns and the binary-period counting lemma over the ranges given in the paper. These computations supplement the proofs. They do not constitute a formal verification of the general theorems.

To typeset the paper, use XeLaTeX with Times New Roman and TeX Gyre Termes Math installed. Run twice to resolve all references.

```sh
xelatex -no-shell-escape -halt-on-error paper.tex
xelatex -no-shell-escape -halt-on-error paper.tex
```

## Citation

Zirun Nie. *The sharp quantum Wielandt inequality and its equality cases over arbitrary fields*. Preprint, version 1.0, 26 December 2026.

Search terms include the quantum Wielandt inequality, injectivity length of matrix product states, eventually full Kraus rank, exact-length matrix words, extremal primitive spaces, 量子 Wielandt 不等式, 矩阵乘积态的单射长度, 定长矩阵乘积 and 极值矩阵空间分类.

## Problem and version links

[Yi Yu, Section 10, Discussion](https://doi.org/10.5281/zenodo.25127616) · [Paper page](https://ghoulrabbit.github.io/quantum-wielandt-extremal-spaces/) · [Version 1.0](https://github.com/GhoulRabbit/quantum-wielandt-extremal-spaces/tree/v1.0) · [Citation](CITATION.cff)

Does the sharp complex bound for the quantum Wielandt inequality hold over every field? Which matrix spaces attain it? Equality forces the entire generating space to be a pencil containing a rank-one matrix. We recover both families of Vats and prove they exhaust the possibilities for n≥3. In size two there is one class. We count all the extremizers over finite fields and classify the extremal quantum channels up to unitary conjugacy.

矩阵乘积态的单射长度在任意域上的最优上界是 n²−n+1。达到上界的生成空间必为二维并含秩一矩阵。n≥3 时恰有两个相似类，二阶恰有一个。n≥3 且生成空间中没有秩一矩阵时，最优上界降至 n²−n。还给出有限域计数与极值量子信道的酉共轭分类。
