# Toggling in w₀(c) root order is conjugate to rowmotion

Samson Fraser

Paper: [`toggle-w0c-conjugacy.pdf`](toggle-w0c-conjugacy.pdf) (LaTeX source: `main.tex`)

Fix a Coxeter element *c* and toggle the positive roots in the inversion order of the *c*-sorting word of w₀. In every finite crystallographic type, and in types H₃ and I₂(m), this product is conjugate to rowmotion, for combinatorial, piecewise-linear and birational toggles. This proves a conjecture of H. Thomas and settles AIM Conjecture 3.2 (2015).

## Code

`anc/` contains the computations referred to in the paper. The proofs use them only in type H₃; the rest are independent checks. [`anc/README.md`](anc/README.md) lists each claim with its command and expected output.

Requirements: Python 3.11 with `sympy`, `networkx` and `python-flint`, and a C++17 compiler.

```bash
cd anc/code
python3 diamond.py
g++ -O2 -o fastcheck fastcheck.cpp && ./fastcheck E 8
python3 h3run.py
cd ../h3_certificate && python3 h3_sym_half.py
```

Code archive: [doi:10.5281/zenodo.23602944](https://doi.org/10.5281/zenodo.23602944)

## Building the paper

Run `pdflatex main.tex` twice. No `.bib` file is needed.

## License

[CC BY 4.0](LICENSE)
