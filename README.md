# First-zero lattice paths in growing dimension

**Asymptotic expansions and terminal distributions**  
Joshua Taylor · Atlanta, Georgia, USA · 13 December 2026

[Read the paper](Taylor-FirstZero.pdf) · [LaTeX source](Taylor-FirstZero.tex) · [Numerical results](results.txt) · [OEIS A263160](https://oeis.org/A263160)

Start with n coordinates, each equal to n. At each step decrease any nonempty subset of coordinates by one. Stop when the first coordinate reaches zero. How many paths are there, and what does a uniformly chosen path look like just before it stops?

Theorem 1.1 gives two correction terms to the leading asymptotic for A263160. Theorem 1.2 describes the joint limiting distribution of path length, penultimate excess, and the number of simultaneous zeros. In particular, the probability of reaching the all-ones vector immediately before stopping tends to one half.

**AI disclosure.** At Joshua Taylor’s request, OpenAI’s ChatGPT selected the problem and generated the mathematical derivations, manuscript text, and verification code. This manuscript has not undergone peer review. Numerical agreement does not establish the proofs.

## Typesetting

The manuscript is self-contained. Run these commands in the extracted directory with a recent TeX Live distribution, or select XeLaTeX in Overleaf.

```sh
xelatex Taylor-FirstZero.tex
xelatex Taylor-FirstZero.tex
```

The document uses the AMS article class, Latin Modern fonts, and an inline bibliography. Joshua Taylor, Atlanta, Georgia, USA. Contact joshua-r-taylor@outlook.com. ChatGPT generated the text, derivations and accompanying code. The distributed PDF includes the three supplementary files as attachments. To restore them after compiling, run python3 attach.py with PyMuPDF installed.

## Numerical replication

Run `python3 verify.py` with Python 3.10 or later. No external Python packages are required for this part. The default run reproduces the diagonal and rectangular data in Tables 1 and 2, including the larger integer computations. For a quicker test run `python3 verify.py 8 16 32`. The file `results.txt` contains output from the complete run. The diagonal errors are fractions, not percentages. The symbol G in the numerical script denotes the coefficient gamma.

## Algebraic replication

With SymPy installed, run `python3 coefficients.py`. This recomputes the expansion from the binomial ratios, centered power sums, grid correction and Stirling terms. It checks coefficient identities only. The uniform estimates and distributional limits are proved analytically in the article.

## Attribution

The leading constant in equation (1.1) appears in D. P. Le (2026), https://doi.org/10.5281/zenodo.24520339. The article gives a self-contained derivation with additional terms and distributional results. The numerical and symbolic checks do not establish priority or constitute formal proof verification.
