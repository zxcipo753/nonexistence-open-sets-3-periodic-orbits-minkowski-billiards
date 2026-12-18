# Nonexistence of open sets of regular 3-periodic orbits in smooth positively curved planar Minkowski billiards

Qian Peng and Peiwei Wu · December 18, 2026 · v1.1.0

Correspondence: Qian Peng, qianpeng@student.unimelb.edu.au

## The result

Let the table be a bounded strictly convex planar domain and the metric a
strictly convex reversible Minkowski norm smooth off the origin. If the
table boundary and dual unit oval are smooth and have everywhere positive
curvature, the regular fixed set of the third billiard iterate has empty
interior. This is not a measure-zero assertion.

`main.pdf` contains the proof. Sections 2–6 pass from a hypothetical open
family to six algebraic contact germs. Sections 7–9 show that the curves
are pairwise distinct within each parity and force six cubics by counting
ramified sheets. Section 10 rules out the two possible types of folds.

## Build the manuscript

From this directory run:

```sh
tectonic main.tex
```

The bibliography is included in `main.tex`. Tectonic may fetch missing
TeX resources on first use; with a populated cache use `tectonic -C main.tex`.
No computation by `verify.py` is needed to typeset or read the paper.

## Replay the checks

Use Python with SymPy and python-flint installed. The tested environment
is Python 3.13.5, SymPy 1.14.0 and python-flint 0.9.0. For example, in
a fresh Python environment:

```sh
python3 -m pip install sympy==1.14.0 python-flint==0.9.0
python3 -B verify.py
```

If a system Python lacks the dependencies, the script can retry with a
system-wide Conda installation on Unix. An active virtual environment
takes precedence. The verifier uses one arithmetic thread, exact
coefficients, no random samples, no network and no input files. Run with
assertions enabled. A failed assertion or missing dependency gives a nonzero
exit status. A successful run prints `PASS` lines and exits with status 0.

With no `--only` option the script runs both the manuscript checks and a
separate algebra calculation.

### Manuscript supplement

- `--only folds` runs the full manuscript supplement. It includes the group
  checks, the cyclic-word enumeration under the stated exclusions, and
  selected action, projection, quadratic, fold-response, cusp, trace and
  cubic identities from Sections 5–10. It checks both components of
  `X(-s/2) - X(s)` and tangency, then factors the homogenized example at
  infinity and verifies the three simple points `[0:1:0]`, `[3:2:0]` and
  `[3:-2:0]`.
- `--only groups` checks the off-graph orbit and enumerates all 60 subgroups
  of the product of two symmetric groups on three letters. For the eight
  subgroups surjective on both factors it tests all nine mark pairs and
  checks for a one-sided transposition in either factor.

These computations do not verify the geometric arguments or prove
nonexistence. In particular, enumeration does not derive the geometric
exclusions or the inertia actions.

### Separate algebra calculation

`--only horizontal` checks the internal consistency of a moving-frame
calculation outside the manuscript supplement. `frame()` checks coordinate
substitutions. In `horizontal()`, the tuples `across` and `along` give the
coefficients of the derivations `S` and `T` in the variable order
`(m, n, z, F, x, y, psi, X, M)`. The calculation takes place over the
rational function field in these variables, where all denominators and
pivots used in division are nonzero. With `A = amp` and `G = total`, it
solves successive rows of `[S,T] - A T + G S`. The first eight components
vanish. The ninth reduced numerator has 314100 terms and multidegree
`(7, 8, 15, 4, 13, 12, 4, 3, 2)`. This does not exclude a family in its
zero set.

## Citation and license

`CITATION.cff` lists the preferred citation with the Zenodo concept DOI
`10.5281/zenodo.25370619` (all releases). `.zenodo.json` contains the
descriptive metadata. The package is distributed under the MIT license
in `LICENSE`.
