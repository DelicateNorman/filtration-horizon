# How far do two thermometers reach?

[17-page note](proof.pdf) · [Text](proof.md) · [Layout](layout.tex) · [Selected technical record](trace.jsonl)

This is a pressure-extrapolation question for an ideal isotropic plasma undergoing collisionless velocity filtration. The mixture weights are **pressure** fractions, the independent coordinate is potential energy in base thermal units, and the only data are the ratio of two ideal temperature readings throughout a unit interval. See §§1–3. We ask for existence and value of the limiting worst relative discrepancy one logarithmic distance away. The note gives the sharp scale of uniform recovery, not the critical value.

## Check the finite example

Use Python 3.12 with assertions enabled. Tested with:

```sh
python -m pip install python-flint==0.9.0 mpmath==1.3.0
python mixture.py
python moments.py
```

[mixture.py](mixture.py) parses the decimal parameters as exact fractions, normalizes total mass and inverse-temperature mean, then uses 220-bit Arb arithmetic. For each of 256 cells it expands the **combined signed** diagnostic residual to order seven about the midpoint and bounds its remainder over the cell. It checks the entire interval, not only sampled values. With tolerance 1e-7 the maximum ratio discrepancy is bounded above by 5.48e-8 and exceeds 5e-8 already at zero. The extrapolated pressure divided by the reference pressure at 7 log(10) lies between 0.34997 and 0.34998.

[moments.py](moments.py) takes the same raw decimals but recomputes normalized weights independently and integrates the energy distribution at four potential levels. It also compares a Bessel transform with its analytic expression and the Fourier multiplier with a beta integral, at 54 decimal digits. These are numerical checks only. The earlier exploratory line in the trace for six components includes the relative pressure at **16**, prior to certification at **7 log(10)**. The final finite result uses the latter point.

The analytic upper and lower results do not depend on these calculations. The six-component example is not claimed to be worst possible or a sequence as tolerance tends to zero. The implicit construction in §§10–14 proves existence of a family with nonvanishing relative error; no numerical inverse-function radius is needed.

Build the paper with Pandoc and TeX Live including newtx and sourcesanspro:

```sh
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=1.15in -V papersize:a4 -V fontsize=12pt -V colorlinks=true -V fontfamily=newtxtext
```

## Scope and sources

See §17. The problem does not assume that any measured corona has the reference distribution. It differs from [PC-1749](https://openrsi.foundation/openrsi-physics/commons/p/PC-001749/) and [PC-8459](https://openrsi.foundation/openrsi-physics/commons/p/PC-008459/), which ask about sustaining suprathermal populations. It also differs from direct observations of a Laplace transform. We searched Physics Commons, GitHub issues, arXiv, Crossref, DataCite and OpenAlex on 26 December 2026 for coronal diagnostic ratios, free-free emission, velocity filtration, Maxwellian mixtures and extrapolation of completely monotone functions. We did not find a resolution of this critical error problem. The search has date and indexing limits.

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal proposers including supervision and computing resources. OpenAI Codex (gpt-6.3-astra xhigh) assisted with research, analysis, code, verification and writing. Additional tools include Python, SciPy, NumPy, python-flint, mpmath, Ruff, Pandoc, TeX Live, Poppler, ImageMagick, curl, Git and GitHub CLI. The JSONL file contains selected redacted tool summaries and excerpts, not a complete session. Text and data CC BY 4.0; code Apache-2.0.
