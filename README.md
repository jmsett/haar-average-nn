# Haar-averaged two-qubit non-local nonstabilizerness

Juan Manuel Henning and Salwa Shaglel, Institute for Quantum Inspired and Quantum Optimization, Hamburg University of Technology (TUHH).

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25194900.svg)](https://doi.org/10.5281/zenodo.25194900)

## Result

Qian & Wang ([arXiv:2502.06393](https://arxiv.org/abs/2502.06393), Phys. Rev. A **111**, 052443 (2025)) showed that the non-local nonstabilizerness (NN, based on the second-order stabilizer Rényi entropy) of a two-qubit pure state depends only on its entanglement spectrum. They computed its Haar average numerically (≈ 0.1917) and left a closed form open. The closed form is

$$\langle \mathcal{M} \rangle_{\mathrm{Haar}} = \frac{10}{3} - \pi \approx 0.191741 .$$

## Earlier public appearances of this result

We were not the first to post this value. All earlier postings we know of are on GitHub and are not peer-reviewed. Times are in UTC.

| Date | What | Link |
|---|---|---|
| 14 Oct 2026, 01:09 | GitHub issue posted by an automated account: the statement, a proof sketch via an explicit antiderivative evaluated along two branches, and numerical checks. It already contains the reduction to $-3\int_0^1 t^2\ln(t^4-t^2+1)\,dt$. | [trureturing #16544](https://github.com/the-omega-institute/trureturing/issues/16544) |
| 14 Oct 2026, 04:31 | Lean 4 proof merged into the same repository (module `NonlocalNonstabilizernessHaarMean`). | [trureturing PR #16570](https://github.com/the-omega-institute/trureturing/pull/16570) |
| 27 Nov 2026 | We obtained the result independently, using Claude Opus 5.5 (self-reported date). | this repository |
| 10 Dec 2026 | A second Lean 4 formalization was released by Lean4Human. | [Lean4Human repository](https://github.com/lean4human/L4H-20261210-015730-963D-QianWangNonlocalNonstabilizernessHaarMean), [release](https://github.com/lean4human/L4H-20261210-015730-963D-QianWangNonlocalNonstabilizernessHaarMean/releases/tag/paper-proof-pr-2-7820d0bf5373e68bae98d592dd340273dd4a7433) |

We thank the authors of these postings; the manuscript cites all three.

## What this repository adds

- **A paper-style derivation** that a reader can follow step by step (`haar_average_NN.pdf`). It includes the Pauli expectation values of the two-qubit Schmidt form, which give the NN formula.
- **A shorter evaluation of the integral.** The factorization $(1+u^2)(1-u^2+u^4)=1+u^6$ splits the logarithm into two textbook integrals. This needs no antiderivative of the full integrand and no branch analysis of $P(y)$.
- **A note for comparing with App. C of Qian & Wang.** We write the Haar spectrum as $\{\cos^2\theta,\sin^2\theta\}$ and use $|\mathcal{M}'|$ in the change of variables to $P(y)$, where their text has $\{\cos\theta,\sin\theta\}$ and $\mathcal{M}'$. This does not affect their $P(y)$ or their average, and our numerical checks agree with both.
- **Reproducible numerical checks** (`scripts/verify_haar_average.py`): numerical integration, the mean of the paper's $P(y)$, the SRE formula against a direct Pauli sum, and Monte Carlo sampling of Haar-random states with a Kolmogorov–Smirnov test.

Further results will be added here as they are obtained.

## Files

- `haar_average_NN.pdf`: the manuscript. Its source is `main.tex`, with one file per section in `sections/`. Build it with `latexmk -pdf -jobname=haar_average_NN main.tex`.
- `scripts/verify_haar_average.py`: all the numerical checks. Run it with `python3 scripts/verify_haar_average.py [--samples N] [--seed S]`. It needs NumPy and SciPy and was tested with Python 3.12, NumPy 1.26 and SciPy 1.11.

## How to cite

```bibtex
@misc{henning2026haar,
  author       = {Henning, Juan Manuel and Shaglel, Salwa},
  title        = {Closed form for the {Haar}-averaged two-qubit non-local nonstabilizerness},
  year         = {2026},
  publisher    = {Zenodo},
  doi          = {10.5281/zenodo.25194900},
  url          = {https://github.com/jmsett/haar-average-nn},
  note         = {The value $10/3-\pi$ appeared earlier in the-omega-institute/trureturing \#16544 and PR \#16570}
}
```

The DOI 10.5281/zenodo.25194900 always resolves to the latest release; the Zenodo page lists the DOI of each version. GitHub's "Cite this repository" button uses `CITATION.cff`.

## License

Code (`scripts/`) is under the MIT License; the manuscript and this README are under CC BY 4.0. See `LICENSE` and `LICENSE-CC-BY-4.0.txt`.

## AI assistance

The result was obtained, and the manuscript, the derivation write-up, the numerical scripts and this README were drafted, with the help of **Claude Opus 5.5** (Anthropic, model ID `claude-opus-5-5`), used through Claude Code. The derivation and numerics were checked by hand and by the script; the authors remain responsible for verifying and for the content.
