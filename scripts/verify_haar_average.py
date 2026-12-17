"""Numerical checks for the manuscript (main.tex).

Verifies the closed form  <M>_Haar = 10/3 - pi  for the Haar-averaged
two-qubit non-local nonstabilizerness (NN) with the second-order stabilizer
Renyi entropy, against:

  1. direct quadrature of the x-integral (Sec. 3) and its theta form (App. A);
  2. the closed forms of I_1 and I_2 (Sec. 3, App. D);
  3. the mean of the paper's distribution P(y) (arXiv:2502.06393, App. C);
  4. the SRE formula ln(8/(7+cos 8 theta)) vs. a direct Pauli-sum evaluation
     for cos(theta)|00> + sin(theta)|11>  (App. A; tests the SRE of the Schmidt form, not its minimality);
  5. Monte Carlo over Schmidt spectra of Haar-random two-qubit states:
     a Kolmogorov-Smirnov test of the density P(x) (Sec. 2, App. B) and the mean.

Usage:  python3 scripts/verify_haar_average.py [--samples N] [--seed S]
Requires numpy and scipy.
"""

import argparse

import numpy as np
from scipy.integrate import quad
from scipy.stats import kstest

EXACT = 10 / 3 - np.pi
Y_MAX = np.log(4 / 3)  # maximal two-qubit NN, at theta = pi/8


def nn_of_x(x):
    """NN as a function of the Schmidt weight x = cos^2(theta)."""
    return -np.log(1 + 4 * x * (x - 1) * (1 - 2 * x) ** 2)


def p_of_x(x):
    """Haar density of the (unordered) Schmidt weight x on [0, 1]."""
    return 3 * (1 - 2 * x) ** 2


def p_of_y(y):
    """Distribution of y = NN from the paper (arXiv:2502.06393, App. C)."""
    z = np.sqrt(4 - 3 * np.exp(y))
    a = np.exp(-y / 2) * z
    pref = 3 * np.exp(-y / 2) / (4 * z * np.sqrt(2 * (np.exp(y) - 1)))
    return pref * ((np.exp(y / 2) + z) * np.sqrt(1 - a)
                   + (np.exp(y / 2) - z) * np.sqrt(1 + a))


PAULIS = [
    np.eye(2),
    np.array([[0, 1], [1, 0]]),
    np.array([[0, -1j], [1j, 0]]),
    np.diag([1, -1]),
]


def sre2(psi):
    """Second-order stabilizer Renyi entropy (natural log) of a two-qubit pure state."""
    s = sum(abs(psi.conj() @ np.kron(a, b) @ psi) ** 4
            for a in PAULIS for b in PAULIS)
    return -np.log(s / 4)


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--samples", type=int, default=400_000)
    parser.add_argument("--seed", type=int, default=1)
    args = parser.parse_args()

    print(f"exact 10/3 - pi          = {EXACT:.15f}")

    # 1. Quadrature in x and theta.
    y_x = quad(lambda x: nn_of_x(x) * p_of_x(x), 0, 1, epsabs=1e-14)[0]
    y_t = quad(lambda t: 3 * np.cos(2 * t) ** 2 * np.sin(2 * t)
               * np.log(8 / (7 + np.cos(8 * t))),
               0, np.pi / 2, limit=200, epsabs=1e-14)[0]
    print(f"x-integral (Sec. 3)      = {y_x:.15f}")
    print(f"theta-integral (App. A)  = {y_t:.15f}")

    # 2. Sub-integrals.
    i1 = quad(lambda u: u**2 * np.log(1 + u**6), 0, 1)[0]
    i2 = quad(lambda u: u**2 * np.log(1 + u**2), 0, 1)[0]
    print(f"I_1 numeric / closed     = {i1:.15f} / {(np.log(2) - 2 + np.pi / 2) / 3:.15f}")
    print(f"I_2 numeric / closed     = {i2:.15f} / {np.log(2) / 3 - np.pi / 6 + 4 / 9:.15f}")

    # 3. Paper's P(y): normalisation and mean.
    norm = quad(p_of_y, 0, Y_MAX, limit=400)[0]
    mean = quad(lambda y: y * p_of_y(y), 0, Y_MAX, limit=400)[0]
    print(f"paper P(y): norm, mean   = {norm:.12f}, {mean:.12f}")

    # 4. SRE formula vs. Pauli sum for the Schmidt-form state.
    for t in [0.1, 0.3, np.pi / 8, 0.7]:
        psi = np.array([np.cos(t), 0, 0, np.sin(t)])
        print(f"theta={t:.4f}: Pauli sum {sre2(psi):.15f}, "
              f"formula {np.log(8 / (7 + np.cos(8 * t))):.15f}")

    # 5. Monte Carlo: Haar state = normalised complex Gaussian 2x2 matrix;
    #    Schmidt weights are its squared singular values.
    rng = np.random.default_rng(args.seed)
    g = (rng.normal(size=(args.samples, 2, 2))
         + 1j * rng.normal(size=(args.samples, 2, 2)))
    g /= np.sqrt((abs(g) ** 2).sum(axis=(1, 2)))[:, None, None]
    x = np.linalg.svd(g, compute_uv=False)[:, 0] ** 2

    # 5a. Check the Haar density P(x) of Sec. 2. SVD orders the singular values,
    #     so x >= 1/2, with density 6(1-2x)^2 and CDF (2x-1)^3 on [1/2, 1].
    ks = kstest(x, lambda t: np.clip(2 * t - 1, 0, 1) ** 3)
    print(f"Kolmogorov-Smirnov test of P(x): D = {ks.statistic:.5f}, "
          f"p-value = {ks.pvalue:.3f}")

    # 5b. Mean of the NN over the sampled spectra.
    y = nn_of_x(x)
    err = y.std() / np.sqrt(args.samples)
    print(f"Monte Carlo (N={args.samples}, seed={args.seed}) = "
          f"{y.mean():.5f} +- {err:.5f}  ({(y.mean() - EXACT) / err:+.1f} sigma)")


if __name__ == "__main__":
    main()
