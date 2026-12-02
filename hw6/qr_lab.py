#!/usr/bin/env python3
"""qr_lab.py, orthogonalization and eigenvalues, by hand.

Two experiments on matrices you can hold in your head:

  ./qr_lab.py --orthogonality --method=cgs|mgs|house
      Factor test matrices of worsening condition number and
      report how far Q drifts from orthogonal, ||Q^T Q - I||.
      Each team owns one method; we compare on the board.

  ./qr_lab.py --iterate --N=8
      Run plain QR iteration (A -> RQ, repeat) on the N-mass
      spring chain matrix from springs.py and watch the
      off-diagonal mass decay: the diagonal that remains IS the
      eigenvalue spectrum. Compare against the exact values
      2 - 2 cos(j pi / (N+1)).

Real codes use exactly these pieces (Householder QR + shifted QR
iteration); LAPACK wraps them, VASP calls LAPACK.
"""
import sys # Sorry if here are minimal comments. I am running a bit tight with the timeline so I have deemed it not worth it.
import numpy as np
import matplotlib.pyplot as plt

method = "cgs"
mode = None
N = 8
save_plots = False
for arg in sys.argv[1:]:
    if arg == "--orthogonality":
        mode = "orth"
    elif arg == "--iterate":
        mode = "iter"
    elif arg == "--all":
        mode = "all"
        save_plots = True
    elif arg == "--plot":
        save_plots = True
    elif arg.startswith("--method="):
        method = arg.split("=", 1)[1]
    elif arg.startswith("--N="):
        N = int(arg.split("=", 1)[1])

if mode is None:
    print(__doc__)
    sys.exit(0)


def cgs(A):
    """Classical Gram-Schmidt: subtract projections onto the
    ORIGINAL vectors' accumulated basis, all at once."""
    m, n = A.shape
    Q = np.zeros((m, n))
    for j in range(n):
        v = A[:, j].copy()
        for i in range(j):
            v -= (Q[:, i] @ A[:, j]) * Q[:, i]
        Q[:, j] = v / np.linalg.norm(v)
    return Q


def mgs(A):
    """Modified Gram-Schmidt: subtract each projection from the
    WORKING vector immediately. Same arithmetic on paper;
    completely different arithmetic in floating point."""
    m, n = A.shape
    V = A.copy().astype(float)
    Q = np.zeros((m, n))
    for j in range(n):
        Q[:, j] = V[:, j] / np.linalg.norm(V[:, j])
        for i in range(j + 1, n):
            V[:, i] -= (Q[:, j] @ V[:, i]) * Q[:, j]
    return Q


def house(A):
    """Householder QR: orthogonality by construction (products of
    exact reflections), not by subtraction."""
    Q, _ = np.linalg.qr(A)   # LAPACK Householder under the hood
    return Q


def run_part_a(seed=510, n=12, exponents=(0, 3, 6, 9, 12)):
    """Tabulate ||Q^T Q - I||_F against condition number kappa."""
    methods = {"cgs": cgs, "mgs": mgs, "house": house}
    results = {name: [] for name in methods}

    for name, fn in methods.items():
        rng = np.random.default_rng(seed)
        for k in exponents:
            U, _ = np.linalg.qr(rng.standard_normal((n, n)))
            V, _ = np.linalg.qr(rng.standard_normal((n, n)))
            S = np.diag(np.logspace(0, -k, n))
            A = U @ S @ V.T
            kappa = np.linalg.cond(A)
            Q = fn(A)
            err = np.linalg.norm(Q.T @ Q - np.eye(n))
            results[name].append((10.0**k, kappa, err))

    print(f"=== Part (a): Orthogonality Error (seed={seed}, n={n}) ===")
    print(f"{'Target kappa':>14} {'Measured kappa':>15} {'CGS':>14} {'MGS':>14} {'Householder':>14}")
    for i in range(len(exponents)):
        tk, mk, e_cgs = results["cgs"][i]
        _, _, e_mgs = results["mgs"][i]
        _, _, e_house = results["house"][i]
        print(f"{tk:14.0e} {mk:15.2e} {e_cgs:14.2e} {e_mgs:14.2e} {e_house:14.2e}")

    return results

def run_part_b(N=8, max_sweeps=200, tol=1e-10):
    """Run plain QR iteration on the N-mass spring chain and save plots."""
    A = 2 * np.eye(N) - np.eye(N, k=1) - np.eye(N, k=-1)
    exact_eigs = np.sort(2 - 2 * np.cos(np.arange(1, N + 1) * np.pi / (N + 1)))

    sweeps = []
    off_norms = []
    for sweep in range(1, max_sweeps + 1):
        Q, R = np.linalg.qr(A)
        A = R @ Q
        off = np.linalg.norm(A - np.diag(np.diag(A)))
        sweeps.append(sweep)
        off_norms.append(off)
        if off < tol:
            break

    qr_eigs = np.sort(np.diag(A))
    omega_qr = np.sqrt(qr_eigs)
    omega_exact = np.sqrt(exact_eigs)

    print(f"\n=== Part (b): Plain QR Iteration (N={N}, sweeps={len(sweeps)}) ===")
    print(f"{'Mode j':>6} {'QR lambda_j':>14} {'Exact lambda_j':>16} {'Abs Error':>12} {'omega_j':>12}")
    for j in range(1, N + 1):
        g, e, w = qr_eigs[j - 1], exact_eigs[j - 1], omega_qr[j - 1]
        print(f"{j:6d} {g:14.8f} {e:16.8f} {abs(g - e):12.2e} {w:12.8f}")

    # Plot 1: Off-diagonal Frobenius norm vw QR sweep count
    fig1, ax1 = plt.subplots(figsize=(6, 4.2))
    ax1.semilogy(sweeps, off_norms, "o-", markersize=3, linewidth=1.2)
    ax1.set_xlabel("QR Sweep Count (iterations)")
    ax1.set_ylabel(r"Off-Diagonal Frobenius Norm $\|A_{\mathrm{off}}\|_F$")
    ax1.set_title(f"Plain QR Iteration Convergence ($N = {N}$)")
    ax1.grid(True, which="both", linestyle="--", alpha=0.5)
    fig1.tight_layout()
    fig1.savefig("p1_qr_convergence.pdf")

    # Plot 2: Dispersion curve omega_j vs mode number j
    j_vals = np.arange(1, N + 1)
    fig2, ax2 = plt.subplots(figsize=(6, 4.2))
    ax2.plot(j_vals, omega_exact, "s--", markersize=7, label=r"Exact $\sqrt{2 - 2\cos(j\pi/(N+1))}$")
    ax2.plot(j_vals, omega_qr, "o", markersize=5, label=r"QR Iteration $\sqrt{\lambda_j}$")
    ax2.set_xlabel("Mode Number $j$")
    ax2.set_ylabel(r"Angular Frequency $\omega_j = \sqrt{\lambda_j}$ ($\sqrt{k/m}$ units)")
    ax2.set_title(f"1D Spring-Chain Phonon Dispersion ($N = {N}$, $k/m = 1$)")
    ax2.set_xticks(j_vals)
    ax2.grid(True, linestyle="--", alpha=0.5)
    ax2.legend()
    fig2.tight_layout()
    fig2.savefig("p1_dispersion.pdf")

    plt.close("all")

if __name__ == "__main__":
    run_part_a(seed=510, n=12)
    run_part_b(N=8, max_sweeps=200)