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
import sys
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


def run_orthogonality(selected_method):
    fns = {"cgs": cgs, "mgs": mgs, "house": house}
    methods = ["cgs", "mgs", "house"] if selected_method == "all" else [selected_method]
    results = {}
    
    for m_name in methods:
        fn = fns[m_name]
        rng = np.random.default_rng(510)
        rows = []
        for k in [0, 3, 6, 9, 12]:
            n = 12
            U, _ = np.linalg.qr(rng.standard_normal((n, n)))
            V, _ = np.linalg.qr(rng.standard_normal((n, n)))
            S = np.diag(np.logspace(0, -k, n))
            A = U @ S @ V.T
            kappa = np.linalg.cond(A)
            Q = fn(A)
            err = np.linalg.norm(Q.T @ Q - np.eye(n))
            rows.append((10.0**k, kappa, err))
        results[m_name] = rows
    
    if selected_method == "all":
        print("methods = cgs, mgs, house (seed = 510)")
        print(f"{'target kappa':>14} {'measured kappa':>15} "
              f"{'cgs':>15} {'mgs':>15} {"house":>15}")
        for i in range(5):
            tk, mk, e_cgs = results["cgs"][i]
            _, _, e_mgs = results["mgs"][i]
            _, _, e_house = results["house"][i]
            print(f"{tk:14.0e} {mk:15.2e} {e_cgs:15.2e} {e_mgs:15.2e} {e_house:15.2e}")
    else:
        print(f"method = {selected_method} (seed = 510)")
        print(f"{'target kappa':>14} {'measured kappa':>15} "
              f"{'||Q^T Q - I||':>15}")
        for tk, kappa, err in results[selected_method]:
            print(f"{tk:14.0e} {kappa:15.2e} {err:15.2e}")


if mode == "orth":
    fn = {"cgs": cgs, "mgs": mgs, "house": house}[method]
    rng = np.random.default_rng(510)
    print(f"method = {method}")
    print(f"{'target kappa':>14} {'measured kappa':>15} "
          f"{'||Q^T Q - I||':>15}")
    for k in [0, 3, 6, 9, 12]:
        n = 12
        U, _ = np.linalg.qr(rng.standard_normal((n, n)))
        V, _ = np.linalg.qr(rng.standard_normal((n, n)))
        S = np.diag(np.logspace(0, -k, n))
        A = U @ S @ V.T
        kappa = np.linalg.cond(A)
        Q = fn(A)
        err = np.linalg.norm(Q.T @ Q - np.eye(n))
        print(f"{10.0**k:14.0e} {kappa:15.2e} {err:15.2e}")

elif mode == "iter":
    # spring chain: (k/m) tridiag(-1, 2, -1), k/m = 1
    A = 2 * np.eye(N) - np.eye(N, k=1) - np.eye(N, k=-1)
    exact = np.sort(2 - 2 * np.cos(np.arange(1, N + 1) * np.pi
                                   / (N + 1)))
    print(f"N = {N} masses; plain QR iteration A -> R Q")
    print(f"{'sweep':>6} {'off-diagonal norm':>18}")
    for sweep in range(1, 201):
        Q, R = np.linalg.qr(A)
        A = R @ Q
        off = np.linalg.norm(A - np.diag(np.diag(A)))
        if sweep in (1, 5, 10, 25, 50, 100, 200):
            print(f"{sweep:6d} {off:18.2e}")
        if off < 1e-10:
            print(f"{sweep:6d} {off:18.2e}   converged")
            break
    got = np.sort(np.diag(A))
    print("eigenvalues (QR iteration vs exact):")
    for g, e in zip(got, exact):
        print(f"  {g:12.8f}   {e:12.8f}")
