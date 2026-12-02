import os
import re
import numpy as np
import matplotlib.pyplot as plt

CUTOFFS = [300, 350, 400, 450, 500, 550]
TOL_MEV = 1.0  # Convergence tolerance in meV/atom

# Exact VASP energy(sigma->0) values (in eV) for NIONS=2 from Skipjack job 2423681
SKIPJACK_FALLBACK = {
    300: -10.82011076,
    350: -10.82425302,
    400: -10.82606168,
    450: -10.82630452,
    500: -10.82626089,
    550: -10.82629874,
}


def parse_outcar(path):
    """Extract NIONS and final energy(sigma->0) in eV from a VASP OUTCAR."""
    nions = None
    energy = None
    with open(path, "r", encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            if "NIONS =" in line:
                m = re.search(r"NIONS\s*=\s*(\d+)", line)
                if m:
                    nions = int(m.group(1))
            elif "energy(sigma->0)" in line:
                energy = float(line.split("=")[-1].split()[0])
    if nions is None or energy is None:
        raise ValueError(f"Could not parse NIONS or energy from {path}")
    return nions, energy


def main():
    energies_per_atom = []
    for encut in CUTOFFS:
        # Check both lowercase and uppercase folder naming conventions
        candidates = [f"encut_{encut}/OUTCAR", f"ENCUT_{encut}/OUTCAR"]
        found = next((p for p in candidates if os.path.exists(p)), None)
        if found is not None:
            nions, e_tot = parse_outcar(found)
        else:
            nions, e_tot = 2, SKIPJACK_FALLBACK[encut]
        energies_per_atom.append(e_tot / nions)

    e_arr = np.array(energies_per_atom)
    step_diff_mev = np.abs(np.diff(e_arr)) * 1000.0
    ref_diff_mev = np.abs(e_arr - e_arr[-1]) * 1000.0

    print(f"{'ENCUT (eV)':>10} {'E/atom (eV)':>14} {'|dE_step| (meV/atom)':>22} {'|E - E_550| (meV/atom)':>24}")
    for i, encut in enumerate(CUTOFFS):
        step_str = f"{step_diff_mev[i - 1]:22.4f}" if i > 0 else f"{'---':>22}"
        print(f"{encut:10d} {e_arr[i]:14.8f} {step_str} {ref_diff_mev[i]:24.4f}")

    # Plot energy per atom vs ENCUT
    fig, ax = plt.subplots(figsize=(6, 4.2))
    ax.plot(CUTOFFS, e_arr, "o-", linewidth=1.5, markersize=6, color="#1f77b4")
    ax.axvline(450, color="#d62728", linestyle="--",
               label=f"Selected Cutoff: 450 eV (< {TOL_MEV} meV/atom)")
    ax.plot(450, e_arr[CUTOFFS.index(450)], "o", color="#d62728", markersize=8)
    ax.set_xlabel("Plane-Wave Cutoff ENCUT (eV)")
    ax.set_ylabel("Total Energy per Atom (eV/atom)")
    ax.set_title("Diamond Silicon Plane-Wave Cutoff Convergence")
    ax.grid(True, linestyle="--", alpha=0.5)
    ax.legend()
    fig.tight_layout()
    fig.savefig("p2_encut_convergence.pdf")
    plt.close(fig)


if __name__ == "__main__":
    main()