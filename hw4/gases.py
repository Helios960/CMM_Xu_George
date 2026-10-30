import numpy as np
import matplotlib.pyplot as plt
import argparse

def simulate_mixing(seed, Lx=60, Ly=40, sweeps=200, snapshot_sweeps=(0, 20, 50, 200)):
    rng = np.random.default_rng(seed)
    
    # Number meanings ar4e 0: empty, 1: species A, 2: species B
    grid = np.zeros((Lx, Ly), dtype=np.int8)
    grid[0:20, :] = 1
    grid[40:60, :] = 2
    
    n_A_init = np.sum(grid == 1)
    n_B_init = np.sum(grid == 2)
    total_particles = n_A_init + n_B_init
    
    # The directions we set in form (dx, dy)
    directions = [(1, 0), (-1, 0), (0, 1), (0, -1)]
    
    snapshots_A = {}
    snapshots_B = {}
    
    if 0 in snapshot_sweeps:
        snapshots_A[0] = np.sum(grid == 1, axis=1)
        snapshots_B[0] = np.sum(grid == 2, axis=1)
        
    for s in range(1, sweeps + 1):
        for _ in range(total_particles):
            xs, ys = np.nonzero(grid)
            idx = rng.integers(0, len(xs))
            x, y = xs[idx], ys[idx]
            species = grid[x, y]
            
            # We pick random neighbor
            d_idx = rng.integers(0, 4)
            dx, dy = directions[d_idx]
            nx = x + dx
            ny = (y + dy) % Ly # This is the periodic boundary in y
            
            # Wall boundary in x
            if 0 <= nx < Lx:
                # Excluded volume check
                if grid[nx, ny] == 0:
                    grid[nx, ny] = species
                    grid[x, y] = 0
                    
        if s in snapshot_sweeps:
            snapshots_A[s] = np.sum(grid == 1, axis=1)
            snapshots_B[s] = np.sum(grid == 2, axis=1)
            
    # Our conservation check
    assert np.sum(grid == 1) == n_A_init, "Conservation voilated for A"
    assert np.sum(grid == 2) == n_B_init, "COnservation violated for B"
    
    return snapshots_A, snapshots_B

def run_mixing():
    print("RUnning the script for mixing bonus with excluded volume")
    seed_base = 4040
    num_trials = 100
    Lx = 60
    snapshot_sweeps = [0, 20, 50, 200]
    
    avg_A = {s: np.zeros(Lx) for s in snapshot_sweeps}
    avg_B = {s: np.zeros(Lx) for s in snapshot_sweeps}
    
    print(f"Running single trial (seed={seed_base})...")
    single_A, single_B = simulate_mixing(seed=seed_base, snapshot_sweeps=snapshot_sweeps)
    print("Single trial finished: Particle conservation verified.")
    
    print(f"Averaging over {num_trials} trials...")
    for trial in range(num_trials):
        s_A, s_B = simulate_mixing(seed=seed_base + trial + 1, snapshot_sweeps=snapshot_sweeps)
        for s in snapshot_sweeps:
            avg_A[s] += s_A[s] / num_trials
            avg_B[s] += s_B[s] / num_trials
            
    x_axis = np.arange(Lx)
    fig, axs = plt.subplots(2, 2, figsize=(12, 8), sharex=True, sharey=True)
    
    for i, s in enumerate(snapshot_sweeps):
        ax = axs.flatten()[i]
        # Single trial (dotted)
        ax.plot(x_axis, single_A[s], 'b:', alpha=0.4, label='Species A (Single)')
        ax.plot(x_axis, single_B[s], 'r:', alpha=0.4, label='Species B (Single)')
        # 100 trials average (solid)
        ax.plot(x_axis, avg_A[s], 'b-', label='Species A (Averaged)')
        ax.plot(x_axis, avg_B[s], 'r-', label='Species B (Averaged)')
        
        ax.set_title(f"Sweep {s}")
        ax.set_xlabel("x (column)")
        ax.set_ylabel("Column Density n(x)")
        ax.legend(fontsize='small')
        
    plt.tight_layout()
    plt.savefig('bonus_mixing.pdf', bbox_inches='tight')
    plt.close()

if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--part", type=str, required=True, help="Assignment part (e.g. bonus)")
    args = parser.parse_args()
    
    if args.part == "bonus":
        run_mixing()
    else:
        print("This section i snot specified")