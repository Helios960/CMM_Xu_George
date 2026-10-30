import numpy as np
import matplotlib.pyplot as plt
import argparse
import time

def simulate_mixing(seed, Lx=60, Ly=40, sweeps=200, snapshot_sweeps=(0, 20, 50, 200)):
    rng = np.random.default_rng(seed)
    
    # NUmber meanings: 0: empty, 1: species A, 2: species B
    grid = np.zeros((Lx, Ly), dtype=np.int8)
    grid[0:20, :] = 1
    grid[40:60, :] = 2
    
    # We store particle coordinates directly in an array: shape (1600, 2)
    # This avoids calling np.nonzero() literally millions of times. Very bad the old code was.
    p_coords = np.argwhere(grid > 0)
    total_particles = len(p_coords)
    
    # Map from lattice position (x, y) to index in p_coords
    # -1 means unoccupied
    pos_to_pid = np.full((Lx, Ly), -1, dtype=np.int32)
    for p_id, (px, py) in enumerate(p_coords):
        pos_to_pid[px, py] = p_id

    # 0: +x, 1: -x, 2: +y, 3: -y
    dx_lut = np.array([1, -1, 0, 0], dtype=np.int32)
    dy_lut = np.array([0, 0, 1, -1], dtype=np.int32)
    
    snapshots_A = {}
    snapshots_B = {}
    
    if 0 in snapshot_sweeps:
        snapshots_A[0] = np.sum(grid == 1, axis=1)
        snapshots_B[0] = np.sum(grid == 2, axis=1)
        
    for s in range(1, sweeps + 1):
        # 1 sweep = total_particles move attempts
        rand_pids = rng.integers(0, total_particles, size=total_particles)
        rand_dirs = rng.integers(0, 4, size=total_particles)
        
        for p_id, d in zip(rand_pids, rand_dirs):
            x, y = p_coords[p_id]
            nx = x + dx_lut[d]
            ny = (y + dy_lut[d]) % Ly  # Periodic in y
            
            # Wall boundary in x
            if 0 <= nx < Lx:
                # Excluded volume check: site must be unoccupied
                if grid[nx, ny] == 0:
                    species = grid[x, y]
                    grid[nx, ny] = species
                    grid[x, y] = 0
                    
                    # Update coordinate and lookup tables
                    p_coords[p_id, 0] = nx
                    p_coords[p_id, 1] = ny
                    pos_to_pid[nx, ny] = p_id
                    pos_to_pid[x, y] = -1
                    
        if s in snapshot_sweeps:
            snapshots_A[s] = np.sum(grid == 1, axis=1)
            snapshots_B[s] = np.sum(grid == 2, axis=1)
            
    # Conservation validation
    assert np.sum(grid == 1) == 800, "Conservation violated for A"
    assert np.sum(grid == 2) == 800, "Conservation violated for B"
    
    return snapshots_A, snapshots_B

def run_mixing():
    print("Running the script for mixing bonus with excluded volume")
    seed_base = 4040
    num_trials = 100
    Lx = 60
    snapshot_sweeps = [0, 20, 50, 200]
    
    avg_A = {s: np.zeros(Lx) for s in snapshot_sweeps}
    avg_B = {s: np.zeros(Lx) for s in snapshot_sweeps}
    
    t0 = time.perf_counter()
    print(f"Running single trial (seed={seed_base})...")
    single_A, single_B = simulate_mixing(seed=seed_base, snapshot_sweeps=snapshot_sweeps)
    print("Single trial finished: Particle conservation verified.")
    
    print(f"Averaging over {num_trials} trials...")
    for trial in range(num_trials):
        if (trial + 1) % 20 == 0:
            print(f"  Completed {trial + 1}/{num_trials} trials...")
        s_A, s_B = simulate_mixing(seed=seed_base + trial + 1, snapshot_sweeps=snapshot_sweeps)
        for s in snapshot_sweeps:
            avg_A[s] += s_A[s] / num_trials
            avg_B[s] += s_B[s] / num_trials
            
    elapsed = time.perf_counter() - t0
    print(f"Total time for 100 trials: {elapsed:.2f} s")
            
    x_axis = np.arange(Lx)
    fig, axs = plt.subplots(2, 2, figsize=(12, 8), sharex=True, sharey=True)
    
    for i, s in enumerate(snapshot_sweeps):
        ax = axs.flatten()[i]
        ax.plot(x_axis, single_A[s], 'b:', alpha=0.4, label='Species A (Single)')
        ax.plot(x_axis, single_B[s], 'r:', alpha=0.4, label='Species B (Single)')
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
        print("This section is not specified")