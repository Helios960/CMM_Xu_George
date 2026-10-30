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

