import numpy as np
import matplotlib.pyplot as plt
import argparse

def simulate_walks(num_walks, num_steps, seed=2026):
    rng = np.random.default_rng(seed)
    
    # Step directions: 0: +x, 1: -x, 2: +y, 3: -y
    choices = rng.integers(0, 4, size=(num_walks, num_steps))
    
    dx = np.zeros((num_walks, num_steps), dtype=int)
    dy = np.zeros((num_walks, num_steps), dtype=int)
    
    dx[choices == 0] = 1
    dx[choices == 1] = -1
    dy[choices == 2] = 1
    dy[choices == 3] = -1
    
    x = np.hstack([np.zeros((num_walks, 1), dtype=int), np.cumsum(dx, axis=1)])
    y = np.hstack([np.zeros((num_walks, 1), dtype=int), np.cumsum(dy, axis=1)])
    
    return x, y

def run_2a():
    print("Running the script for part 2a for 2D random walk moments")
    seed = 2026
    num_walks = 50000
    num_steps = 100
    print(f"Seed: {seed} / Walks: {num_walks} / Steps: {num_steps}")
    
    x, y = simulate_walks(num_walks, num_steps, seed=seed)
    t = np.arange(0, num_steps + 1)
    
    mean_x = np.mean(x, axis=0)
    mean_x2 = np.mean(x**2, axis=0)
    
    fig, axs = plt.subplots(1, 2, figsize=(12, 5))
    
    axs[0].plot(t, mean_x, label=r'$\langle xₙ \rangle$')
    axs[0].axhline(0, color='gray', linestyle=':')
    axs[0].set_title(r"First Moment $\langle xₙ \rangle$ vs $n$")
    axs[0].set_xlabel("Step number n (time t)")
    axs[0].set_ylabel(r"$\langle xₙ \rangle$ (lattice spacings)")
    axs[0].legend()
    
    axs[1].plot(t, mean_x2, label=r'$\langle xₙ² \rangle$')
    axs[1].plot(t, 0.5 * t, 'r--', label=r'Expected: $\frac{1}{2}t$')
    axs[1].set_title(r"Second Moment $\langle xₙ² \rangle$ vs $n$")
    axs[1].set_xlabel("Step number n (time t)")
    axs[1].set_ylabel(r"$\langle xₙ² \rangle$ (lattice spacings²)")
    axs[1].legend()
    
    plt.tight_layout()
    plt.savefig('p2a_walk_moments.pdf', bbox_inches='tight')
    plt.close()
    
    
