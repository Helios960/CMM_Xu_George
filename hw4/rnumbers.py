import argparse
import time
import numpy as np
import matplotlib.pyplot as plt


def box_muller(rng, n_samples):
    n_pairs = int(np.ceil(n_samples / 2))
    u1 = rng.uniform(0.0, 1.0, size=n_pairs)
    u2 = rng.uniform(0.0, 1.0, size=n_pairs)
    
    # We now try to avoid zero inside log
    u1 = np.maximum(u1, np.finfo(float).tiny)
    
    r = np.sqrt(-2.0 * np.log(u1))
    theta = 2.0 * np.pi * u2
    
    z0 = r * np.cos(theta)
    z1 = r * np.sin(theta)
    
    return np.concatenate([z0, z1])[:n_samples]

def clt_gaussian(rng, n_samples, n_sum=12):
    # This is the sum of n_sum uniform random numbers minus mean
    u = rng.uniform(0.0, 1.0, size=(n_samples, n_sum))
    return np.sum(u, axis=1) - (n_sum / 2.0)

def run_1a():
    print("Running the script for part 1a for uniform histograms")
    seed = 42
    print(f"Random seed: {seed}")
    rng = np.random.default_rng(seed)
    
    bins_list = [10, 20, 50, 100]
    sample_sizes = [1000, 1000000]
    
    fig, axs = plt.subplots(2, 4, figsize=(16, 8))
    
    for row, N in enumerate(sample_sizes):
        samples = rng.uniform(0.0, 1.0, size=N)
        print(f"\nN = {N}")
        for col, B in enumerate(bins_list):
            expected = N / B
            rel_fluc = 1.0 / np.sqrt(expected)
            print(f"Bins: {B:3d} / Expected count: {expected:8.1f} / Relative Fluctuiation: {rel_fluc:.4f}")
            
            ax = axs[row, col]
            ax.hist(samples, bins=B, range=(0, 1), edgecolor='black', alpha=0.7)
            ax.axhline(expected, color='red', linestyle='--', label=f'Expected: {expected:.0f}')
            ax.set_title(f"N = {N}, Bins = {B}")
            ax.set_xlabel("Value")
            ax.set_ylabel("Counts")
            ax.legend(fontsize='small')
            
    plt.tight_layout()
    plt.savefig('p1a_uniform_histograms.pdf', bbox_inches='tight')
    plt.close()
    

