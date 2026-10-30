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
    

def run_1b():
    print("Running the script for part 1b for Box-Mulle rGaussian generation")
    seed = 123
    print(f"Random seed: {seed}")
    rng = np.random.default_rng(seed)
    
    sample_sizes = [10000, 1000000]
    x_plot = np.linspace(-4, 4, 500)
    target_p = (1.0 / np.sqrt(2 * np.pi)) * np.exp(-0.5 * x_plot**2)
    
    fig, axs = plt.subplots(1, 2, figsize=(12, 5))
    
    for i, N in enumerate(sample_sizes):
        z = box_muller(rng, N)
        
        axs[i].hist(z, bins=100, density=True, range=(-4, 4), alpha=0.6, label='Box-Muller')
        axs[i].plot(x_plot, target_p, 'r-', linewidth=2, label='Target Gaussian')
        axs[i].set_title(f"Box-Muller (N = {N})")
        axs[i].set_xlabel("x")
        axs[i].set_ylabel("Probability Density")
        axs[i].legend()
        
    plt.tight_layout()
    plt.savefig('p1b_box_muller.pdf', bbox_inches='tight')
    plt.close()
    
def run_bonus():
    print("Running the script for bonus for alter Gaussian generation")
    seed = 789
    print(f"Random seed: {seed}")
    N = 1000000
    
    # Box-Muller timing
    rng_bm = np.random.default_rng(seed)
    t0 = time.perf_counter()
    z_bm = box_muller(rng_bm, N)
    time_bm = time.perf_counter() - t0
    
    # CLT (Irwin-Hall n=12) timing
    rng_clt = np.random.default_rng(seed)
    t0 = time.perf_counter()
    z_clt = clt_gaussian(rng_clt, N, n_sum=12)
    time_clt = time.perf_counter() - t0
    
    print(f"Time for Box-Muller ({N} samples): {time_bm:.4f} s")
    print(f"Time for CLT n=12 ({N} samples): {time_clt:.4f} s")
    
    x_plot = np.linspace(-4, 4, 500)
    target_p = (1.0 / np.sqrt(2 * np.pi)) * np.exp(-0.5 * x_plot**2)
    
    fig, axs = plt.subplots(1, 2, figsize=(12, 5))
    
    axs[0].hist(z_bm, bins=100, density=True, range=(-4, 4), alpha=0.6, label='Box-Muller')
    axs[0].plot(x_plot, target_p, 'r--', label='Target')
    axs[0].set_title(f"Box-Muller ({time_bm:.3f} s)")
    axs[0].set_xlabel("x")
    axs[0].set_ylabel("Density")
    axs[0].legend()
    
    axs[1].hist(z_clt, bins=100, density=True, range=(-4, 4), alpha=0.6, label='CLT (n=12)')
    axs[1].plot(x_plot, target_p, 'r--', label='Target')
    axs[1].set_title(f"CLT n=12 ({time_clt:.3f} s)")
    axs[1].set_xlabel("x")
    axs[1].set_ylabel("Density")
    axs[1].legend()
    
    plt.tight_layout()
    plt.savefig('bonus_gaussian_comparison.pdf', bbox_inches='tight')
    plt.close()
    
    
    
if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--part", type=str, required=True, help="Assignment part (e.g. 1a, 1b, bonus)")
    args = parser.parse_args()
    
    if args.part == "1a":
        run_1a()
    elif args.part == "1b":
        run_1b()
    elif args.part == "bonus":
        run_bonus()
    else:
        print("This section is not specified")