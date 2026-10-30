import numpy as np
import matplotlib.pyplot as plt
import argparse
from scipy.optimize import curve_fit

def gaussian_model(x, σ):
    return (1.0 / (np.sqrt(2.0 * np.pi) * σ)) * np.exp(-x**2 / (2.0 * σ**2))

def run_3b():
    print("Running the script fo rpart 3b for 1D diffusion equation finite difference")
    # Our parameters
    D = 2.0
    dx = 0.5
    L = 60.0
    x = np.arange(-L, L + dx, dx)
    Nx = len(x)
    
    # The stab as we calculate it is: D⋅dt/dx² ≤ 0.5
    r = 0.4
    dt = r * (dx**2) / D
    print(f"Grid spacing dx: {dx}, Time step dt: {dt:.5f}, Corrant factor: {r:.2f}")
    
    # Initial condition: box centered at 0 spanning 16 intervals (width = 8.0)
    box_half_width = 8 * dx
    u = np.where(np.abs(x) <= box_half_width, 1.0, 0.0)
    # Unit area normalization
    u = u / (np.sum(u) * dx)
    
    σ0_sq = np.sum(x**2 * u) * dx
    print(f"Box Width: {2 * box_half_width:.2f}")
    print(f"Calculated initial profile variance σ₀²: {σ0_sq:.4f}")
    
    # Time stepping and snapshots
    snapshot_times = [2.0, 10.0, 25.0, 50.0, 80.0]
    snapshots = {}
    
    current_t = 0.0
    target_idx = 0
    max_steps = 15000
    
    for step in range(1, max_steps + 1):
        # Our 1D explicit diffusion update with zero-flux boundaries
        u_next = np.copy(u)
        u_next[1:-1] = u[1:-1] + r * (u[2:] - 2.0 * u[1:-1] + u[:-2])
        u_next[0] = u_next[1]
        u_next[-1] = u_next[-2]
        u = u_next
        current_t += dt
        
        if target_idx < len(snapshot_times) and current_t >= snapshot_times[target_idx]:
            snapshots[snapshot_times[target_idx]] = np.copy(u)
            target_idx += 1
            
    fig, axs = plt.subplots(1, 5, figsize=(20, 4), sharey=True)
    
    print("\nSnapshot Fitting Summary:")
    print(f"{'Time':>6} / {'Fitted σ':>10} / {'σ_fit²':>10} / {'σ0² + 2Dt':>12} / {'σ0²/(2Dt)':>12}")
    
    for i, t_val in enumerate(snapshot_times):
        u_snap = snapshots[t_val]
        
        # Fit snapshot to unit-area Gaussian
        popt, _ = curve_fit(gaussian_model, x, u_snap, p0=[np.sqrt(σ0_sq + 2*D*t_val)])
        σ_fit = popt[0]
        
        theory_σ2 = σ0_sq + 2.0 * D * t_val
        ratio = σ0_sq / (2.0 * D * t_val)
        
        print(f"{t_val:6.1f} / {σ_fit:10.4f} ./ {σ_fit**2:10.4f} / {theory_σ2:12.4f} / {ratio:12.4f}")
        
        ax = axs[i]
        ax.plot(x, u_snap, label='Numerical')
        ax.plot(x, gaussian_model(x, σ_fit), 'r--', label=f'Fit (σ={σ_fit:.2f})')
        ax.set_xlim(-25, 25)
        ax.set_title(f"t = {t_val}")
        ax.set_xlabel("x")
        if i == 0:
            ax.set_ylabel(r"$ρ(x, t)$")
        ax.legend(fontsize='small')
        
    plt.tight_layout()
    plt.savefig('p3b_diffusion_snapshots.pdf', bbox_inches='tight')
    plt.close()

if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--part", type=str, required=True, help="Assignment part (e.g. 3b)")
    args = parser.parse_args()
    
    if args.part == "3b":
        run_3b()
    else:
        print("This section is not specified")