import pandas as pd # Note I kinda forgor which one it is, so I decided to do group B's topic
import matplotlib.pyplot as plt


def plot_coti_hull(csv_path="Co-Ti.csv"):
    df = pd.read_csv(csv_path)
    hull_df = df[df["on_hull"]].sort_values("x_Ti")
    off_df = df[~df["on_hull"]].sort_values("distance_hull_meV_atom")

    print("=== Problem 5(a): Co-Ti Stable Hull Phases ===")
    print(hull_df[["formula", "x_Co", "x_Ti", "hf_meV_atom", "spacegroup"]].to_string(index=False))

    # Here, we build the full convex hull polyline including elementatl endpoints (x_Ti = 0 ad 1)
    hull_line = pd.DataFrame({
        "formula": ["Co", "TiCo3", "Ti3Co5", "TiCo", "Ti2Co", "Ti"],
        "x_Ti": [0.0, 0.25, 0.375, 0.50, 2.0 / 3.0, 1.0],
        "hf_meV_atom": [0.0, -241.42, -348.09, -387.07, -291.83, 0.0],
    }).sort_values("x_Ti")

    fig, ax = plt.subplots(figsize=(7.2, 4.8))
    ax.plot(hull_line["x_Ti"], hull_line["hf_meV_atom"], "-", color="#1f77b4", linewidth=1.8, zorder=2, label="Convex Hull (T = 0 K)")
    ax.scatter(hull_line["x_Ti"], hull_line["hf_meV_atom"], color="#1f77b4", s=65, zorder=4, label="Stable Phases (on hull)")
    ax.scatter(off_df["x_Ti"], off_df["hf_meV_atom"], marker="x", color="#d95f02", s=55, linewidths=1.6, zorder=3, label="Metastable Phases (above hull)")

    offsets = {
        "Co": (0.015, -18),
        "TiCo3": (-0.095, -22),
        "Ti3Co5": (-0.115, -22),
        "TiCo": (0.015, -22),
        "Ti2Co": (0.020, -20),
        "Ti": (-0.035, -20),
    }
    for _, row in hull_line.iterrows():
        dx, dy = offsets[row["formula"]]
        ax.annotate(row["formula"], (row["x_Ti"], row["hf_meV_atom"]), xytext=(row["x_Ti"] + dx, row["hf_meV_atom"] + dy), fontsize=9.5, fontweight="bold", color="#1f77b4")

    # Here, we evaluate Ti5Co3 decomposition distance above the TiCo-Ti2Co tie-line
    hf_hull_ti5co3 = 0.25 * (-387.07) + 0.75 * (-291.83)
    ax.plot([0.625, 0.625], [hf_hull_ti5co3, -282.68], "--", color="#7570b3", linewidth=1.3, zorder=3)
    ax.annotate(r"$\mathrm{Ti_5Co_3}$ ($\Delta H_{\mathrm{hull}} = 32.97$ meV/atom)", xy=(0.625, -282.68), xytext=(0.635, -222), arrowprops=dict(arrowstyle="->", color="#7570b3", lw=1.0), fontsize=8.5, color="#4a4480")

    ax.axhline(0, color="gray", linewidth=0.8, linestyle=":")
    ax.set_xlim(-0.04, 1.05)
    ax.set_ylim(-435, 30)
    ax.set_xlabel(r"Atomic Fraction $x_{\mathrm{Ti}}$ in $\mathrm{Co}_{1-x}\mathrm{Ti}_x$ (dimensionless)")
    ax.set_ylabel(r"Formation Enthalpy $\Delta H_f$ (meV/atom)")
    ax.set_title("Co–Ti Binary Convex Hull (CHAOS PBE Dataset)")
    ax.grid(True, linestyle="--", alpha=0.4)
    ax.legend(loc="upper right", frameon=True)
    fig.tight_layout()
    fig.savefig("p5a_coti_hull.pdf")
    plt.close(fig)


def analyze_cu3au_placement(csv_path="Au-Cu.csv"):
    df = pd.read_csv(csv_path)
    e_cu = -3.7151
    e_au = -3.2597
    e_cu3au = -14.58498507 / 4.0  # Problem 3(c) relaxed energy(sigma->0) per atom

    dhf_mev = (e_cu3au - (0.75 * e_cu + 0.25 * e_au)) * 1000.0
    chaos_dhf = df.loc[df["formula"] == "Cu3Au", "hf_meV_atom"].values[0]

    print("\n=== Problem 5(b): Cu3Au Placement on Au-Cu Hull ===")
    print(f"Relaxed Cu3Au energy: {e_cu3au:.6f} eV/atom")
    print(f"Computed dHf:         {dhf_mev:.2f} meV/atom")
    print(f"CHAOS L1_2 Cu3Au dHf: {chaos_dhf:.2f} meV/atom (diff = {dhf_mev - chaos_dhf:+.2f} meV/atom)")

    hull_line = pd.DataFrame({
        "formula": ["Cu", "Cu3Au", "CuAu", "CuAu2", "CuAu3", "Au"],
        "x_Au": [0.0, 0.25, 0.50, 2.0 / 3.0, 0.75, 1.0],
        "hf_meV_atom": [0.0, -36.08, -47.76, -36.74, -28.18, 0.0],
    }).sort_values("x_Au")
    off_df = df[~df["on_hull"]]

    fig, ax = plt.subplots(figsize=(7.2, 4.8))
    ax.plot(hull_line["x_Au"], hull_line["hf_meV_atom"], "-", color="#1f77b4", linewidth=1.8, zorder=2, label="CHAOS Convex Hull")
    ax.scatter(hull_line["x_Au"], hull_line["hf_meV_atom"], color="#1f77b4", s=65, zorder=4, label="CHAOS Stable Phases")
    ax.scatter(off_df["x_Au"], off_df["hf_meV_atom"], marker="x", color="#999999", s=45, linewidths=1.3, zorder=3, label="CHAOS Metastable Phases")
    ax.scatter([0.25], [dhf_mev], marker="*", color="#d62728", s=180, zorder=5, label=rf"Problem 3 $\mathrm{{Cu_3Au}}$ ({dhf_mev:.2f} meV/atom)")

    for _, row in hull_line.iterrows():
        dy = -8.5 if row["formula"] != "Cu3Au" else -10.5
        dx = -0.02 if row["formula"] != "Cu3Au" else -0.09
        ax.annotate(row["formula"], (row["x_Au"], row["hf_meV_atom"]), xytext=(row["x_Au"] + dx, row["hf_meV_atom"] + dy), fontsize=9, fontweight="bold", color="#1f77b4")

    ax.annotate(rf"P3 $\mathrm{{Cu_3Au}}$: {dhf_mev:.2f} meV/atom", xy=(0.25, dhf_mev), xytext=(0.04, -62), arrowprops=dict(arrowstyle="->", color="#d62728", lw=1.1), fontsize=9, fontweight="bold", color="#d62728")

    ax.axhline(0, color="gray", linewidth=0.8, linestyle=":")
    ax.set_xlim(-0.04, 1.05)
    ax.set_ylim(-75, 85)
    ax.set_xlabel(r"Atomic Fraction $x_{\mathrm{Au}}$ in $\mathrm{Cu}_{1-x}\mathrm{Au}_x$ (dimensionless)")
    ax.set_ylabel(r"Formation Enthalpy $\Delta H_f$ (meV/atom)")
    ax.set_title(r"Cu–Au Convex Hull and Problem 3 $L1_2$ $\mathrm{Cu_3Au}$ Placement")
    ax.grid(True, linestyle="--", alpha=0.4)
    ax.legend(loc="upper right", frameon=True)
    fig.tight_layout()
    fig.savefig("p5b_aucu_hull.pdf")
    plt.close(fig)


if __name__ == "__main__":
    plot_coti_hull("Co-Ti.csv")
    analyze_cu3au_placement("Au-Cu.csv")