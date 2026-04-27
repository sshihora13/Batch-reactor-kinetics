import numpy as np
import matplotlib.pyplot as plt
from scipy.stats import linregress
import os

# ─────────────────────────────────────────────
# OUTPUT FOLDER  – change this to your preferred path
# ─────────────────────────────────────────────
output_dir = r"C:\Users\satya\Desktop\python\Sample\outputs"
os.makedirs(output_dir, exist_ok=True)

# ─────────────────────────────────────────────
# CONSTANTS
# ─────────────────────────────────────────────
cA0   = 0.192          # mol/L – initial concentration of acetic anhydride
KAc   = 10**(-4.75)    # mol/L – dissociation equilibrium constant
R_gas = 8.314          # J/(mol·K)

# ─────────────────────────────────────────────
# EXPERIMENTAL DATA  (Tables 2, 3, 4)
# ─────────────────────────────────────────────

# ── 30 °C ──
t30 = np.array([
    0,15,30,45,60,75,90,105,120,135,150,165,180,195,210,225,240,255,270,285,300,
    330,360,390,420,450,480,510,540,570,600,630,660,690,720,750,780,810,840,
    870,900,930,960,990,1020,1050,1080,1110,1140,1170,1200,1230,1260,1290,1320,
    1350,1380,1410,1440,1470,1500,1530
])
cAc30 = np.array([
    0,0.007,0.018,0.032,0.045,0.060,0.072,0.085,0.098,0.111,0.123,0.133,0.143,
    0.153,0.163,0.172,0.182,0.190,0.198,0.205,0.213,0.227,0.239,0.250,0.260,
    0.270,0.278,0.285,0.292,0.298,0.303,0.308,0.312,0.316,0.319,0.323,0.325,
    0.328,0.330,0.332,0.334,0.335,0.336,0.338,0.339,0.340,0.341,0.342,0.342,
    0.343,0.344,0.344,0.344,0.345,0.345,0.346,0.346,0.346,0.346,0.347,0.347,0.347
])

# ── 40 °C ──
t40 = np.array([
    0,15,30,45,60,75,90,105,120,135,150,165,180,195,210,225,240,255,270,285,300,
    330,360,390,420,450,480,510,540,570,600,630,660,690,720,750,780,810,840,870
])
cAc40 = np.array([
    0,0.013,0.034,0.057,0.077,0.100,0.119,0.138,0.155,0.171,0.186,0.200,0.212,
    0.224,0.234,0.244,0.254,0.262,0.270,0.277,0.283,0.294,0.303,0.311,0.318,
    0.323,0.327,0.330,0.333,0.335,0.337,0.339,0.339,0.340,0.341,0.342,0.342,
    0.342,0.342,0.342
])

# ── 50 °C ──
t50 = np.array([
    0,15,30,45,60,75,90,105,120,135,150,165,180,195,210,225,240,255,270,285,300,
    330,360,390,420,450,480,510,540,570,600
])
cAc50 = np.array([
    0,0.022,0.056,0.090,0.122,0.151,0.176,0.199,0.219,0.237,0.252,0.266,0.278,
    0.288,0.297,0.305,0.311,0.317,0.322,0.326,0.329,0.336,0.340,0.343,0.346,
    0.347,0.348,0.349,0.349,0.349,0.349
])

# Kinetic region mask (0–300 s only)
mask30 = t30 <= 300
mask40 = t40 <= 300
mask50 = t50 <= 300

datasets = [
    (t30, cAc30, mask30, "30°C", "#1f77b4"),
    (t40, cAc40, mask40, "40°C", "#ff7f0e"),
    (t50, cAc50, mask50, "50°C", "#2ca02c"),
]

# ─────────────────────────────────────────────
# HELPER FUNCTIONS
# ─────────────────────────────────────────────

def fc_alpha1(cAc, cA0):
    """F(C) for α = 1"""
    return -np.log(1 - cAc / (2 * cA0))

def fc_alpha_ne1(cAc, cA0, alpha):
    """F(C) for α ≠ 1"""
    term1 = (cA0 - 0.5 * cAc) ** (1 - alpha) / (alpha - 1)
    term2 = cA0 ** (1 - alpha)               / (alpha - 1)
    return term1 - term2

def fc_autocatalytic(cAc, cA0):
    """F(C) for autocatalytic approach"""
    num = np.sqrt(2 * cA0) + np.sqrt(np.maximum(cAc, 1e-12))
    den = np.sqrt(2 * cA0) - np.sqrt(np.maximum(cAc, 1e-12))
    return np.log(num / den)

def fit_line_origin(x, y):
    """Fit a line through the origin → slope and R²"""
    slope = np.sum(x * y) / np.sum(x * x)
    y_pred = slope * x
    ss_res = np.sum((y - y_pred) ** 2)
    ss_tot = np.sum((y - np.mean(y)) ** 2)
    r2 = 1 - ss_res / ss_tot
    return slope, r2

plt.rcParams.update({"font.size": 11, "figure.dpi": 130})

# ═══════════════════════════════════════════════════════════
# GRAPH 1 – Concentration vs Time
# ═══════════════════════════════════════════════════════════
fig1, ax1 = plt.subplots(figsize=(9, 5))
for t, cAc, _, label, color in datasets:
    ax1.plot(t, cAc, marker="o", markersize=3, linewidth=1.5, label=label, color=color)
ax1.set_xlabel("Time (s)")
ax1.set_ylabel("Concentration of Acetic Acid $c_{Ac}$ (mol/L)")
ax1.set_title("Graph 1 – Concentration of Acetic Acid vs Time")
ax1.legend()
ax1.grid(True, linestyle="--", alpha=0.4)
fig1.tight_layout()
fig1.savefig(os.path.join(output_dir, "graph1_concentration_vs_time.png"), dpi=150)
print("Graph 1 saved.")
plt.close(fig1)

# ═══════════════════════════════════════════════════════════
# GRAPH 2 – Power law α = 1
# ═══════════════════════════════════════════════════════════
fig2, ax2 = plt.subplots(figsize=(9, 5))
for t, cAc, mask, label, color in datasets:
    tm = t[mask]
    cm = cAc[mask]
    fc = fc_alpha1(cm[1:], cA0)
    k, r2 = fit_line_origin(tm[1:], fc)
    ax2.scatter(tm[1:], fc, s=15, color=color)
    ax2.plot(tm[1:], k * tm[1:], linewidth=2, color=color,
             label=f"{label}: k={k:.4f} s⁻¹, R²={r2:.4f}")
ax2.set_xlabel("Time (s)")
ax2.set_ylabel(r"$F(C) = -\ln(1 - c_{Ac}/2c_{A0})$")
ax2.set_title("Graph 2 – Power Law (α = 1)")
ax2.legend()
ax2.grid(True, linestyle="--", alpha=0.4)
fig2.tight_layout()
fig2.savefig(os.path.join(output_dir, "graph2_power_law_alpha1.png"), dpi=150)
print("Graph 2 saved.")
plt.close(fig2)

# ═══════════════════════════════════════════════════════════
# GRAPHS 3, 4, 5 – Power law α ≠ 1 (one graph per temperature)
# ═══════════════════════════════════════════════════════════
alpha_values = [0.8, 0.9, 1.1, 1.2, 1.3, 1.4]
alpha_colors = plt.cm.tab10(np.linspace(0, 0.9, len(alpha_values)))

for graph_num, (t, cAc, mask, temp_label, _) in enumerate(datasets, start=3):
    fig, ax = plt.subplots(figsize=(9, 5))
    tm = t[mask]
    cm = cAc[mask]
    for alpha, col in zip(alpha_values, alpha_colors):
        fc = fc_alpha_ne1(cm[1:], cA0, alpha)
        k, r2 = fit_line_origin(tm[1:], fc)
        ax.scatter(tm[1:], fc, s=12, color=col)
        ax.plot(tm[1:], k * tm[1:], linewidth=1.8, color=col,
                label=f"α={alpha}: k={k:.4f}, R²={r2:.4f}")
    ax.set_xlabel("Time (s)")
    ax.set_ylabel("F(C)")
    ax.set_title(f"Graph {graph_num} – Power Law (α ≠ 1) at {temp_label}")
    ax.legend(fontsize=9, ncol=2)
    ax.grid(True, linestyle="--", alpha=0.4)
    fig.tight_layout()
    save_name = f"graph{graph_num}_power_law_{temp_label.replace('°', '').replace(' ', '')}.png"
    fig.savefig(os.path.join(output_dir, save_name), dpi=150)
    print(f"Graph {graph_num} saved.")
    plt.close(fig)

# ═══════════════════════════════════════════════════════════
# GRAPH 6 – Autocatalytic approach
# ═══════════════════════════════════════════════════════════
fig6, ax6 = plt.subplots(figsize=(9, 5))
for t, cAc, mask, label, color in datasets:
    tm = t[mask]
    cm = cAc[mask]
    fc = fc_autocatalytic(cm[1:], cA0)
    slope, r2 = fit_line_origin(tm[1:], fc)
    k_val = slope / np.sqrt(2 * KAc * cA0)
    ax6.scatter(tm[1:], fc, s=15, color=color)
    ax6.plot(tm[1:], slope * tm[1:], linewidth=2, color=color,
             label=f"{label}: slope={slope:.4f}, k={k_val:.4f}, R²={r2:.4f}")
ax6.set_xlabel("Time (s)")
ax6.set_ylabel("F(C) – Autocatalytic")
ax6.set_title("Graph 6 – Autocatalytic Approach")
ax6.legend(fontsize=9)
ax6.grid(True, linestyle="--", alpha=0.4)
fig6.tight_layout()
fig6.savefig(os.path.join(output_dir, "graph6_autocatalytic.png"), dpi=150)
print("Graph 6 saved.")
plt.close(fig6)

# ═══════════════════════════════════════════════════════════
# ARRHENIUS DATA (from Table 9)
# ═══════════════════════════════════════════════════════════
T_K   = np.array([303.15, 313.15, 323.15])
inv_T = 1 / T_K

k_data = {
    "Autocatalytic": np.array([2.7935, 3.7887, 4.8985]),
    "alpha_1.4":     np.array([0.0058, 0.0107, 0.0186]),
    "alpha_1.3":     np.array([0.0048, 0.0086, 0.0144]),
    "alpha_1.2":     np.array([0.0039, 0.0069, 0.0113]),
    "alpha_1.1":     np.array([0.0032, 0.0055, 0.0088]),
    "alpha_1.0":     np.array([0.0011, 0.0019, 0.0030]),
    "alpha_0.9":     np.array([0.0022, 0.0036, 0.0054]),
    "alpha_0.8":     np.array([0.0018, 0.0029, 0.0042]),
}

# Labels for plot titles
k_labels = {
    "Autocatalytic": "Autocatalytic",
    "alpha_1.4":     "α = 1.4",
    "alpha_1.3":     "α = 1.3",
    "alpha_1.2":     "α = 1.2",
    "alpha_1.1":     "α = 1.1",
    "alpha_1.0":     "α = 1",
    "alpha_0.9":     "α = 0.9",
    "alpha_0.8":     "α = 0.8",
}

# ═══════════════════════════════════════════════════════════
# GRAPHS 7–14 – Linearized Arrhenius plots
# ═══════════════════════════════════════════════════════════
graph_colors = plt.cm.Set1(np.linspace(0, 0.9, len(k_data)))

print("\n" + "="*70)
print(f"{'Rate Law':<20} {'EA (J/mol)':>14} {'k∞':>14} {'R²':>8}")
print("="*70)

for g_num, (key, k_vals) in enumerate(k_data.items(), start=7):
    ln_k = np.log(k_vals)
    slope, intercept, r_value, _, _ = linregress(inv_T, ln_k)
    EA    = -slope * R_gas
    k_inf = np.exp(intercept)
    r2    = r_value ** 2

    print(f"{k_labels[key]:<20} {EA:>14.2f} {k_inf:>14.4f} {r2:>8.4f}")

    # Draw smooth fit line
    x_line = np.linspace(inv_T.min() - 5e-5, inv_T.max() + 5e-5, 100)
    y_line = slope * x_line + intercept

    color = graph_colors[g_num - 7]
    fig, ax = plt.subplots(figsize=(8, 5))
    ax.scatter(inv_T, ln_k, s=80, zorder=5, color=color)
    ax.plot(x_line, y_line, linewidth=2, color=color,
            label=f"y = {slope:.1f}x + {intercept:.4f}\nR² = {r2:.4f}")
    ax.set_xlabel("1/T  (K⁻¹)")
    ax.set_ylabel("ln k")
    ax.set_title(f"Graph {g_num} – Linearised Arrhenius Plot ({k_labels[key]})\n"
                 f"EA = {EA:.2f} J/mol,  k∞ = {k_inf:.3f}")
    ax.legend()
    ax.grid(True, linestyle="--", alpha=0.4)
    fig.tight_layout()
    fig.savefig(os.path.join(output_dir, f"graph{g_num}_arrhenius_{key}.png"), dpi=150)
    print(f"Graph {g_num} saved.")
    plt.close(fig)

print("="*70)
print(f"\nAll 14 graphs saved to:\n{output_dir}")
