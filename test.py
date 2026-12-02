import glob
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

H, U_MAX = 80, 0.05
files = sorted(glob.glob("out/output_*.csv"))
print(f"{len(files)} file trovati")

# --- 1. NaN/Inf, conservazione della massa e convergenza nel tempo ---
steps, mass, change = [], [], []
prev_ux = None
for f in files:
    df = pd.read_csv(f)
    if not np.isfinite(df[["u_x", "u_y", "rho"]].values).all():
        print(f"NaN/Inf in {f}")
    fluid = df[df.is_obstacle == 0]
    steps.append(int(f[-10:-4]))
    mass.append(fluid.rho.sum())
    ux = df.u_x.values
    change.append(np.nan if prev_ux is None else np.abs(ux - prev_ux).max())
    prev_ux = ux

# --- 2. Confronto con Poiseuille all'ultimo step ---
df = pd.read_csv(files[-1])
W = df.x.max() + 1
x0 = W // 2
col = df[df.x == x0].sort_values("y")
yy = col.y.values + 0.5
analytic = U_MAX * 4 * yy * (H - yy) / H**2
err = np.linalg.norm(col.u_x.values - analytic) / np.linalg.norm(analytic)
print(f"Errore relativo L2 a x={x0}: {err:.4f}")
print(f"rho min/max: {df.rho.min():.5f} / {df.rho.max():.5f}")

# --- 3. Grafici ---
fig, ax = plt.subplots(2, 2, figsize=(12, 7))

ax[0, 0].plot(col.u_x.values, yy, "o", label="LBM")
ax[0, 0].plot(analytic, yy, "-", label="analitico")
ax[0, 0].set_title(f"Profilo u_x a x={x0}"); ax[0, 0].legend()

speed = np.sqrt(df.u_x**2 + df.u_y**2).to_numpy().reshape(H, W).copy()
mask = df.is_obstacle.to_numpy().reshape(H, W) == 1
speed[mask] = np.nan
im = ax[0, 1].imshow(speed, origin="upper", cmap="viridis")
fig.colorbar(im, ax=ax[0, 1], label="|u|"); ax[0, 1].set_title("|u|")

ax[1, 0].plot(steps, mass); ax[1, 0].set_title("Somma di rho (massa)")
ax[1, 1].semilogy(steps[1:], change[1:]); ax[1, 1].set_title("max|u(t) - u(t-1000)|")

plt.tight_layout(); plt.show()