
import re
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib

# Il container non deve aprire finestre grafiche.
matplotlib.use("Agg")

import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, PillowWriter
from matplotlib.colors import Normalize


# Simulation parameters.
U_MAX = 0.05
FRAME_INTERVAL = 150
FPS = 1000 // FRAME_INTERVAL

# Project paths.
PROJECT_ROOT = Path(__file__).resolve().parent.parent
INPUT_DIR = PROJECT_ROOT / "results" / "output"
OUTPUT_FILE = PROJECT_ROOT / "results" / "visualization.gif"

# Find and sort simulation snapshots.
files = sorted(
    INPUT_DIR.glob("output_*.csv"),
    key=lambda filename: int(
        re.search(r"output_(\d+)\.csv$", filename.name).group(1)
    )
)

if not files:
    raise FileNotFoundError(f"No CSV files found in {INPUT_DIR}")

print(f"{len(files)} CSV files found.")

# Required CSV columns.
required_columns = {"x", "y", "u_x", "u_y", "rho", "is_obstacle"}

snapshots = []
steps = []
fluid_masses = []
max_ux_values = []

width = None
height = None

# Load all snapshots.
for filename in files:
    df = pd.read_csv(filename)

    missing = required_columns - set(df.columns)
    if missing:
        raise ValueError(f"{filename.name}: missing columns {missing}")

    if not np.isfinite(df[["x", "y", "u_x", "u_y", "rho"]].to_numpy()).all():
        raise ValueError(f"{filename.name}: non-finite values found")

    current_width = int(df["x"].max()) + 1
    current_height = int(df["y"].max()) + 1

    if width is None:
        width = current_width
        height = current_height
    elif (current_width, current_height) != (width, height):
        raise ValueError(f"{filename.name}: grid dimensions changed")

    df = df.sort_values(["y", "x"]).reset_index(drop=True)

    if len(df) != width * height:
        raise ValueError(f"{filename.name}: incomplete grid")

    # Reconstruct the 2D fields.
    ux = df["u_x"].to_numpy().reshape(height, width)
    uy = df["u_y"].to_numpy().reshape(height, width)
    rho = df["rho"].to_numpy().reshape(height, width)
    obstacle = df["is_obstacle"].astype(bool).to_numpy().reshape(height, width)

    speed = np.sqrt(ux**2 + uy**2)

    snapshots.append({
        "ux": ux,
        "uy": uy,
        "speed": speed,
        "obstacle": obstacle,
    })

    step = int(re.search(r"output_(\d+)\.csv$", filename.name).group(1))
    steps.append(step)

    fluid_masses.append(np.sum(rho[~obstacle]))
    max_ux_values.append(np.max(np.abs(ux[~obstacle])))

print(f"Grid: {width} x {height}")
print(f"Steps: {steps[0]} - {steps[-1]}")

# Check velocity variation between consecutive snapshots.
max_variation = max(
    np.max(np.abs(snapshots[i]["ux"] - snapshots[i - 1]["ux"]))
    for i in range(1, len(snapshots))
) if len(snapshots) > 1 else 0.0

print(f"Maximum ux variation between snapshots: {max_variation:.6f}")

# Check final density range.
last_df = pd.read_csv(files[-1])
fluid_nodes = ~last_df["is_obstacle"].astype(bool)

print(
    f"rho min/max: "
    f"{last_df.loc[fluid_nodes, 'rho'].min():.6f} / "
    f"{last_df.loc[fluid_nodes, 'rho'].max():.6f}"
)

# Compare the final velocity profile with analytical Poiseuille flow.
last = snapshots[-1]
x0 = max(1, width // 8)

profile_df = last_df[
    (last_df["x"] == x0) &
    (~last_df["is_obstacle"].astype(bool))
].sort_values("y")

y_profile = profile_df["y"].to_numpy() + 0.5
ux_profile = profile_df["u_x"].to_numpy()

analytical_profile = (
    4.0 * U_MAX * y_profile * (height - y_profile) / height**2
)

relative_error = (
    np.linalg.norm(ux_profile - analytical_profile)
    / np.linalg.norm(analytical_profile)
)

print(f"Reference profile at x = {x0}")
print(f"Relative L2 error: {relative_error:.6f}")

# Prepare animation.
max_speed = max(np.max(snapshot["speed"]) for snapshot in snapshots)

fig, ax = plt.subplots(figsize=(12, 5))

cmap = plt.colormaps["turbo"].copy()
cmap.set_bad("black")

first = snapshots[0]
speed_field = np.ma.masked_where(
    first["obstacle"],
    first["speed"]
)

image = ax.imshow(
    speed_field,
    origin="lower",
    cmap=cmap,
    norm=Normalize(vmin=0.0, vmax=max_speed),
    interpolation="nearest",
    extent=(-0.5, width - 0.5, -0.5, height - 0.5),
    aspect="equal",
)

colorbar = fig.colorbar(image, ax=ax)
colorbar.set_label("Velocity magnitude")

# Draw velocity vectors, skipping some nodes for readability.
skip = max(1, min(width, height) // 25)

x_grid, y_grid = np.meshgrid(
    np.arange(0, width, skip),
    np.arange(0, height, skip),
)

def get_vectors(snapshot):
    ux = snapshot["ux"][::skip, ::skip].astype(float)
    uy = snapshot["uy"][::skip, ::skip].astype(float)
    obstacle = snapshot["obstacle"][::skip, ::skip]

    ux[obstacle] = np.nan
    uy[obstacle] = np.nan

    return ux, uy

u0, v0 = get_vectors(first)

vectors = ax.quiver(
    x_grid,
    y_grid,
    u0,
    v0,
    color="white",
    angles="xy",
    scale_units="xy",
    scale=max_speed * 15,
    width=0.0025,
)

title = ax.set_title(f"LBM D2Q9 - Step {steps[0]}")
ax.set_xlabel("x")
ax.set_ylabel("y")

def update(frame):
    snapshot = snapshots[frame]

    speed_field = np.ma.masked_where(
        snapshot["obstacle"],
        snapshot["speed"]
    )

    image.set_data(speed_field)

    ux, uy = get_vectors(snapshot)
    vectors.set_UVC(ux, uy)

    title.set_text(f"LBM D2Q9 - Step {steps[frame]}")

    return image, vectors, title

animation = FuncAnimation(
    fig,
    update,
    frames=len(snapshots),
    interval=FRAME_INTERVAL,
    blit=False,
)

# Save GIF.
OUTPUT_FILE.parent.mkdir(parents=True, exist_ok=True)

animation.save(
    OUTPUT_FILE,
    writer=PillowWriter(fps=FPS),
)

plt.close(fig)

print(f"GIF saved to: {OUTPUT_FILE}")