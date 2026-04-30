#!/usr/bin/env python3
"""Live contour plot of phi for regtest/terrain_wind using pywildfire callbacks.

Run from repo root (recommended):
  python3 examples/python/live_terrain_wind.py
"""

from pathlib import Path
import os
import sys

import matplotlib.pyplot as plt
import numpy as np

repo = Path(__file__).resolve().parents[2]

# Build with system clang for Python runtime compatibility on macOS.
py_mod_dir = repo / "build" / "pywildfire"
if not py_mod_dir.exists():
    raise RuntimeError(
        "Expected pywildfire module in build/pywildfire. "
        "Build with: CC=/usr/bin/clang CXX=/usr/bin/clang++ cmake -Dwildfire_levelset_PYTHON=ON ../"
    )

sys.path.insert(0, str(py_mod_dir))
from pywildfire import wildfire  # noqa: E402

inputs_file = repo / "regtest" / "terrain_wind" / "inputs.i"
run_dir = inputs_file.parent
os.chdir(run_dir)

fig, ax = plt.subplots(figsize=(8, 6))
plt.ion()

state = {"im": None, "cb": None}


def on_phi(step, time, phi, xlo, xhi, ylo, yhi):
    phi = np.asarray(phi)
    if state["im"] is None:
        state["im"] = ax.imshow(
            phi,
            origin="lower",
            extent=(xlo, xhi, ylo, yhi),
            cmap="RdYlBu_r",
            vmin=np.nanmin(phi),
            vmax=np.nanmax(phi),
            interpolation="nearest",
            aspect="equal",
        )
        state["cb"] = fig.colorbar(state["im"], ax=ax, label="phi")
        ax.set_xlabel("x")
        ax.set_ylabel("y")
    else:
        state["im"].set_data(phi)
        state["im"].set_extent((xlo, xhi, ylo, yhi))

    ax.set_title(f"terrain_wind | step={step} | t={time:.3f}")
    fig.canvas.draw_idle()
    plt.pause(0.001)


wildfire.load_inputs_file(str(inputs_file))
wildfire.register_phi_callback(on_phi, interval=1)
wildfire.step()

plt.ioff()
plt.show()
