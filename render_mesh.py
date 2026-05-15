import pyvista as pv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import os

case_dir = "/home/ads-user/openfoam/openfoam-cylinder-ddes"
vtk_dir  = os.path.join(case_dir, "VTK")

internal = pv.read(os.path.join(vtk_dir, "openfoam-cylinder-ddes_0.vtk"))
cyl      = pv.read(os.path.join(vtk_dir, "cylinder/cylinder_0.vtk"))
inlet_p  = pv.read(os.path.join(vtk_dir, "inlet/inlet_0.vtk"))
outlet_p = pv.read(os.path.join(vtk_dir, "outlet/outlet_0.vtk"))

C_MESH   = "#d4e6f5"
C_EDGE   = "#2c5f7a"
C_CYL    = "#c0392b"
C_INLET  = "#27ae60"
C_OUTLET = "#e67e22"
C_EMPTY  = "#9b59b6"

slice_z = internal.slice(normal="z", origin=(0, 0, 0))

def render(cam, size, bg="white"):
    pl = pv.Plotter(off_screen=True, window_size=size)
    pl.set_background(bg)
    pl.add_mesh(slice_z,  color=C_MESH,   show_edges=True,  edge_color=C_EDGE,   line_width=0.5, opacity=0.95)
    pl.add_mesh(cyl,      color=C_CYL,    show_edges=True,  edge_color="#7b241c", line_width=0.8)
    pl.add_mesh(inlet_p,  color=C_INLET,  show_edges=False)
    pl.add_mesh(outlet_p, color=C_OUTLET, show_edges=False)
    pl.camera_position = cam
    pl.reset_camera()
    img = pl.screenshot(None, return_img=True)
    pl.close()
    return img

def render_closeup(size):
    pl = pv.Plotter(off_screen=True, window_size=size)
    pl.set_background("white")
    pl.add_mesh(slice_z, color=C_MESH,  show_edges=True, edge_color=C_EDGE,   line_width=0.8)
    pl.add_mesh(cyl,     color=C_CYL,   show_edges=True, edge_color="#7b241c", line_width=1.2)
    pl.camera_position = [(0, 0, 0.008), (0, 0, 0), (0, 1, 0)]
    pl.reset_camera()
    img = pl.screenshot(None, return_img=True)
    pl.close()
    return img

img_iso  = render([(-0.06, -0.20, 0.15), (0.02, 0, 0), (0, 0, 1)], [1600, 1100])
img_top  = render([(0, 0, 0.25), (0, 0, 0), (0, 1, 0)],             [2000, 900])
img_cz   = render_closeup([1000, 1000])

# ── figure ───────────────────────────────────────────────────────────────────
fig = plt.figure(figsize=(26, 18))
fig.patch.set_facecolor("#f0f4f8")

# Panel positions: [left, bottom, width, height]
ax_iso = fig.add_axes([0.00, 0.42, 0.44, 0.55])
ax_cz  = fig.add_axes([0.44, 0.42, 0.30, 0.55])
ax_top = fig.add_axes([0.00, 0.00, 0.74, 0.40])
ax_leg = fig.add_axes([0.75, 0.00, 0.25, 0.97])

for ax, img, title in [
    (ax_iso, img_iso, "Isometric — full domain, cell structure & patches"),
    (ax_cz,  img_cz,  "Close-up — near-wall O-grid resolution"),
    (ax_top, img_top, "Plan view (XY) — full computational domain"),
]:
    ax.imshow(img)
    ax.axis("off")
    ax.set_title(title, fontsize=12, fontweight="bold", color="#1e293b", pad=6,
                 fontfamily="sans-serif")
    for spine in ax.spines.values():
        spine.set_visible(True)
        spine.set_color("#cbd5e1")

# ── BC legend panel ───────────────────────────────────────────────────────────
ax_leg.set_facecolor("white")
ax_leg.axis("off")

# Title
ax_leg.text(0.5, 0.985, "Boundary Conditions", transform=ax_leg.transAxes,
            fontsize=14, fontweight="bold", color="#0f172a", ha="center", va="top")
ax_leg.axhline = lambda *a, **k: None  # suppress

bc_entries = [
    (C_INLET,  "Inlet  (left face)",
     [("U", "fixedValue  (1.0, 0, 0) m/s"),
      ("p", "zeroGradient"),
      ("k", "fixedValue  1×10⁻⁵ m²/s²"),
      ("ω", "fixedValue"),
      ("ν̃", "fixedValue  0")]),
    (C_OUTLET, "Outlet  (right face)",
     [("U", "zeroGradient"),
      ("p", "zeroGradient"),
      ("k", "inletOutlet"),
      ("ω", "inletOutlet"),
      ("ν̃", "inletOutlet")]),
    (C_CYL,    "Cylinder  (wall)",
     [("U", "noSlip"),
      ("p", "fixedFluxExtrapolatedPressure"),
      ("k", "kqRWallFunction"),
      ("ω", "omegaWallFunction"),
      ("ν̃", "nutUSpaldingWallFunction")]),
    ("#7f8c8d", "Top/Bottom  (wall)",
     [("U", "noSlip"),
      ("p", "zeroGradient"),
      ("k/ω", "wall functions")]),
    (C_EMPTY,  "Front/Back  (empty)",
     [("all", "empty — 2D extruded case;\n       no flux across z faces")]),
]

y = 0.955
for colour, name, fields in bc_entries:
    # colour swatch + patch name
    swatch = mpatches.FancyBboxPatch(
        (0.02, y - 0.022), 0.06, 0.022,
        boxstyle="round,pad=0.002",
        facecolor=colour, edgecolor="#555", linewidth=0.8,
        transform=ax_leg.transAxes, clip_on=False)
    ax_leg.add_patch(swatch)
    ax_leg.text(0.11, y - 0.008, name, transform=ax_leg.transAxes,
                fontsize=11, fontweight="bold", color="#1e293b", va="center")
    y -= 0.032
    for field, val in fields:
        ax_leg.text(0.06, y, f"{field:<4}  {val}", transform=ax_leg.transAxes,
                    fontsize=9, color="#374151", va="top", fontfamily="monospace")
        y -= 0.028 if "\n" not in val else 0.042
    y -= 0.012
    # divider
    ax_leg.plot([0.03, 0.97], [y + 0.006, y + 0.006], color="#e2e8f0",
                linewidth=0.8, transform=ax_leg.transAxes, clip_on=False)

# ── stats box ─────────────────────────────────────────────────────────────────
stats_y = y - 0.01
stats = [
    ("Mesh", [
        ("Cells",        "14 860"),
        ("Faces",        "59 637"),
        ("Points",       "30 114"),
        ("Max non-orth", "44.2°"),
        ("Avg non-orth", "6.9°"),
        ("checkMesh",    "OK ✓"),
    ]),
    ("Flow", [
        ("Re",           "3 900"),
        ("D",            "0.001 m"),
        ("U∞",           "1.0 m/s"),
        ("ν",            "2.564×10⁻⁷ m²/s"),
        ("St (expected)","≈ 0.21"),
        ("f_shed (est)", "≈ 210 Hz"),
    ]),
    ("Solver", [
        ("Solver",  "incompressibleFluid"),
        ("Model",   "SA-DDES"),
        ("Time",    "Euler transient"),
        ("Δt",      "5×10⁻⁵ s"),
        ("t_end",   "0.08 s  (~10 cycles)"),
        ("Frames",  "~160"),
    ]),
]

for section, rows in stats:
    ax_leg.text(0.04, stats_y, section, transform=ax_leg.transAxes,
                fontsize=10, fontweight="bold", color="#1e293b")
    stats_y -= 0.025
    for k, v in rows:
        ax_leg.text(0.06, stats_y, f"{k:<16}{v}", transform=ax_leg.transAxes,
                    fontsize=8.5, color="#374151", fontfamily="monospace")
        stats_y -= 0.022
    stats_y -= 0.010

fig.suptitle("Cylinder in Cross-flow  ·  DDES at Re = 3 900  ·  OpenFOAM 13",
             fontsize=15, fontweight="bold", color="#0f172a", y=0.995)

out = os.path.join(case_dir, "mesh.png")
fig.savefig(out, dpi=150, bbox_inches="tight", facecolor=fig.get_facecolor())
print(f"Saved: {out}")
