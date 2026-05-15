import pyvista as pv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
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

slice_z = internal.slice(normal="z", origin=(0, 0, 0))

# ── panel 1: isometric full domain ──────────────────────────────────────────
pl1 = pv.Plotter(off_screen=True, window_size=[1600, 1100])
pl1.set_background("white")
pl1.add_mesh(slice_z,  color=C_MESH,   show_edges=True, edge_color=C_EDGE,   line_width=0.4)
pl1.add_mesh(cyl,      color=C_CYL,    show_edges=True, edge_color="#7b241c", line_width=0.8)
pl1.add_mesh(inlet_p,  color=C_INLET,  show_edges=False)
pl1.add_mesh(outlet_p, color=C_OUTLET, show_edges=False)
pl1.add_axes()
pl1.camera_position = [(-0.06, -0.20, 0.15), (0.02, 0, 0), (0, 0, 1)]
pl1.reset_camera()
img_iso = pl1.screenshot(None, return_img=True)
pl1.close()

# ── panel 2: plan view full domain ──────────────────────────────────────────
pl2 = pv.Plotter(off_screen=True, window_size=[2000, 900])
pl2.set_background("white")
pl2.add_mesh(slice_z,  color=C_MESH,   show_edges=True, edge_color=C_EDGE,   line_width=0.4)
pl2.add_mesh(cyl,      color=C_CYL,    show_edges=True, edge_color="#7b241c", line_width=0.8)
pl2.add_mesh(inlet_p,  color=C_INLET,  show_edges=False)
pl2.add_mesh(outlet_p, color=C_OUTLET, show_edges=False)
pl2.view_xy()
pl2.reset_camera()
img_top = pl2.screenshot(None, return_img=True)
pl2.close()

# ── panel 3: true close-up — clip mesh to 5D box around cylinder ────────────
D = 0.001
clip_r = 4.5 * D   # ±4.5D window
near_mesh = slice_z.clip_box(
    bounds=(-clip_r, clip_r, -clip_r, clip_r, -1, 1),
    invert=False
)
near_cyl = cyl.clip_box(
    bounds=(-clip_r, clip_r, -clip_r, clip_r, -1, 1),
    invert=False
)

pl3 = pv.Plotter(off_screen=True, window_size=[1200, 1200])
pl3.set_background("white")
pl3.add_mesh(near_mesh, color=C_MESH, show_edges=True, edge_color=C_EDGE,   line_width=1.0)
pl3.add_mesh(near_cyl,  color=C_CYL,  show_edges=True, edge_color="#7b241c", line_width=1.5)
pl3.view_xy()
pl3.reset_camera()
img_cz = pl3.screenshot(None, return_img=True)
pl3.close()

# ── compose figure ───────────────────────────────────────────────────────────
fig = plt.figure(figsize=(22, 16))
fig.patch.set_facecolor("#f0f4f8")

ax_iso = fig.add_axes([0.00, 0.50, 0.50, 0.48])
ax_cz  = fig.add_axes([0.51, 0.50, 0.48, 0.48])
ax_top = fig.add_axes([0.00, 0.00, 1.00, 0.48])

for ax, img, title in [
    (ax_iso, img_iso, "Isometric — full domain with boundary patches"),
    (ax_cz,  img_cz,  f"Close-up — O-grid within ±{int(clip_r/D)}D of cylinder centre"),
    (ax_top, img_top, "Plan view (XY) — full computational domain"),
]:
    ax.imshow(img)
    ax.axis("off")
    ax.set_title(title, fontsize=12, fontweight="bold", color="#1e293b", pad=6)
    for spine in ax.spines.values():
        spine.set_visible(True)
        spine.set_color("#cbd5e1")
        spine.set_linewidth(0.8)

# patch legend as a small inset in top-left panel
legend_items = [
    (C_INLET,  "Inlet"),
    (C_OUTLET, "Outlet"),
    (C_CYL,    "Cylinder wall"),
    (C_MESH,   "Internal mesh"),
]
handles = [plt.Rectangle((0,0),1,1, fc=c, ec="#555", lw=0.6) for c, _ in legend_items]
labels  = [l for _, l in legend_items]
ax_iso.legend(handles, labels, loc="lower right", fontsize=9,
              framealpha=0.9, edgecolor="#cbd5e1", fancybox=True)

fig.suptitle("Cylinder in Cross-flow  ·  DDES at Re = 3 900  ·  OpenFOAM 13",
             fontsize=15, fontweight="bold", color="#0f172a", y=0.995)

out = os.path.join(case_dir, "mesh.png")
fig.savefig(out, dpi=150, bbox_inches="tight", facecolor=fig.get_facecolor())
print(f"Saved: {out}")
