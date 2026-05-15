import pyvista as pv
import numpy as np
import glob, re, os

case_dir = "/home/ads-user/openfoam/openfoam-cylinder-ddes"
vtk_dir  = os.path.join(case_dir, "VTK")

vtk_files = sorted(
    glob.glob(os.path.join(vtk_dir, "openfoam-cylinder-ddes_*.vtk")),
    key=lambda f: int(re.search(r'_(\d+)\.vtk', f).group(1))
)

D    = 0.001
# camera window in metres — tune these
XMIN = -5  * D
XMAX =  30 * D
YLIM =  7  * D

cx = (XMIN + XMAX) / 2   # 0.0125 m
cy = 0.0

m  = pv.read(vtk_files[150])
sl = m.slice(normal="z", origin=(0, 0, 0))

vz = sl["vorticity"][:, 2]
sl["vz"] = vz
# mask out boundary layer cells (very close to cylinder) to find wake-appropriate scale
vlim = 8000.0  # fixed wake-appropriate scale
print(f"vz range: [{vz.min():.1f}, {vz.max():.1f}]  wake 99th pct clim=±{vlim:.1f}")

pl = pv.Plotter(off_screen=True, window_size=[1600, 700])
pl.set_background("#0f172a")
pl.add_mesh(sl, scalars="vz", cmap="RdBu", clim=[-vlim, vlim],
            show_edges=False,
            scalar_bar_args={"title": "ωz  [1/s]", "color": "white",
                             "title_font_size": 14, "label_font_size": 11,
                             "vertical": False, "position_x": 0.2,
                             "position_y": 0.02, "width": 0.6, "height": 0.07})

# parallel projection — zoom into region of interest without clipping
pl.camera.position    = (cx, cy, 1.0)
pl.camera.focal_point = (cx, cy, 0.0)
pl.camera.view_up     = (0, 1, 0)
pl.camera.parallel_projection = True
# parallel_scale = half-height of viewport in world units
pl.camera.parallel_scale = YLIM

pl.add_text(
    f"t = 0.04 s  |  view: x=[{XMIN/D:.0f}D, {XMAX/D:.0f}D]  y=±{YLIM/D:.0f}D",
    position="upper_left", font_size=11, color="white"
)

out = os.path.join(case_dir, "animation_preview.png")
pl.screenshot(out)
pl.close()
print(f"Saved: {out}")
