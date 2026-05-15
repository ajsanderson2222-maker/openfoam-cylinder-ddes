import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.animation import FuncAnimation
import imageio
from scipy import signal
import pyvista as pv
import glob, os, re

case_dir = "/home/ads-user/openfoam/openfoam-cylinder-ddes"
vtk_dir  = os.path.join(case_dir, "VTK")
pp       = os.path.join(case_dir, "postProcessing")

# ── palette ──────────────────────────────────────────────────────────────────
BLUE   = "#2563eb"; GREEN  = "#16a34a"; RED    = "#dc2626"
ORANGE = "#ea580c"; PURPLE = "#7c3aed"; GRAY   = "#6b7280"

# ── load force coefficients ───────────────────────────────────────────────────
fc = np.genfromtxt(f"{pp}/forceCoeffsIncompressible/0/forceCoeffs.dat", comments="#")
t  = fc[:, 0]
Cm = fc[:, 1]
Cd = fc[:, 2]
Cl = fc[:, 3]

# ── load wake probes ──────────────────────────────────────────────────────────
def load_scalar_probe(path):
    data = []
    with open(path) as f:
        for line in f:
            if line.startswith("#"): continue
            vals = line.split()
            data.append([float(v) for v in vals])
    return np.array(data)

def load_vector_probe(path):
    rows = []
    with open(path) as f:
        for line in f:
            if line.startswith("#"): continue
            # replace ( ) to parse vector components
            line = line.replace("(", " ").replace(")", " ")
            vals = line.split()
            rows.append([float(v) for v in vals])
    return np.array(rows)

p_probe = load_scalar_probe(f"{pp}/wakeProbe/0/p")
U_probe = load_vector_probe(f"{pp}/wakeProbe/0/U")
t_probe = p_probe[:, 0]
p3D = p_probe[:, 1]   # 3D downstream
p5D = p_probe[:, 2]   # 5D downstream
Ux_3D = U_probe[:, 1]
Uy_3D = U_probe[:, 2]

# ── FFT of Cl for Strouhal number ─────────────────────────────────────────────
# Use second half of signal (avoid startup transient)
half = len(t) // 2
dt_fc = np.mean(np.diff(t[half:]))
freqs, psd = signal.welch(Cl[half:], fs=1/dt_fc, nperseg=256)
f_shed = freqs[np.argmax(psd)]
D, U_inf = 0.001, 1.0
St = f_shed * D / U_inf

# ── VTK frame list ────────────────────────────────────────────────────────────
vtk_files = sorted(
    glob.glob(os.path.join(vtk_dir, "openfoam-cylinder-ddes_*.vtk")),
    key=lambda f: int(re.search(r'_(\d+)\.vtk', f).group(1))
)
deltaT = 5e-5
vtk_times = [int(re.search(r'_(\d+)\.vtk', f).group(1)) * deltaT for f in vtk_files]

D    = 0.001
XMIN = -5  * D
XMAX =  30 * D
YLIM =  7  * D
cx   = (XMIN + XMAX) / 2

# camera window in metres (parallel projection — no clipping needed)
D    = 0.001
XMIN = -5  * D
XMAX =  30 * D
YLIM =  7  * D
cx   = (XMIN + XMAX) / 2

VLIM = 8000.0   # wake-appropriate clim (boundary layer saturates, wake visible)

# ── FIGURE 1: oscillation plots ───────────────────────────────────────────────
fig1, axes = plt.subplots(3, 2, figsize=(18, 14))
fig1.patch.set_facecolor("#f8f9fa")
fig1.suptitle("Cylinder DDES Re = 3 900  ·  Force Coefficients & Wake Statistics",
              fontsize=14, fontweight="bold", color="#0f172a")

def sa(ax, title):
    ax.set_facecolor("white")
    ax.set_title(title, fontsize=10, fontweight="bold", color="#1e293b", pad=5)
    ax.tick_params(labelsize=8)
    ax.spines[["top","right"]].set_visible(False)
    ax.spines[["left","bottom"]].set_color("#d1d5db")
    ax.grid(True, color="#e5e7eb", lw=0.6, ls="--")

# 1a. Cd vs time
ax = axes[0, 0]; sa(ax, "Drag coefficient Cd(t)")
ax.plot(t, Cd, color=BLUE, lw=0.8, alpha=0.7, label="Cd(t)")
ax.axhline(np.mean(Cd[half:]), color=RED, lw=1.2, ls="--",
           label=f"⟨Cd⟩ = {np.mean(Cd[half:]):.3f}")
ax.set_xlabel("t  [s]", fontsize=8); ax.set_ylabel("Cd", fontsize=8)
_cd_lo = np.percentile(Cd[half:], 1);  _cd_hi = np.percentile(Cd[half:], 99)
_cd_pad = 0.3 * (_cd_hi - _cd_lo)
ax.set_ylim(_cd_lo - _cd_pad, _cd_hi + _cd_pad)
ax.legend(fontsize=8)

# 1b. Cl vs time
ax = axes[0, 1]; sa(ax, "Lift coefficient Cl(t)")
ax.plot(t, Cl, color=ORANGE, lw=0.8, alpha=0.7, label="Cl(t)")
ax.axhline(0, color=GRAY, lw=0.6, ls=":")
Cl_rms = np.sqrt(np.mean(Cl[half:]**2))
ax.set_xlabel("t  [s]", fontsize=8); ax.set_ylabel("Cl", fontsize=8)
ax.text(0.97, 0.05, f"Cl_rms = {Cl_rms:.3f}", transform=ax.transAxes,
        fontsize=8, ha="right", color=ORANGE)
ax.legend(fontsize=8)

# 1c. PSD of Cl — Strouhal number
ax = axes[1, 0]; sa(ax, f"PSD of Cl  →  St = {St:.3f}  (f_shed = {f_shed:.1f} Hz)")
ax.semilogy(freqs, psd, color=PURPLE, lw=1.0)
ax.axvline(f_shed, color=RED, lw=1.2, ls="--", label=f"f_shed = {f_shed:.1f} Hz")
ax.axvspan(180, 230, alpha=0.10, color=GREEN, label="Expected 180–230 Hz")
ax.set_xlabel("Frequency  [Hz]", fontsize=8); ax.set_ylabel("PSD", fontsize=8)
ax.set_xlim(0, 800); ax.legend(fontsize=8)

# 1d. Wake pressure at 3D and 5D
ax = axes[1, 1]; sa(ax, "Wake pressure p/ρ at 3D and 5D downstream")
ax.plot(t_probe, p3D, color=BLUE,   lw=0.8, alpha=0.8, label="x = 3D")
ax.plot(t_probe, p5D, color=GREEN,  lw=0.8, alpha=0.8, label="x = 5D")
ax.set_xlabel("t  [s]", fontsize=8); ax.set_ylabel("p/ρ  [m²/s²]", fontsize=8)
_hp = len(p3D) // 2
_p_all = np.concatenate([p3D[_hp:], p5D[_hp:]])
_p_lo = np.percentile(_p_all, 1);  _p_hi = np.percentile(_p_all, 99)
_p_pad = 0.3 * (_p_hi - _p_lo)
ax.set_ylim(_p_lo - _p_pad, _p_hi + _p_pad)
ax.legend(fontsize=8)

# 1e. Wake Ux at 3D
ax = axes[2, 0]; sa(ax, "Wake streamwise velocity Ux at 3D downstream")
ax.plot(t_probe, Ux_3D, color=BLUE, lw=0.8, alpha=0.8)
ax.axhline(np.mean(Ux_3D[half*10//half:]), color=RED, lw=1.0, ls="--",
           label=f"⟨Ux⟩ = {np.mean(Ux_3D[len(Ux_3D)//2:]):.3f} m/s")
ax.set_xlabel("t  [s]", fontsize=8); ax.set_ylabel("Ux  [m/s]", fontsize=8)
ax.legend(fontsize=8)

# 1f. Wake Uy at 3D — should oscillate at shedding frequency
ax = axes[2, 1]; sa(ax, "Wake transverse velocity Uy at 3D downstream")
ax.plot(t_probe, Uy_3D, color=ORANGE, lw=0.8, alpha=0.8)
ax.axhline(0, color=GRAY, lw=0.6, ls=":")
ax.set_xlabel("t  [s]", fontsize=8); ax.set_ylabel("Uy  [m/s]", fontsize=8)

fig1.tight_layout(rect=[0, 0, 1, 0.96])
out1 = os.path.join(case_dir, "oscillations.png")
fig1.savefig(out1, dpi=150, bbox_inches="tight", facecolor=fig1.get_facecolor())
print(f"Saved: {out1}")

# ── FIGURE 2: KPI summary table ───────────────────────────────────────────────
fig2, ax_t = plt.subplots(figsize=(10, 5))
fig2.patch.set_facecolor("#f8f9fa")
ax_t.axis("off")
ax_t.set_title("Quantitative KPIs  ·  Cylinder DDES Re = 3 900",
               fontsize=13, fontweight="bold", color="#0f172a", pad=10)

rows = [
    ["Re",                  "3 900",              "—",              "Sub-critical regime"],
    ["⟨Cd⟩",               f"{np.mean(Cd[half:]):.3f}", "1.0 – 1.3",  "Coarse mesh; expect higher"],
    ["Cl_rms",              f"{Cl_rms:.3f}",       "~0.3 – 0.5",    ""],
    ["St",                  f"{St:.3f}",           "~0.21",          f"f_shed = {f_shed:.1f} Hz"],
    ["⟨Ux⟩ at 3D",         f"{np.mean(Ux_3D[len(Ux_3D)//2:]):.3f} m/s", "—", "Velocity deficit in wake"],
    ["⟨p/ρ⟩ inlet",        f"{np.mean(p3D[len(p3D)//2:]):.2f} m²/s²", "—", ""],
    ["Δt",                  "5×10⁻⁵ s",           "—",              "CFL_max ≈ 4.4"],
    ["Frames written",      "161",                 "—",              "0 – 0.08 s physical time"],
]
col_labels = ["KPI", "Simulated", "Reference", "Notes"]
tbl = ax_t.table(cellText=rows, colLabels=col_labels, loc="center", cellLoc="left")
tbl.auto_set_font_size(False); tbl.set_fontsize(10); tbl.scale(1.2, 1.8)
for (r, c), cell in tbl.get_celld().items():
    cell.set_edgecolor("#d1d5db")
    if r == 0:
        cell.set_facecolor("#1e293b"); cell.set_text_props(color="white", fontweight="bold")
    elif r % 2 == 0:
        cell.set_facecolor("#f1f5f9")
    else:
        cell.set_facecolor("white")

out2 = os.path.join(case_dir, "kpi_table.png")
fig2.savefig(out2, dpi=150, bbox_inches="tight", facecolor=fig2.get_facecolor())
print(f"Saved: {out2}")

# ── ANIMATION: vorticity z-component ─────────────────────────────────────────
print(f"Rendering {len(vtk_files)} animation frames...")

cx = (XMIN + XMAX) / 2   # 0.0125 m

frame_imgs = []
for i, fpath in enumerate(vtk_files):
    m  = pv.read(fpath)
    sl = m.slice(normal="z", origin=(0, 0, 0))
    sl["vz"] = sl["vorticity"][:, 2]

    pl = pv.Plotter(off_screen=True, window_size=[1600, 700])
    pl.set_background("#0f172a")
    pl.add_mesh(sl, scalars="vz", cmap="RdBu", clim=[-VLIM, VLIM],
                show_edges=False,
                scalar_bar_args={"title": "ωz  [1/s]", "color": "white",
                                 "title_font_size": 14, "label_font_size": 11,
                                 "vertical": False, "position_x": 0.2,
                                 "position_y": 0.02, "width": 0.6, "height": 0.07})

    pl.camera.position         = (cx, 0.0, 1.0)
    pl.camera.focal_point      = (cx, 0.0, 0.0)
    pl.camera.view_up          = (0, 1, 0)
    pl.camera.parallel_projection = True
    pl.camera.parallel_scale   = YLIM

    t_val = vtk_times[i]
    pl.add_text(f"t = {t_val:.4f} s    Re = 3900    SA-DDES",
                position="upper_left", font_size=11, color="white")
    pl.add_text(f"St = {St:.3f}    f_shed = {f_shed:.1f} Hz",
                position="upper_right", font_size=11, color="white")
    frame_imgs.append(pl.screenshot(None, return_img=True))
    pl.close()
    if i % 20 == 0:
        print(f"  frame {i+1}/{len(vtk_files)}")

out_anim = os.path.join(case_dir, "vortex_shedding.mp4")
ffmpeg_exe = imageio.plugins.ffmpeg.get_exe()
with imageio.get_writer(out_anim, fps=20, codec="libx264",
                        ffmpeg_log_level="quiet",
                        ffmpeg_params=["-pix_fmt", "yuv420p", "-crf", "20"],
                        macro_block_size=None) as writer:
    for img in frame_imgs:
        writer.append_data(img)
print(f"Saved: {out_anim}")
