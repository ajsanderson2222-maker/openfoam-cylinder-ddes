# Cylinder in Cross-Flow — SA-DDES at Re = 3 900

A transient, turbulence-resolving simulation of incompressible flow past a circular cylinder at Reynolds number 3 900 using OpenFOAM 13. The case demonstrates Delayed Detached-Eddy Simulation (SA-DDES), Kármán vortex shedding, force-coefficient time-series analysis, and vorticity-field animation.

---

## Table of Contents

1. [Physical Problem](#1-physical-problem)
2. [Domain and Geometry](#2-domain-and-geometry)
3. [Mesh](#3-mesh)
4. [Boundary Conditions](#4-boundary-conditions)
5. [Turbulence Model — Why SA-DDES](#5-turbulence-model--why-sa-ddes)
6. [Solver and Numerical Schemes](#6-solver-and-numerical-schemes)
7. [Time-stepping and Run Control](#7-time-stepping-and-run-control)
8. [Post-processing Function Objects](#8-post-processing-function-objects)
9. [Results](#9-results)
10. [Animations](#10-animations)
11. [Future Improvements](#11-future-improvements)
12. [How to Run](#12-how-to-run)

---

## 1. Physical Problem

Flow past a circular cylinder is one of the canonical benchmark problems in computational fluid dynamics. At Re ≈ 3 900 the boundary layer remains laminar to separation, but the separated shear layers transition to turbulence in the near wake. This places the case firmly in the **sub-critical** regime: fully turbulent 2-D RANS models overpredict Cd and suppress the unsteady shedding, while DNS is too expensive for engineering use. Scale-resolving simulation — here DDES — is the appropriate tool.

| Parameter | Value |
|---|---|
| Cylinder diameter D | 1 mm |
| Free-stream velocity U∞ | 1.0 m/s |
| Kinematic viscosity ν | 2.564 × 10⁻⁷ m²/s |
| Reynolds number Re = U∞D/ν | **3 900** |
| Expected Strouhal number St | ~0.21 |
| Expected shedding frequency f | ~210 Hz |
| Working fluid | Water-like (ρ = 1 000 kg/m³) |

---

## 2. Domain and Geometry

The domain is a thin slab extruded one diameter in the spanwise (z) direction to create a quasi-2D simulation. Front and back faces are treated as `empty` patches (OpenFOAM's designation for the homogeneous direction in a 2D case).

```
        100D
  ┌──────────────────────────┐
  │                          │
  │                          │
100D         ○ D=1mm         │  → U∞ = 1.0 m/s
  │                          │
  │                          │
  └──────────────────────────┘
 inlet                    outlet
```

- **Streamwise extent** x ∈ [−100D, +100D] — 100 diameters upstream and downstream to avoid blockage and outlet-reflection effects.
- **Cross-stream extent** y ∈ [−100D, +100D] — blockage ratio < 1 %.
- **Spanwise thickness** z ∈ [−D/2, +D/2] — one diameter, giving a single cell layer and empty BCs.

The large upstream distance allows the Spalart-Allmaras working variable (nuTilda) to reach free-stream equilibrium before impinging on the cylinder.

---

## 3. Mesh

### Generation procedure

The mesh is built with two OpenFOAM utilities:

```bash
blockMesh    # builds the upper half of the domain (O-grid topology)
mirrorMesh   # reflects across y = 0 to produce the full symmetric domain
```

`mirrorMesh` is preferred over mirroring manually in `blockMeshDict` because it preserves patch-naming consistency and avoids duplicating the vertex/block definitions.

### Topology

The mesh uses a **structured O-grid** topology centred on the cylinder. An O-grid concentrates cells around the cylinder in a near-body annular region (`layerMax = 8D`) and then transitions to a coarser Cartesian background grid toward the far field. This topology:

- keeps the cells aligned with the local flow direction near the wall (minimising numerical diffusion);
- allows independent grading of the radial and circumferential directions;
- avoids high-aspect-ratio cells at the poles that a purely Cartesian grid would produce.

```
    far field (Cartesian, coarse)
    ┌──────────────────────────┐
    │    O-grid shell (8D)     │
    │   ┌──────────────┐       │
    │   │   ○ cylinder │       │
    │   └──────────────┘       │
    └──────────────────────────┘
```

### Cell counts

| Region | Cells (one half, before mirror) |
|---|---|
| Circumferential (near-wake side) | 40 |
| Circumferential (upstream side) | 26 |
| Radial (O-grid layer) | 65 |
| x-join region | 25 |
| x-outlet region | 25 |
| Inlet region | 15 |
| **Total after mirrorMesh** | **14 860** |

### Mesh image

![Mesh](mesh.png)

*Left: isometric view of the full extruded slab. Centre: close-up of the O-grid near the cylinder (clipped to ±4.5D). Right: plan view (x-y plane) showing the domain extent.*

---

## 4. Boundary Conditions

### Velocity (U)

| Patch | Type | Value |
|---|---|---|
| `inlet` | `fixedValue` | (1.0, 0, 0) m/s |
| `outlet` | `zeroGradient` | — |
| `cylinder` | `noSlip` | — |
| `wall` (top/bottom) | `noSlip` | — |
| `front` / `back` | `empty` | — |

A `fixedValue` inlet sets a uniform plug-flow profile, appropriate for a far-field inlet 100D upstream where boundary-layer development is negligible. `zeroGradient` at the outlet extrapolates the velocity field and is compatible with the `fixedValue` pressure outlet.

### Pressure (p, kinematic: m²/s²)

| Patch | Type | Value |
|---|---|---|
| `inlet` | `zeroGradient` | — |
| `outlet` | `fixedValue` | 0 m²/s² |
| `cylinder` | `zeroGradient` | — |
| `wall` | `zeroGradient` | — |

Setting p = 0 at the outlet defines the reference pressure and allows a pressure gradient to drive the flow. The inlet uses `zeroGradient` to avoid over-constraining the pressure field. The p/U combination is consistent with the incompressible PIMPLE pressure-velocity coupling algorithm.

### Spalart-Allmaras working variable (nuTilda, m²/s)

| Patch | Type | Value |
|---|---|---|
| `inlet` | `fixedValue` | 1.282 × 10⁻⁶ m²/s |
| `outlet` | `inletOutlet` | 1.282 × 10⁻⁶ m²/s |
| `cylinder` | `fixedValue` | 0 |
| `wall` | `fixedValue` | 0 |

The inlet value is set to `nuTilda = 5ν`, which is the standard low-turbulence free-stream initialisation for the Spalart-Allmaras model (corresponding to a turbulence intensity of roughly 0.1–0.3%). Zero is imposed on solid walls because the SA model uses nuTilda directly as its eddy-viscosity proxy and the no-slip condition requires it to vanish at the surface. `inletOutlet` at the outlet acts as `zeroGradient` when flow leaves the domain and `fixedValue` when backflow occurs, preventing unphysical nuTilda values from entering during recirculation events.

---

## 5. Turbulence Model — Why SA-DDES

### The RANS limitation at Re = 3 900

At this Reynolds number, the separated shear layers roll up into coherent vortices that are shed alternately from the top and bottom of the cylinder — the **Kármán vortex street**. These structures are inherently three-dimensional and unsteady. A steady RANS model by design eliminates unsteady fluctuations and replaces them with a turbulent diffusivity; for cylinder flow this leads to:

- Cd significantly overpredicted or underpredicted depending on the model.
- Artificial suppression of shedding, yielding a steady symmetric wake.
- Poor prediction of the near-wake recirculation length.

### Detached Eddy Simulation (DES)

DES (Spalart et al., 1997) was designed specifically for massively separated flows. It acts as RANS in attached boundary-layer regions — where LES would require prohibitively fine near-wall grids — and switches to LES in separated regions where the mesh is fine enough to resolve the dominant eddies.

The switching criterion uses the wall distance d and the local grid length scale Δ:

```
d_DDES = d - f_d · max(0, d - C_DES · Δ)
```

where f_d is a shielding function that keeps RANS active inside the attached boundary layer.

### Why SA-DDES specifically (not k-ω SST DES)

OpenFOAM 13 provides `SpalartAllmarasDDES` as the recommended formulation:

- **Single-equation simplicity.** SA has one transport equation (for nuTilda) versus two for k-ω SST. Fewer equations means lower per-step cost, which matters for long transient runs.
- **DDES correction.** The "Delayed" variant (Spalart et al., 2006) adds the shielding function f_d that prevents premature LES activation inside the boundary layer — the so-called "grey area" problem of classic DES. This is important even on a coarse mesh where the O-grid cells near the cylinder surface are slightly too large for full LES.
- **Benchmarked against this flow.** Re = 3 900 cylinder flow is one of the reference cases used to validate SA-DDES in the original 2006 paper, making comparison straightforward.

### OpenFOAM configuration

```
// constant/momentumTransport
simulationType   LES;          // tells OpenFOAM to use the LES framework
LES
{
    model        SpalartAllmarasDDES;
    delta        cubeRootVol;   // LES filter width = cell volume^(1/3)
    turbulence   on;
}
```

The `delta cubeRootVol` length-scale estimate is the standard choice for unstructured or structured O-grid meshes. It provides a locally-varying filter width proportional to the cube root of the cell volume, which degrades gracefully as cells grow toward the far field.

---

## 6. Solver and Numerical Schemes

### Solver: `incompressibleFluid` with PIMPLE

OpenFOAM 13 uses the `incompressibleFluid` solver (successor to `pimpleFoam`). It implements the **PIMPLE** algorithm — a combination of PISO (Pressure Implicit with Splitting of Operators) and SIMPLE outer iterations. For this case:

```
// system/fvSolution — PIMPLE block
PIMPLE
{
    momentumPredictor  no;
    nOuterCorrectors   2;   // outer PIMPLE loops per time step
    nCorrectors        2;   // inner pressure-velocity loops (PISO)
    nNonOrthogonalCorrectors 0;
}
```

`momentumPredictor no` skips the explicit momentum predictor step. This is safe here because the mesh is relatively orthogonal (O-grid) and reduces cost. Two outer correctors allow the pressure and velocity to converge tightly within each time step, which is necessary when the time step is large relative to the acoustic Courant number. Two inner PISO correctors are sufficient for the near-incompressible, low-CFL wake region even though max CFL near the cylinder surface reaches ~8 (boundary-layer cells are very thin).

### Temporal discretisation

```
// system/fvSchemes
ddtSchemes { default Euler; }
```

First-order **Euler** implicit time integration. It is unconditionally stable regardless of CFL, which allows the large time step needed to resolve shedding without being constrained by the thin cells near the cylinder wall. For higher-accuracy temporal resolution the scheme could be upgraded to `backward` (second-order BDF2) or `CrankNicolson 0.9`, but Euler is adequate for demonstrating the shedding dynamics on a coarse mesh.

### Spatial discretisation

| Term | Scheme | Rationale |
|---|---|---|
| `div(phi,U)` | `Gauss linearUpwind limited` | Linear-upwind is second-order and bounded; the `limited` gradient limiter prevents oscillations near the cylinder |
| `div(phi,nuTilda)` | `Gauss limitedLinear 1` | Flux-limited linear scheme for the SA transport variable; limitedLinear blends toward upwind near discontinuities |
| `laplacian(*)` | `Gauss linear corrected` | Second-order with non-orthogonality correction |
| `grad(U)` | `cellLimited Gauss linear 1` | Cell-limited to ensure gradient boundedness on the O-grid |
| `snGrad` | `corrected` | Non-orthogonality correction at faces |

`linearUpwind` is preferred over pure `linear` (central differencing) for this case because central differencing can produce unphysical oscillations in the separated shear layers where steep gradients exist. The `limited` qualifier applies a gradient limiter that clips the face value to the upwind cell value when the interpolated face value would overshoot — effectively blending toward first-order upwind only where needed.

### Linear solvers

| Field | Solver | Rationale |
|---|---|---|
| `p` | PCG + DIC preconditioner | Conjugate gradient with diagonal incomplete Cholesky preconditioner — standard for symmetric pressure systems |
| `pFinal` | PCG, relTol = 0 | Final pressure solve converges to absolute tolerance |
| `U`, `nuTilda` | smoothSolver + symGaussSeidel | Efficient for non-symmetric transport equations |

---

## 7. Time-stepping and Run Control

```
// system/controlDict
deltaT       5e-05;     // 50 µs time step
endTime      0.08;      // 80 ms physical time
writeControl timeStep;
writeInterval 10;       // write every 10 steps = every 0.5 ms
```

### Time step rationale

The shedding frequency is approximately 210 Hz (expected) → period T ≈ 4.8 ms. With Δt = 50 µs there are ~96 time steps per shedding cycle, giving adequate temporal resolution of the oscillatory forces. The Courant number in the bulk wake region (Ux ≈ 0.6–1.0 m/s, Δx ≈ D = 1 mm) is:

```
CFL_wake ≈ U∞ · Δt / Δx = 1.0 × 5×10⁻⁵ / 1×10⁻³ = 0.05
```

Boundary-layer cells near the cylinder are much thinner, driving a peak CFL of ~8.6. Because the Euler scheme is unconditionally stable, this is acceptable for the PIMPLE solver (the pressure-velocity iteration converges regardless), and the boundary-layer dynamics are RANS-modelled anyway within the DDES shielding region.

### Physical time window

80 ms covers approximately 17 shedding cycles (at the simulated f = 156 Hz), providing enough data for:

- Converged mean Cd and Cl statistics in the second half of the run.
- A 256-point Welch periodogram for Strouhal number extraction.
- 161 output frames for the vorticity animation.

Total wall-clock runtime: **~137 seconds** on a single core.

---

## 8. Post-processing Function Objects

All function objects are defined in `system/functions` and execute in-solver at runtime, avoiding a separate post-processing step for the time series.

### Force coefficients (`forceCoeffsIncompressible`)

```
// system/forcesIncompressible (included via #includeFunc)
patches     (cylinder);
rho         rhoInf;
rhoInf      1000;
liftDir     (0 1 0);
dragDir     (1 0 0);
CofR        (0 0 0);
pitchAxis   (0 0 1);
magUInf     1.0;
lRef        0.001;          // D
Aref        2e-06;          // D × span = 1mm × 2mm
```

Non-dimensionalisation uses the standard definitions:

```
Cd = Fdrag / (0.5 · ρ · U∞² · A_ref)
Cl = Flift / (0.5 · ρ · U∞² · A_ref)
```

where A_ref = D × span = 2 × 10⁻⁶ m².

### Wake probes (`wakeProbe`)

Two point probes sample p and U at every time step (writeInterval = 1):

| Probe | Location |
|---|---|
| Probe 1 | x = 3D = 3 mm downstream |
| Probe 2 | x = 5D = 5 mm downstream |

These allow: (1) direct FFT of Uy to extract the shedding frequency independently from Cl; (2) time-averaged streamwise velocity deficit `⟨Ux⟩ / U∞` as a wake-recovery metric.

### Vorticity field

The `vorticity` function object computes `ω = ∇ × U` and writes it to each output time directory. The z-component ωz is used for the animation because it directly visualises the alternating sign of the shed vortices.

### Q-criterion

The `Q` function object computes the second invariant of the velocity gradient tensor:

```
Q = 0.5 · (|Ω|² − |S|²)
```

where Ω is the rotation rate tensor and S the strain rate tensor. Regions with Q > 0 have rotation dominating strain — the standard definition of a vortex core. This field is written for potential iso-surface visualisation in ParaView.

---

## 9. Results

### Force coefficient histories

![Oscillations](oscillations.png)

*Top row: Cd(t) and Cl(t) time histories. Middle row: Welch PSD of Cl and wake pressure at 3D and 5D. Bottom row: streamwise and transverse velocity at the 3D wake probe.*

### Quantitative KPIs

![KPI Table](kpi_table.png)

| KPI | Simulated | Literature (Re = 3 900) | Notes |
|---|---|---|---|
| Re | 3 900 | — | Sub-critical regime |
| ⟨Cd⟩ | **1.490** | 0.99 – 1.10 | Elevated; coarse-mesh DDES over-separates |
| Cl_rms | **1.107** | ~0.3 – 0.5 | High oscillation amplitude on coarse mesh |
| St = f·D/U∞ | **0.156** | ~0.21 | Under-predicted shedding frequency |
| f_shed | **156 Hz** | ~210 Hz | Consistent with St underestimate |
| ⟨Ux⟩ at 3D | **0.622 m/s** | — | 38 % velocity deficit in near wake |
| Δt | 5 × 10⁻⁵ s | — | ~96 steps/cycle at simulated frequency |
| Frames written | 161 | — | 0 – 0.08 s physical time |
| Wall-clock time | ~137 s | — | Single core, 14 860 cells |

### Discussion

**Drag coefficient.** ⟨Cd⟩ = 1.49 exceeds the benchmark range of 0.99–1.10 (Norberg 1994, Parnaudeau et al. 2008). This is expected on a coarse O-grid mesh: the DDES model switches to LES in the wake but the cells are too large to resolve the fine-scale turbulent structures responsible for accurate base pressure recovery. Over-resolution of the separation leads to a deeper recirculation zone, lower base pressure, and higher drag.

**Strouhal number.** St = 0.156 is below the sub-critical benchmark of ~0.21. Coarse near-wake resolution shifts the dominant shedding mode to a lower frequency because the shear layers roll up later (further downstream), lengthening the effective shedding wavelength.

**Cl amplitude.** Cl_rms = 1.11 is approximately double the expected value. On a coarse mesh the alternating vortices are more coherent and stronger than on a refined mesh where 3D turbulent breakdown reduces their organised azimuthal strength.

All three deviations are consistent with each other and with the known behaviour of under-resolved DES at this Reynolds number. They motivate the mesh refinement items listed under [Future Improvements](#11-future-improvements).

---

## 10. Animations

### Vorticity (ωz) — Kármán vortex street

The animation `vortex_shedding.mp4` shows the z-component of vorticity on the x-y midplane (z = 0) over 161 frames spanning 0 – 80 ms.

- **Colour map:** RdBu diverging, ±8 000 s⁻¹ (wake-appropriate scale; boundary-layer values exceed this but are saturated deliberately so the vortex structure in the wake is visible).
- **View:** x ∈ [−5D, 30D], y ∈ ±7D — centred on the near wake; far-field cells are outside the viewport.
- **Camera:** parallel projection (no perspective distortion), half-height = 7D.

The alternating red (positive ωz, counter-clockwise) and blue (negative ωz, clockwise) patches rolling downstream are the signature of the Kármán vortex street.

---

## 11. Future Improvements

| Item | Impact | Effort |
|---|---|---|
| **Mesh refinement** — increase `scalingFactor` from 5 to 10–15, add wall-normal refinement to y⁺ ≈ 1 | Bring Cd, St, Cl_rms into benchmark range | Medium |
| **3D spanwise extent** — extend span to 3D–6D and add periodic BCs; replace `empty` with a real LES spanwise dimension | DDES currently cannot break 3D in the wake due to the single-cell span; a real 3D domain would give far more accurate turbulent statistics | High |
| **Higher-order time integration** — switch `ddtSchemes default` to `backward` (BDF2) or `CrankNicolson 0.9` | Reduce temporal truncation error; important if Δt stays large | Low |
| **Longer run time** — extend to 0.3 – 0.5 s (≥ 60 shedding cycles) | Improve PSD frequency resolution; reduce statistical uncertainty on ⟨Cd⟩ and Cl_rms | Low (just increase endTime) |
| **Cp distribution** — extract pressure coefficient around the cylinder surface vs. azimuthal angle θ and compare with Norberg (1994) | Diagnostic for separation point and base pressure | Medium |
| **Iso-surface animation** — render Q > 0 iso-surfaces coloured by U | More physically revealing vortex visualisation than ωz slice | Medium |
| **Adaptive Δt** — switch to `adjustTimeStep yes; maxCo 0.5` | Maintain CFL ≤ 0.5 everywhere; improve accuracy without fixing Δt | Low |

---

## 12. How to Run

### Prerequisites

- OpenFOAM 13 (sourced in environment)
- Python 3 with `pyvista`, `matplotlib`, `scipy`, `imageio[ffmpeg]`, `numpy`

```bash
# create and activate virtual environment
python3 -m venv .venv
source .venv/bin/activate
pip install pyvista matplotlib scipy imageio[ffmpeg] numpy
```

### Mesh

```bash
blockMesh          # build upper-half O-grid
mirrorMesh         # mirror across y = 0
```

### Run

```bash
foamRun            # transient incompressibleFluid solver (PIMPLE + SA-DDES)
```

The run writes time directories every 10 steps. Total physical time: 0.08 s (~137 s wall-clock on one core).

### Export to VTK and post-process

```bash
foamToVTK          # convert OpenFOAM time directories → VTK/
source .venv/bin/activate
python postprocess.py   # generates oscillations.png, kpi_table.png, vortex_shedding.mp4
```

### Directory layout

```
openfoam-cylinder-ddes/
├── 0/                          # initial conditions (U, p, nuTilda)
├── constant/
│   ├── momentumTransport       # SA-DDES model selection
│   ├── physicalProperties      # nu = 2.564e-7 m²/s (Re = 3 900)
│   └── polyMesh/               # mesh (generated by blockMesh + mirrorMesh)
├── system/
│   ├── blockMeshDict           # O-grid topology definition
│   ├── controlDict             # run parameters
│   ├── fvSchemes               # Euler + linearUpwind + corrected laplacian
│   ├── fvSolution              # PIMPLE + PCG/smoothSolver
│   ├── functions               # vorticity, Q, wakeProbe, forceCoeffs
│   └── forcesIncompressible    # force coefficient reference values
├── VTK/                        # foamToVTK output (gitignored)
├── postProcessing/             # function-object time series (gitignored)
├── postprocess.py              # plots + MP4 animation
├── preview_frame.py            # single-frame camera calibration helper
├── render_mesh.py              # 3-panel mesh image generator
├── mesh.png
├── oscillations.png
├── kpi_table.png
└── vortex_shedding.mp4
```

---

## References

- Spalart, P. R. et al. (1997). "A new version of detached-eddy simulation, resistant to ambiguous grid densities." *Theoretical and Computational Fluid Dynamics*, 20(3), 181-195.
- Spalart, P. R. et al. (2006). "A new version of detached-eddy simulation, resistant to ambiguous grid densities." *Theoretical and Computational Fluid Dynamics*, 20(3), 181-195. (DDES extension)
- Norberg, C. (1994). "An experimental investigation of the flow around a circular cylinder: influence of aspect ratio." *Journal of Fluid Mechanics*, 258, 287–316.
- Parnaudeau, P. et al. (2008). "Experimental and numerical studies of the flow over a circular cylinder at Reynolds number 3 900." *Physics of Fluids*, 20, 085101.
- OpenFOAM 13 documentation: https://openfoam.org
