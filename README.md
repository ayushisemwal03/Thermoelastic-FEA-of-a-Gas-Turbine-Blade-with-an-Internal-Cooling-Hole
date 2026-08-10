# Thermoelastic FEA of a Gas Turbine Blade with an Internal Cooling Hole

A 2D Finite Element solver (built in Python) for the coupled steady-state thermal and thermoelastic stress analysis of a
turbine blade cross-section with a single internal cooling passage.

---

## 1. What this project does

Turbine blades in a gas turbine hot section sit in a hostile thermal environment — hot combustion gas on the outside, cooler internal cooling air flowing through passages inside the blade. This project builds a 2D plane-stress thermoelastic FEA pipeline **entirely from first principles** — mesh generation, thermal conduction/convection solver, and a coupled thermal-stress solver — and uses it to study:

1. How steady-state temperature distributes through a NACA 0020 blade cross-section under combined external convective heating and internal cooling-hole convection.
2. The resulting thermal stresses caused by differential thermal expansion, with the blade root modeled as fully clamped.
3. Whether the finite element mesh is fine enough for the results to be trustworthy (a mesh convergence study), which is the central verification step of any FEA project.

Everything — the constant-strain triangle (CST) element formulation, the global stiffness assembly, the boundary condition handling, the mesh generator, and the convergence study — is custom-written, not pulled from a library like FEniCS/Abaqus/ANSYS. This was a deliberate choice: the goal was to demonstrate understanding of the FEM machinery itself (element stiffness matrices, weak-form assembly, Dirichlet BC elimination), not just to operate a commercial solver.

---

## 2. Physical problem setup

| Aspect | Description |
|---|---|
| Geometry | NACA 0020 airfoil cross-section, unit chord, with a circular cooling hole at 25% chord |
| Blade root | Fully clamped (all DOFs fixed) at the leading 2% of chord |
| External surface | Convective heating from hot combustion gas |
| Cooling hole surface | Convective cooling from internal cooling air |
| Analysis type | Steady-state 2D heat conduction, followed by 2D plane-stress thermoelasticity |
| Element type | 3-node Constant Strain Triangle (CST), linear shape functions |

### Governing physics
- **Thermal:** steady-state 2D conduction, `∇·(k∇T) = 0`, with Robin (convective) boundary conditions on the outer aerodynamic surface and the cooling-hole surface, expressed via a standard `h(T_∞ − T)` boundary integral term added to both the element stiffness matrix and load vector.
- **Structural:** 2D plane-stress linear elasticity with a thermal eigenstrain term `ε_th = α(T − T_ref)` subtracted from total strain before computing stress, so the mechanical stiffness matrix is coupled to the thermal solution through an equivalent nodal thermal load vector — the standard weak thermoelastic coupling approach for a one-way (thermal → structural) analysis.

### Inputs / material & boundary data

| Parameter | Symbol | Value |
|---|---|---|
| Thermal conductivity | `k` | 25 W/m·K |
| External (hot-gas) convection coefficient | `h` | 1500 W/m²·K |
| Hot gas freestream temperature | `T∞` | 1600 K |
| Cooling air temperature | `T_cool` | 600 K |
| Young's modulus | `E` | 200 GPa |
| Poisson's ratio | `ν` | 0.3 |
| Coefficient of thermal expansion | `α` | 1.4 × 10⁻⁵ /K |
| Reference (stress-free) temperature | `T_ref` | 300 K |
| Cooling hole location / radius | — | x = 0.25c, r = 0.04c |

---

## 3. Modeling assumptions (explicitly stated for transparency)

- 2D plane-stress elasticity (thin blade section approximation) — no spanwise/3D effects.
- Steady-state thermal conduction only — no transient start-up/shutdown thermal transients.
- Constant, temperature-independent isotropic material properties.
- Linear elastic material — no plasticity, creep, or high-temperature material softening.
- No radiation or oxidation modeled at the hot-gas boundary.
- No centrifugal (rotational) body-force loading — thermal loading only.
- The blade root is modeled as an idealized fully-clamped boundary. This is a standard simplification, but it introduces a **local geometric stress singularity** at the root corner (a mathematical artifact of fixing a straight edge against a free edge) — this is called out explicitly in the results/limitations section below, since it directly affects how the local (as opposed to global) results should be interpreted.

These are stated up front deliberately — every FEA model is an approximation of reality, and being explicit about what's simplified (rather than presenting results as if they capture every physical effect) is itself part of doing the analysis correctly.

---

## 4. Methodology

1. **Mesh generation** (`generate_mesh`) — boundary points are placed along the airfoil surface and the cooling-hole circumference, combined with an interior structured point grid, and triangulated using Delaunay triangulation (`scipy.spatial.Delaunay`). Elements outside the airfoil or inside the hole are discarded, winding is enforced counter-clockwise, and 3 iterations of boundary-preserving Laplacian smoothing improve element quality.
2. **Thermal FE solve** (`solve_thermal`) — assembles the global conduction stiffness matrix plus convective boundary stiffness/load contributions, applies the internal cooling-hole temperature as a Dirichlet condition, and solves the sparse linear system (`scipy.sparse.linalg.spsolve`) for the nodal temperature field.
3. **Thermoelastic FE solve** (`solve_mechanical_generic`) — assembles the CST mechanical stiffness matrix and an equivalent thermal load vector from the per-element average temperature rise, applies the clamped-root Dirichlet condition, solves for nodal displacements, then recovers element stress (von Mises and principal stresses) from the strain-displacement matrix.
4. **Verification against closed-form solutions** (`validate_thermoelastic_formulation`) — before running the actual blade problem, the thermoelastic element formulation is checked against two textbook cases with known analytical answers (Section 5). This is a standard FEA code-verification step, done *before* trusting any blade-shaped results.
5. **Mesh convergence study** — the full pipeline is re-run at four mesh densities (resolution factors 0.8×, 1.2×, 1.6×, 2.0×, giving 1,326 → 7,634 nodes) and the **global strain energy** (`0.5 · Uᵀ · F`) is tracked as the primary convergence metric, since it is a single integrated scalar that is far less sensitive to local mesh noise than a peak nodal/element value.

---

## 5. Verification (closed-form checks — run automatically before the main study)

Two independent analytical checks validate the thermoelastic element formulation itself, using a simple 2-element unit-square patch with a uniform 100 K temperature rise:

| Check | Expected (theory) | Computed | Result |
|---|---|---|---|
| Free-expansion tip displacement, `u_x = αΔT·L` | 1.4000 × 10⁻³ m | 1.4000 × 10⁻³ m | ✅ Match |
| Free-expansion stress (should be ~0, unconstrained) | 0 Pa | 5.13 × 10⁻⁸ Pa | ✅ Effectively zero |
| Fully-clamped block stress, `σ = EαΔT / (1−ν)` | 4.00 × 10⁸ Pa | 4.00 × 10⁸ Pa | ✅ Match |

Both checks pass to numerical precision, confirming the CST thermal and thermoelastic
formulation (element stiffness, thermal load vector, and Dirichlet BC handling) is correctly
implemented before it's applied to the actual blade geometry.

---

## 6. Results

### 6.1 Temperature and stress fields (finest mesh, 7,634 nodes)

![Blade thermal and stress results](results/blade_mda_results.png)

- Peak temperature reaches the hot-gas freestream value (1600 K) at the outer surface, with a strong gradient down to the cooling-air temperature (600 K) around the internal hole — as expected for convective boundary conditions on both surfaces.
- The von Mises stress field shows two concentrations: one around the cooling hole (expected — holes are stress raisers under thermal gradients) and one at the clamped root and sharp leading-edge tip. The **root/leading-edge values are singularity-dominated** (see Section 7) and should not be read as converged, physically meaningful peak stresses — the hole-region stress field away from the immediate boundary is the more physically trustworthy result.

### 6.2 Mesh convergence study

![Mesh convergence](results/mesh_convergence.png)

| Mesh factor | Nodes | Elements | Global strain energy (J) | Relative change from previous mesh |
|---|---|---|---|---|
| 0.8 | 1,326 | 2,424 | 9,764,330.80 | — |
| 1.2 | 2,860 | 5,376 | 9,762,980.62 | 0.014% |
| 1.6 | 4,958 | 9,458 | 9,763,412.01 | 0.004% |
| 2.0 | 7,634 | 14,708 | 9,763,145.95 | 0.003% |

The global strain energy — an integrated, mesh-noise-resistant scalar — varies by **less than 0.02% across a >5.7× increase in node count**, well inside any standard engineering convergence criterion (typically 1–2%). This demonstrates that the discretization is fine enough for the global thermoelastic solution to be considered mesh-independent.

Maximum nodal temperature (1600.00 K) and maximum displacement magnitude (~16.42 mm, varying by <0.04% across all four meshes) show the same converged behavior.

---

## 7. Known limitations / what NOT to over-claim from this analysis

Being upfront about this is part of doing the analysis honestly, and it's the kind of thing that comes up directly in a viva/interview about the project:

- **The fully-clamped root and the sharp leading-edge tip are geometric stress singularities.** With linear CST elements, the *local* peak stress at these two locations does not converge with mesh refinement — it will keep increasing indefinitely as the mesh is refined further, because it's a mathematical artifact of the idealized fixed/free geometry, not a physical material stress. This is a textbook, well-documented limitation of low-order finite elements at re-entrant/discontinuous boundary conditions, not a bug in the solver — the closed-form verification in Section 5 confirms the element formulation itself is correct.
- The global strain-energy convergence result (Section 6.2) is the metric to cite for "the mesh is fine enough" — the raw peak von Mises stress value should **not** be quoted as a converged design stress without further treatment (e.g., stress linearization at a fixed distance from the singularity, or a design allowable derived by a different method).
- No plasticity, creep, centrifugal loading, or transient thermal effects are modeled — this is a linear-elastic, steady-state, thermally-loaded static analysis only.

---

## 8. Repository structure

```
.
├── README.md
├── src/
│   └── turbine_blade_thermoelastic_fem.py   # complete, self-contained solver + study
├── results/
│   ├── blade_mda_results.png                # temperature + von Mises stress contours
│   ├── mesh_convergence.png                 # strain-energy convergence plots
│   └── converged_blade_results.vtk          # full-field result, viewable in ParaView
└── run_log.txt                              # captured console output of the run below
```

---

## 9. How to run

**Requirements:** Python 3.9+, `numpy`, `scipy`, `matplotlib`

```bash
pip install numpy scipy matplotlib
python src/turbine_blade_thermoelastic_fem.py
```

Running the script will:
1. Print the modeling assumptions.
2. Run and print the closed-form verification checks (Section 5).
3. Run the 4-mesh convergence study, printing mesh stats and results at each resolution.
4. Save `blade_mda_results.png`, `mesh_convergence.png`, and `converged_blade_results.vtk` (openable in [ParaView](https://www.paraview.org/) for interactive 3D-style inspection of the field results).

Total run time for all four mesh resolutions is well under a minute on a standard laptop.

---

## 10. Tools & libraries used

| Tool | Purpose |
|---|---|
| Python (NumPy, SciPy) | Core FEM implementation — matrix assembly, sparse linear solve |
| `scipy.spatial.Delaunay` | Unstructured triangular mesh generation |
| Matplotlib | Contour plotting and convergence plots |
| ParaView (optional) | Visualizing the exported `.vtk` field results |

No commercial or third-party FEM package (Abaqus, ANSYS, Nastran, FEniCS, etc.) was used — the element formulation, assembly, and solver are implemented from scratch, which was the point of doing this as a term project for the FEM elective.
