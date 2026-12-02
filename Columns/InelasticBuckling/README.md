# InelasticBuckling — HEB 200, slenderness 50

**Status:** Analytical preflight tested; elastic LA/LBA prepared, but **not yet run with Code_Aster**. No finite-element results have been verified.

This case is intended to study an initially straight HEB 200 column with a
fiber-section beam, comparing the elastic reference with a smooth monotonic
steel law. Later steps will study straight and deflected loading paths,
load/unload fiber histories, Shanley's tangent-modulus bifurcation, the
reduced-modulus equilibrium condition, and MUMPS tangent inertia.

## Units and section

The unit system is **MN–m–s** (stresses in MN/m²). The tabulated HEB 200 section
properties are inherited from the archived `Columna1.comm` model, not
recomputed from its integration fibers:

| Quantity | Value |
| --- | ---: |
| Area `A` | 0.007808 m² |
| Second moment `Iy` | 0.00005696 m⁴ |
| Second moment `Iz` | 0.00002003 m⁴ |
| Torsional constant `Jx` | 0.0000005959 m⁴ |
| Young's modulus `E` | 200000 MN/m² |
| Poisson's ratio `nu` | 0.30 |
| Nominal/0.2%-offset reference stress | 250 MN/m² |

The **weak principal axis** is selected. The geometry is specified by its
effective slenderness, rather than by a fixed length:

$$
\begin{array}{rl}
\lambda&=\dfrac{KL}{r}=50\\[5pt]
r&=\sqrt{\dfrac{I_{\mathrm{weak}}}{A}}\\[5pt]
K&=1
\end{array}
$$

The corresponding physical pinned-pinned length is approximately **2.53245 m**.
The strong-axis slenderness is approximately **29.65**. The section's fiber
integrals and exact end restraints must be validated before FE conclusions.

## Material selection

`parameters.json` supports **two named material models**:

- **`elastic`:** linear elastic with `E=200000 MN/m²`, serving as the Euler reference.
- **`rounded_steel`:** **illustrative, not experimental**, Ramberg–Osgood-type
  monotonic total stress–strain curve, with reference stress `250 MN/m²`,
  offset plastic strain `0.002`, exponent `n=10`, and the same elastic `E`.
  The curve is a configurable mathematical test law, **not a fitted material
  certificate or a standard steel constitutive model**.

For the rounded law (positive compression magnitudes):

$$
\begin{array}{rl}
\varepsilon(\sigma)&=\dfrac{\sigma}{E}+\alpha\left(\dfrac{\sigma}{\sigma_{0.2}}\right)^n\\[8pt]
E_t(\sigma)&=\left[\dfrac{1}{E}+\dfrac{\alpha n}{\sigma_{0.2}}\left(\dfrac{\sigma}{\sigma_{0.2}}\right)^{n-1}\right]^{-1}
\end{array}
$$

In this model `sigma_0.2` denotes a **0.2%-offset stress**, not a point at
which plastic deformation begins abruptly. The resulting loading tangent
varies continuously, which makes this case useful for exploring Shanley's
first incremental bifurcation without the singular jump in `Et` associated
with ideal elastic-perfectly plastic material behavior.

### Code_Aster implementation concept — not yet tested

For the future fiber-beam `.comm` file:

- `elastic` will use `RELATION='ELAS'`.
- `rounded_steel` is intended to use `RELATION='VMIS_ISOT_TRAC'` with
  `DEFI_MATERIAU(ELAS=...,TRACTION=_F(SIGM=...))` and a
  `DEFI_FONCTION(NOM_PARA='EPSI',...)` traction curve.

Code_Aster's `TRACTION/SIGM` input represents **stress against total strain**;
its first point establishes the initial elastic limit. The generated
piecewise-linear traction candidate starts at `0.2*sigma_0.2` and adjusts the
plastic strain to zero there. The neglected Ramberg–Osgood plastic strain
below that point is approximately `2.048e-10` with the initial parameters.
This approximation, the piecewise-linear tangent, and compatibility with
`POU_D_EM` must be tested in Code_Aster before calling the implemented FE
curve equivalent to the analytical law.

The elastic law and the rounded-steel law differ under **unloading**: the
future elastoplastic law should unload with Young's modulus `E`, not with the
monotonic loading tangent `Et`. Simply using a nonlinear elastic law would
not reproduce Shanley's mechanism.

## Analytical checks

For a perfect pinned-pinned column with the chosen buckling axis:

$$
\begin{array}{rl}
P_{\mathrm{E}}&=\dfrac{\pi^2EI_{\mathrm{weak}}}{(KL)^2}\\[8pt]
\sigma_{\mathrm{E}}&=\dfrac{\pi^2E}{\lambda^2}\\[8pt]
P_{0.2}&=A\sigma_{0.2}
\end{array}
$$

The smoothly varying tangent-modulus reference satisfies the **implicit**
equation:

$$
\begin{array}{rl}
\sigma_t&=\dfrac{\pi^2E_t(\sigma_t)}{\lambda^2}\\[8pt]
P_t&=A\sigma_t
\end{array}
$$

This gives a **theoretical candidate for the first all-loading bifurcation**, not
a demonstrated physical path or critical load for the FE model. No
reduced-modulus value `Pr` is claimed until fiberwise loading/unloading and
the correct incremental equilibrium condition have been implemented.

## Elastic LA/LBA and analytical preflight

The first FE stage uses `POU_D_E`, following the LBA section of the
archived `Columna1.comm`. The multifiber `POU_D_EM` from the inelastic
part of that model will be implemented and checked separately.

The beam lies on global X; local Y is global Y. The pinned-pinned end
conditions are:

| End | Restrained DOFs | Free DOFs |
| --- | --- | --- |
| END_A (X=0) | DX, DY, DZ, DRX | DRY, DRZ |
| END_B (X=L) | DY, DZ | DX, DRX, DRY, DRZ |

A reference compression `FX=-1` MN acts at END_B. `MECA_STATIQUE`
provides the prebuckling axial stress. `RIGI_MECA`, `RIGI_GEOM` and
`CALC_MODES` then solve the elastic buckling eigenproblem:

$$
\begin{array}{rl}
\left[\mathbf{K}_{\mathrm{e}}+\mu\mathbf{K}_{\mathrm{g}}(P_{\mathrm{ref}})\right]\boldsymbol{\phi}&=\mathbf{0}\\[8pt]
P_{\mathrm{cr}}&=\mu P_{\mathrm{ref}}
\end{array}
$$

Here $\mu$ is the load multiplier and $\boldsymbol{\phi}$ is an
eigenvector of arbitrary normalization. The first critical load is
compared with the Euler reference using

$$
\delta_{\mathrm{E}}=100\,\frac{P_{\mathrm{cr},1}-P_{\mathrm{E}}}{P_{\mathrm{E}}}\quad[\%].
$$

Four nominal element sizes are specified in `parameters.json`.
Each mesh uses its own `results/lba/Mxx/` directory. Rerunning one
mesh replaces only its directory, not the others.

### Commands

```bash
# Analytical references (without Code_Aster)
python3 run.py --stage preflight --material all

# Prepare elastic M01 without invoking Code_Aster
python3 run.py --stage lba --material elastic --mesh-index 1 --prepare-only

# Elastic LA/LBA on all meshes (Code_Aster required)
python3 run.py --stage lba --material elastic

# One elastic mesh
python3 run.py --stage lba --material elastic --mesh-index 2

# Non-destructive figure generation
python3 run.py --stage figures --material all

# Preflight + elastic LBA + figures
python3 run.py --stage all --material all
```

| Stage | Purpose | Runs Code_Aster? |
| --- | --- | --- |
| `preflight` | Euler and smooth-steel analytical references | No |
| `lba` | Elastic LA/LBA, one or all meshes | Unless `--prepare-only` |
| `figures` | Read existing CSV/JSON and regenerate SVGs | No |
| `all` | Execute all implemented stages | Yes |

As in Verification, omitting `--mesh-index` selects all meshes.
`--prepare-only` is restricted to `lba`, and `--aster CMD` selects a
solver launcher (default `run_aster`). The `lba` and `all` stages
accept `--material elastic` or `--material all`. For `lba`, either
selection runs **only elastic FE**. For `all`, the latter also generates
the rounded-steel **analytical** reference, not an inelastic FE solve.
For rounded steel alone, use `--stage preflight`.

Generated outputs are under ignored `results/`. For each LBA mesh,
`column.mail`, `case.json`, `mesh.json`, the copied `.comm` and
`.export` are prepared; after a successful Code_Aster solve, the
`Column_LBA_modes.csv`, MED and solver logs become available.
A numerical convergence table excludes runs with a different
configuration signature.

**Validation boundary:** standalone Python preflight and mesh
preparation have been tested, but the new `.comm` has **not**
been executed in Code_Aster yet. No numerical buckling value or
mesh-convergence verification is claimed.

## Elastic multifiber beam verification (new development stage)

The existing `lba` stage remains a **POU_D_E** beam problem. This new,
independent `fiber` stage uses **POU_D_EM**, with the same pinned-pinned
supports, section dimensions, $L/r_{\mathrm{weak}}=50$, and beam meshes.
The elastic fibers are assigned through `DEFI_GEOM_FIBRE`,
`DEFI_COMPOR(MULTIFIBRE=... RELATION='ELAS')`, and
`STAT_NON_LINE(COMPORTEMENT=... RELATION='MULTIFIBRE',
DEFORMATION='GROT_GDEP')`.

### Reconstructed HEB 200 section

The point-fiber quadrature is a direct, dependency-free transcription of
the archived `Columna1.comm` formulation: two flanges, a web and four
interior circular fillets. Quadrature uses two Gauss points in each
rectangular direction and four longitudinal Gauss points in every
fillet band. The initial settings produce **624 integration fibers**.
All geometrical dimensions and quadrature subdivisions are explicitly
parameterized in `fiber_section` within `parameters.json`.

For $k=1,\ldots,n_f$, fiber coordinates are $(y_k,z_k)$ and the
associated positive area weight is $A_k$. The integrated properties are

$$
\begin{array}{rl}
A_f&=\displaystyle\sum_{k=1}^{n_f}A_k\\[8pt]
I_{y,f}&=\displaystyle\sum_{k=1}^{n_f}A_kz_k^2\\[8pt]
I_{z,f}&=\displaystyle\sum_{k=1}^{n_f}A_ky_k^2\\[8pt]
S_y&=\displaystyle\sum_{k=1}^{n_f}A_ky_k\\[8pt]
S_z&=\displaystyle\sum_{k=1}^{n_f}A_kz_k
\end{array}
$$

The preflight checks the relative differences from the independent
tabulated values, and checks that $S_y$ and $S_z$ vanish. The current
pure-Python check reproduces:

| Property | Integrated | Difference from tabulated |
| --- | ---: | ---: |
| Number of fibers | 624 | — |
| Area, $A_f$ | 0.007808029814 m² | +0.000382 % |
| $I_{y,f}$ | 0.00005696107869 m⁴ | +0.001894 % |
| $I_{z,f}$ | 0.00002003364025 m⁴ | +0.018174 % |

The Gauss weights and locations are exported to
`results/fiber/Mxx/section_fibers.csv`, suitable for inspection
and future visualization of the section in ParaView.

### Three independent small-load elastic tests

The test beam retains the original boundary conditions
(`DX=DY=DZ=DRX=0` at END_A, `DY=DZ=0` at END_B).
Each test has its own `STAT_NON_LINE` solution and an explicit
analytical reference using the **integrated** fiber properties.
The tests use small forces and moments, so the finite-rotation
response should approach the following linear-elastic limits:

$$
\begin{array}{rl}
|u_x(L)|&=\dfrac{P_{\mathrm a}L}{EA_f}\\[9pt]
|\theta_y(L)|&=\dfrac{M_yL}{3EI_{y,f}}\\[9pt]
|\theta_z(L)|&=\dfrac{M_zL}{3EI_{z,f}}
\end{array}
$$

The two bending expressions apply to a simply-supported beam under
a **single applied end couple at END_B**, not uniform curvature
or four-point bending. They are therefore not equivalent to $ML/(EI)$.

The initial verification loads are
$P_{\mathrm a}=0.01\,\mathrm{MN}$ and
$M_y=M_z=0.001\,\mathrm{MN\,m}$.
The three runs are named `axial`, `bending_y`, and `bending_z`.
The reference values for $L/r=50$ are approximately:

| Test | Measured END_B component | Absolute reference |
| --- | --- | ---: |
| Axial compression | `DX` | $1.621695\times10^{-5}\,\mathrm m$ |
| Bending about Y | `DRY` | $7.409879\times10^{-5}\,\mathrm{rad}$ |
| Bending about Z | `DRZ` | $2.106830\times10^{-4}\,\mathrm{rad}$ |

### Verification-style commands

To prepare the three elastic test inputs without invoking Code_Aster:

```bash
python3 run.py --stage fiber --material elastic --mesh-index 1 --prepare-only
```

To run all three M01 elastic test cases:

```bash
python3 run.py --stage fiber --material elastic --mesh-index 1
```

Omitting `--mesh-index` selects all four configured beam meshes.
The standard `--aster CMD` launcher override also works.
The `fiber` stage currently supports **only elastic** material;
requesting another material gives an explicit error rather than
silently substituting elastic properties.

The three cases write independent results into
`results/fiber/Mxx/{axial,bending_y,bending_z}/`.
The numerical `validation.csv` is assembled only after all three
solver runs finish successfully. Each solver run is expected to write
a `Column_Fiber_Elastic.med` file containing displacements and
integration-point stresses. Existing `lba` runs, their outputs,
and the current `--stage all` workflow remain unchanged.

**Validation status:** the pure-Python fiber integration and
input preparation have been checked on all four meshes.
**Code_Aster 18.1.8 has not yet been run on the new POU_D_EM test.**
The nonlinear solver instructions, output field availability, and
reported numerical errors still require testing in the target
environment. In particular, this stage does not yet verify a
geometrically nonlinear buckling trajectory, and it does not
add any constitutive plasticity.

Future work can keep the same geometry and swap the fiber
constitutive relation in `DEFI_COMPOR` for a selected
elastoplastic law after validating elastic performance.

---

## Planned FE implementation

1. Execute the prepared elastic `POU_D_E` LBA and check the first critical
   load, mode orientation and mesh convergence.
2. Validate the newly prepared elastic `POU_D_EM` axial and bending cases
   against the explicit fiber-section references.
3. Verify one-fiber and cross-section stress–strain response, unloading and
   positive hardening under uniaxial compression.
4. Follow straight compressed states, lateral perturbations and deflected paths
   with explicit loading history and restraint definitions.
5. Compare the location of first bifurcation with theoretical `Pt`, then explore
   the separate reduced-modulus condition `Pr` and state stability.
6. Reuse the documented symmetric MUMPS pivot-inertia method of
   `CodeAster-Verification/Shells/C03_Sabir_Lock_Wardle`, after validating
   constraints and the factorization state at which inertia is recorded.

This example remains in development until the FE analyses have been
executed and their results reviewed.
