# Rectangular plates under prescribed edge forces

One editable [parameters.json](parameters.json) describes the plate, its supports,
reference stresses and material. The labels VN1–VN3 below identify classroom examples.
The solver uses the physical parameters for every calculation and directory name.

**Verification status.** The numbers below are theoretical targets. A Code_Aster
run and a review of the computed modes and convergence are still required.
The reference environment is described in [INSTALLATION.md](../../INSTALLATION.md).

## First run

From the repository root, activate the solver environment and select the first
mesh. For VN1, check `boundary_conditions.y_max` in `parameters.json`.
With the other three edges simply supported, `F` selects the free edge
(SSSF, LPF ≈ 4.163) and `S` selects four simple supports (SSSS, LPF ≈ 24.93).

```bash
micromamba activate aster-mpi
cd Plates/RectangularPlates
python3 run.py --stage lba --mesh-index 1 --prepare-only
python3 run.py --stage lba --mesh-index 1
python3 run.py --stage imperfection --mesh-index 1
python3 run.py --stage riks --mesh-index 1
python3 run.py --stage figures --analysis riks --mesh-index 1
```

Remove `--mesh-index 1` to run the selected stage on every configured mesh.
For a mesh study, first run the desired stages in the same order, then compare
the available meshes for the current inputs.

```bash
python3 run.py --stage lba
python3 run.py --stage convergence --analysis lba
python3 run.py --stage imperfection
python3 run.py --stage riks
python3 run.py --stage convergence --analysis riks
```

The postprocessing stages `figures` and `convergence` work offline.
Use `--analysis lba` for the signed modal spectrum and first positive load
factor or `--analysis riks` for nonlinear trajectories. Missing mesh folders are
skipped in batch plots. A stale folder requires a new analysis.

## Reproduce the examples

Use MN, m and s. Stresses in MN/m² are numerically equal to MPa.
Keep $b=0.254$ m, $h=0.00254$ m, $E=68948$ MPa and $\nu=0.30$.
Set `geometry.a_m`, `boundary_conditions.y_max` and the three components of
`reference_loading` as shown below. Set the other three edges to `S`.
For VN2, $R=\sigma_{y,\mathrm{ref}}/\sigma_{x,\mathrm{ref}}$. Enter the three
reference stresses in the order `sigma_x_MPa`, `sigma_y_MPa`, `tau_xy_MPa`.

```math
\sigma_E=\frac{\pi^2 E}{12(1-\nu^2)}\left(\frac{h}{b}\right)^2
\simeq 6.232\ \mathrm{MPa}
```

| Example | `a_m` | `y_max` | Reference stresses (MPa) | Thin-plate target | Expression | Critical stress (MPa) |
| --- | ---: | :---: | --- | --- | --- | ---: |
| VN1 SSSS | 0.508 | S | `(-1, 0, 0)` | $(2,1)$, $k=4$ | $\sigma_{x,\mathrm{cr}}=-k\sigma_E$ | -24.93 |
| VN1 SSSF | 0.508 | F | `(-1, 0, 0)` | $m=1$, $k\simeq0.6681$ | $\sigma_{x,\mathrm{cr}}=-k\sigma_E$ | -4.163 |
| VN2 $R=1$ | 0.254 | S | `(-1, -1, 0)` | $(1,1)$, $k=2$ | $\sigma_{x,\mathrm{cr}}=-k\sigma_E$ | -12.46 |
| VN2 $R=0$ | 0.254 | S | `(-1, 0, 0)` | $(1,1)$, $k=4$ | $\sigma_{x,\mathrm{cr}}=-k\sigma_E$ | -24.93 |
| VN2 $R=-3/7$ | 0.254 | S | `(-1, 0.4286, 0)` | $(1,1)$ and $(2,1)$, $k=7$ | $\sigma_{x,\mathrm{cr}}=-k\sigma_E$ | -43.62 |
| VN2 $R=-1$ | 0.254 | S | `(-1, 1, 0)` | $(2,1)$, $k=25/3$ | $\sigma_{x,\mathrm{cr}}=-k\sigma_E$ | -51.93 |
| VN3 positive shear | 0.254 | S | `(0, 0, 1)` | $k_s\simeq9.325$ | $\tau_{xy,\mathrm{cr}}=+k_s\sigma_E$ | +58.11 |
| VN3 negative shear | 0.254 | S | `(0, 0, -1)` | $k_s\simeq9.325$ | $\tau_{xy,\mathrm{cr}}=-k_s\sigma_E$ | -58.11 |

<details>
<summary>VN2 mode crossing · Full precision for the JSON input</summary>

The table rounds $3/7$ to 0.4286. Use this `reference_loading` object
for the mode crossing at $R=-3/7$. Entering 0.4286 changes the load ratio slightly
and leaves `reference_LPF` blank in the convergence CSV.

```json
{
  "sigma_x_MPa": -1.0,
  "sigma_y_MPa": 0.42857142857142855,
  "tau_xy_MPa": 0.0
}
```

</details>

For VN2, $\sigma_{y,\mathrm{cr}}=R\,\sigma_{x,\mathrm{cr}}$. The
[full LBA table](#theoretical-lba-results) gives all three signed stress
components, the load factor and the critical forces.

### Reference stresses and edge loading

Enter the **reference stress state once** in global axes. Compression is
negative. For example, both VN1 cases use the same `reference_loading` object.

```json
{
  "sigma_x_MPa": -1.0,
  "sigma_y_MPa": 0.0,
  "tau_xy_MPa": 0.0
}
```

LA/LBA and Riks use the same reference line forces. For each edge with
outward unit normal $\mathbf n$, the command files multiply the stress
tensor by the original thickness $h$ and project it onto $\mathbf n$.

```math
\mathbf t_{\mathrm{ref}}
=\mathbf N_{\mathrm{ref}}\mathbf n
=h\begin{bmatrix}
\sigma_{x,\mathrm{ref}} & \tau_{xy,\mathrm{ref}}\\
\tau_{xy,\mathrm{ref}} & \sigma_{y,\mathrm{ref}}
\end{bmatrix}\mathbf n
```

With $N_x=h\sigma_{x,\mathrm{ref}}$, $N_y=h\sigma_{y,\mathrm{ref}}$ and
$T=h\tau_{xy,\mathrm{ref}}$, `FORCE_ARETE` uses the following components
in MN/m. The last two columns show the VN1 example at $\lambda=1$.

| Edge | $\mathbf n$ | FX | FY | VN1 FX (MN/m) | VN1 FY (MN/m) |
| --- | --- | ---: | ---: | ---: | ---: |
| `x_min` ($x=0$) | $(-1,0)$ | $-N_x$ | $-T$ | +0.00254 | 0 |
| `x_max` ($x=a$) | $(1,0)$ | $N_x$ | $T$ | -0.00254 | 0 |
| `y_min` ($y=0$) | $(0,-1)$ | $-T$ | $-N_y$ | 0 | 0 |
| `y_max` ($y=b$) | $(0,1)$ | $T$ | $N_y$ | 0 | 0 |

**Each opposite edge receives the full magnitude.** In VN1 the two forces
point inward and balance each other. Each has magnitude
$0.00254\times0.254=0.00064516$ MN (0.64516 kN). Do not divide the input
stress by two. In VN3, pure shear requires tangential forces on all four edges.

The loads keep their global directions during deformation. At load factor
$\lambda$, multiply all three reference stresses by $\lambda$ to obtain the
nominal stresses. Doubling all reference components halves the LBA factors
for the same physical modes.

**LA check.** Before interpreting the modes, compare the three interior
membrane stresses with the JSON values. The in-plane restraints at A and B
remove rigid motions and should carry negligible in-plane reactions.

### Theoretical LBA results

Compare the row with `positive_mode = 1` in `Plate_LBA_modes.csv` with the
table below. LPF denotes the dimensionless `load_factor`. For these unit
reference loads, its numerical value equals the critical magnitude in MPa
of $\sigma_x$ for VN1 and VN2 or $\tau_{xy}$ for VN3.

```math
k=\frac{\lvert\sigma_{x,\mathrm{cr}}\rvert}{\sigma_E}
\qquad
k_s=\frac{\lvert\tau_{xy,\mathrm{cr}}\rvert}{\sigma_E}
```

| Example | $k$ or $k_s$ | LPF | $\sigma_x$ (MPa) | $\sigma_y$ (MPa) | $\tau_{xy}$ (MPa) | `Ncr_MN_m` | `Pcr_MN` |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| VN1 SSSS | 4.000 | 24.93 | -24.93 | 0 | 0 | 0.06331 | 0.01608 |
| VN1 SSSF | 0.6681 | 4.163 | -4.163 | 0 | 0 | 0.01057 | 0.002686 |
| VN2 $R=1$ | 2.000 | 12.46 | -12.46 | -12.46 | 0 | 0.03166 | 0.008041 |
| VN2 $R=0$ | 4.000 | 24.93 | -24.93 | 0 | 0 | 0.06331 | 0.01608 |
| VN2 $R=-3/7$ | 7.000 | 43.62 | -43.62 | +18.69 | 0 | 0.1108 | 0.02814 |
| VN2 $R=-1$ | 8.333 | 51.93 | -51.93 | +51.93 | 0 | 0.1319 | 0.03350 |
| VN3 positive shear | 9.325 | 58.11 | 0 | 0 | +58.11 | 0.1476 | 0.03749 |
| VN3 negative shear | 9.325 | 58.11 | 0 | 0 | -58.11 | 0.1476 | 0.03749 |

The stresses retain their signs. `Ncr_MN_m` is the critical line load
magnitude in MN/m. `Pcr_MN` is its integral over **one** loaded edge in MN.
The modal CSV reports both for each mode and the convergence CSV reports
them for the first positive mode.

| Loading | $N_{\mathrm{cr}}$ | $P_{\mathrm{cr}}$ |
| --- | --- | --- |
| VN1, VN2 including biaxial loading | $h\lvert\sigma_{x,\mathrm{cr}}\rvert$ | $bN_{\mathrm{cr}}$ |
| VN3, shear on the edge at $x=a$ | $h\lvert\tau_{xy,\mathrm{cr}}\rvert$ | $bN_{\mathrm{cr}}$ |
| Pure $y$ loading | $h\lvert\sigma_{y,\mathrm{cr}}\rvert$ | $aN_{\mathrm{cr}}$ |

For other combinations use the first nonzero reference component in the
order $\sigma_x$, $\tau_{xy}$, $\sigma_y$. The reference function leaves
theoretical values blank for unsupported cases.

### Mode shapes and interpretation

Inspect the modes in MED. For four simple supports, $(m,n)$ counts the
half-waves along $x$ and $y$, respectively, for the normal loading cases.

| Example | Expected first positive mode |
| --- | --- |
| VN1 SSSS | $(2,1)$ |
| VN1 SSSF | One longitudinal half-wave with peak deflection on the free edge |
| VN2 $R=1$ and $R=0$ | $(1,1)$ |
| VN2 $R=-3/7$ | Double eigenvalue with modes $(1,1)$ and $(2,1)$ |
| VN2 $R=-1$ | $(2,1)$ with $k=25/3$ |
| VN3 | Reversing the shear reflects the mode and preserves the critical magnitude |

At the VN2 crossing, the numerical eigenvalues may differ slightly. Compare
the first two modes together since the solver can return any independent
linear combinations of the two theoretical modes.

For VN3 the convergence comparison uses $k_s=9.325$ from the $16\times16$
Ritz series. These counts refer to series terms, independently of the
finite element mesh. The two-term Ritz approximation gives 11.10 and the
engineering formula gives 9.34. Small differences from classical thin-plate
values can persist after mesh refinement with `COQUE_3D`.

## Mechanical model

The mid-surface occupies $0\leq x\leq a$, $0\leq y\leq b$ with normal +Z.
[generate_mesh.py](generate_mesh.py) writes a structured ASTER mesh of
`COQUE_3D` QUAD9 cells with SEG3 edges. The short side uses 4, 8, 16, 32 or 64
elements. The long side count is rounded to a multiple of four for approximately
square cells. Each QUAD9 centre has rotations only.

The independent bending conditions are ordered `x_min, x_max, y_min, y_max`.

| Edge | S, hard simple support | C, clamped in bending | F, free in bending |
| --- | --- | --- | --- |
| Vertical | DZ, DRX fixed | DZ, DRX, DRY fixed | Free |
| Horizontal | DZ, DRY fixed | DZ, DRX, DRY fixed | Free |

DRZ remains free. Each constrained component occurs once at a corner.
In-plane rigid motions are removed by fixing DX and DY at A (0,0) and DY at
B (a,0). D is the corner (0,b). No edge is forced to stay straight in plane.

The edge-stress and effective-width study for prescribed shortening belongs
to VN4.

## What each stage does

1. [Plate_LA_LBA.comm](Plate_LA_LBA.comm) solves the elastic reference state,
   writes the interior stress and reaction checks, then assembles the elastic
   and geometric stiffness matrices. The modal CSV retains every returned sign,
   MED order and positive rank. Check the first **positive** factor and the
   transverse shape on successive meshes.
2. [Plate_Imperfection.comm](Plate_Imperfection.comm) reads the selected
   positive modes, normalizes each transverse field by its own maximum absolute
   ordinate and adds signed multiples of $h$. The combined field is left at
   that amplitude. The signs refer to the stored eigenvectors. The initial
   shape changes only Z. The rotation-only centre uses eight-node interpolation.
3. [Plate_Riks.comm](Plate_Riks.comm) follows the perfect or imperfect plate
   with `GROT_GDEP` and `LONG_ARC`. Set every `amplitude_over_h` to zero for
   a perfect run and skip stage 2. For a perfect model the solver can remain
   on the flat branch past bifurcation. Use decreasing imperfections to study
   the emerging branch. No automatic branch switch is performed.

| riks.material_model | Perfect | Imperfect | Code_Aster law |
| --- | --- | --- | --- |
| ELASTIC | GNA | GNIA | ELAS |
| BILINEAR | GMNA | GMNIA | VMIS_ISOT_LINE |
| SMOOTH | GMNA | GMNIA | VMIS_ISOT_PUIS |

Set the elastic constants and plastic law together for the material under study.
For a steel example change E to 200000 MPa and use the supplied 250 MPa yield
or proof stress. The smooth model uses the proportional limit as first yield.
Check sensitivity to `coque_ncou` when plastic zones develop through thickness.

The initial arc settings are trial values. AUTO adapts the step. FIXED uses a
uniform nominal step with failure subdivisions. The norm uses DX, DY and DZ
at every node with translations (`TRANSL`), including midside nodes and
excluding rotation-only QUAD9 centres. M03 (32 by 16) uses 1,633 nodes.
Arc length now depends on mesh density. A given arc length can reach
different physical deflections on successive meshes.
Compare curves at common **physical** displacements and check step sensitivity.

In AUTO, Code_Aster can finish normally at `max_steps` before reaching
`total_arc_length_m`. The launcher reports the number of increments and
the arc length reached. After the usual output checks, it saves the
trajectory in the regular mesh folder for reuse, plots and mesh comparisons.
For example, 50 converged increments give 51 CSV rows including the initial
state. To calculate a longer path, increase `max_steps` and rerun Riks.

The modal and trajectory CSVs report signed nominal stresses in
`sigma_x_MPa`, `sigma_y_MPa` and `tau_xy_MPa`. The nonlinear values describe
the applied load on the original section. Use MED to inspect local stress
redistribution. The LBA convergence CSV gives the three stresses at the first
positive mode. `difference_pct` compares its LPF with the theoretical reference.
`change_pct` compares the current result with the preceding mesh. For Riks
this mesh comparison uses the highest recorded LPF. The Riks summary reports
the stresses at that increment and at the last increment separately.

The trajectory CSV records the load factor, arc increment and accumulated
arc length in metres. The centre and quarter-point
ordinates include the initial imperfection. Use the quarter point
$(a/4,b/2)$ for mode (2,1) because the centre lies on its nodal line.
The CSV also reports the maximum absolute total ordinate divided by thickness
and peak accumulated equivalent plastic strain at integration points.
MED includes displacement and bottom, middle and top stress fields.

With SYM, [pivot_tracking.py](pivot_tracking.py) reads the French MUMPS messages
and matches the last successful factorization to each archived step. It subtracts
the double-Lagrange baseline. Open circles bracket changes in the number of
negative directions. These intervals require refinement before interpreting a
critical point. NONSYM omits inertia diagnostics. A maximum recorded load may
simply be the last point. The convergence CSV also flags the first archived
equivalent plastic strain above 1e-10.

### Normalized Riks load

Run LBA for the same plate, load pattern and mesh before Riks, including
perfect GNA and GMNA cases. The reference is the elastic `load_factor`
from the row with `positive_mode = 1` in that mesh's verified
`Plate_LBA_modes.csv`. It stays the same for any combination of initial
imperfection modes and for elastoplastic Riks analyses.

| Trajectory column | Meaning |
| --- | --- |
| `LPF` | Signed load factor $\lambda$ at the archived state |
| `LPF_cr` | First positive elastic LBA factor $\lambda_{\mathrm{cr},1}$ |
| `LPF_over_LPF_cr` | Normalized load $\lambda/\lambda_{\mathrm{cr},1}$ |

The ratio applies to compression, shear and combined proportional loading.
The dashed horizontal line at one marks the elastic bifurcation load of
the perfect plate. The imperfect trajectory can cross this line without
a change of stability. Pivot markers use the same normalized ordinate.

The launcher records the mesh reference in `case.json`. The Riks command
writes the normalized values directly to `Plate_Riks_trajectory.csv` at every
archived state, including the initial state and any unloading.

The convergence plot uses each mesh's own reference. The summary CSV
includes `LPF_cr`, `max_recorded_LPF_over_LPF_cr` and `last_LPF_over_LPF_cr`.
`change_pct` still compares the original peak factors between meshes.

### Riks plot abscissas

All displacement axes in individual and mesh comparison plots use the
original thickness $t$ (`geometry.thickness_m`, called $h$ in the solver
and in CSV suffixes). The columns with $a$ and $b$ as denominators remain
available for strain and distortion comparisons.

| Horizontal axis | CSV column | Definition |
| --- | --- | --- |
| Longitudinal shortening at AB | `shortening_AB_over_h` | $-u_B/t$ |
| Mean longitudinal shortening | `mean_shortening_x_over_h` | $\overline{\Delta a}/t$ |
| Transverse shortening at AD | `shortening_AD_over_h` | $-v_D/t$ |
| Corner displacement in pure shear | `ux_D_over_h` | $u_D/t$ |
| Maximum total deflection | `max_abs_w_over_h` | $\max\lvert w\rvert/t$ |

The first panel uses the two longitudinal curves when $\sigma_{x,\mathrm{ref}}$
is nonzero, transverse shortening for pure $y$ loading and corner displacement
for pure shear. The second panel always shows the maximum total deflection.

### Longitudinal shortening in Riks

`Plate_Riks_trajectory.csv` records both measures at every archived state.
Let $u(x,y)$ denote the displacement in the global $x$ direction at the
original coordinates $(x,y)$. Shortening is positive in compression.

| CSV column | Definition | Unit |
| --- | --- | --- |
| `shortening_AB_over_a` | $(u_A-u_B)/a=-u_B/a$ along the edge $y=0$ | dimensionless |
| `mean_shortening_x_m` | Mean approach of the two edges $x=0$ and $x=a$ | m |
| `mean_shortening_x_over_a` | Mean approach divided by the original length $a$ | dimensionless |

The support at A fixes $u_A=0$. Other points on the left edge can move.
The mean therefore uses displacements from **both** edges.

```math
\begin{array}{rl}
\overline{\Delta a}&=\dfrac{1}{b}\displaystyle\int_0^b [u(0,y)-u(a,y)]\,dy\\[6pt]
\overline{\Delta a}/a&=\dfrac{1}{ab}\displaystyle\int_0^b [u(0,y)-u(a,y)]\,dy
\end{array}
```

On each edge, sort the nodes by the original $y$ coordinate. Each of the
$n_y$ equal SEG3 elements has length $b/n_y$. Its end, middle and end
displacements contribute to the edge mean with weights $(1,4,1)/(6n_y)$.
This integrates the quadratic interpolation exactly. A shared end node
contributes to both adjacent elements.

For uniform approach the two ratios coincide. In postbuckling the edges
can curve in plane, so the corner measurement can differ from the mean.
For VN1, the uniform compressive line load has magnitude $P/b$ on each
loaded edge. Its virtual work is $P\,\delta\overline{\Delta a}$, where
$P$ is the compressive force on one edge. This explains why the mean
is useful for the load–shortening curve.

For nonzero reference $\sigma_x$, individual and mesh comparison plots
overlay the AB ratio (solid) and the mean ratio (dashed). Pivot markers
follow the AB curve in individual plots. The transverse
corner measurement `shortening_AD_over_b` remains $-v_D/b$.
These measurements are postprocessing only. They do not constrain the
edges or enter the arc-length equation.

## Result folders and replacement

The folder name uses dimensions in mm and reference stresses in MPa. For VN2
under uniaxial compression the layout is

```text
results/254x254x2.54_SSSS/Sx-1_Sy0_Txy0_MPa/E68948_nu0.3/
    LA_LBA/M01_4x4/
    IMP/M1_h0.01/M01_4x4/
    GNA/M01_4x4/
    GNIA/M1_h0.01/M01_4x4/
    GMNA/BILINEAR_fy250_Et2000/M01_4x4/
    GMNIA/BILINEAR_fy250_Et2000/M1_h0.01/M01_4x4/
```

Each branch keeps its own `figures/` and `convergence/` beside the mesh folders.
M1_h0.01 means positive mode 1 with signed amplitude 0.01 times the thickness.
The analysis folder also records the selected plastic parameters.

- A matching completed calculation prints `REUSED`. Input checks cover the
  mesh, active case data and solver command file. The launcher checks the
  recorded input files and MED, CSV and imperfection outputs by SHA-256.
- Changing only solver resources leaves existing results reusable. Use
  `--force` to repeat a stage, for example after a solver upgrade.
- A changed Riks step or tolerance recalculates that stage in the same target.
  Changing geometry, load, support, mesh dimensions, elastic constants, plastic
  law or active modal amplitudes selects a separate path where applicable.
- Upstream files must match. After regenerating LBA, repeat the imperfection
  stage if the modal MED changed. A stale prerequisite stops the dependent
  stage without replacing its old output.
- `--prepare-only` writes a sibling folder ending in `_inputs`. A real run uses
  a temporary sibling. Only after solver success and output checks does the
  launcher replace the old target and remove the temporary backup. Keep a copy
  before comparing two step settings in the same target. Failed runs retain a
  separate `failed.*` directory with diagnostics.
- Run the requested plotting stage again after changing a calculation.
  All generated files are local to `results/` and ignored by Git.
