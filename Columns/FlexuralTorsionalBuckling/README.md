# Flexural-torsional buckling of a channel column (Brush)

A teaching example for **LA/LBA and geometrically nonlinear elastic or elastoplastic analysis** in Code_Aster. The geometry and
loading follow the channel column example in Brush and Almroth, *Buckling of
Bars, Plates, and Shells*, Section 2.3, pp. 49-51, Fig. 2.20.

The code **does not** calculate torsion/warping section properties or solve
Brush's analytical characteristic equation. The analytical results reported by Brush are recorded below for comparison with the numerical model.

See [RIKS.md](RIKS.md) for the nonlinear formulation, modal combinations,
material laws and arc-length tracking, and [INSTALLATION.md](../../INSTALLATION.md)
for the reference software environment.

## Units and input

**MN, m, s** throughout. Edit only `parameters.json` to change the model.

The initial parameters convert the data printed in Brush to metric units:

| Quantity | Initial value | Meaning |
| --- | ---: | --- |
| `length_m` | 3.048 | 120 in |
| `flange_width_m` | 0.1016 | Brush's `a = 4 in` |
| `web_half_height_m` | 0.1016 | Channel total midline height `2a` |
| `flange_thickness_m` | 0.00508 | Brush's `h = 0.20 in` |
| `web_thickness_m` | 0.00508 | Brush's `h = 0.20 in` |
| `E_MN_m2` | 199947.9615 | 29 x 10^6 psi |
| `nu` | 0.2946428571 | Consistent with Brush's `G = 11.2 x 10^6 psi` |

The reference axial compression is `1 MN`. The current mesh target sizes are 0.025 m and 0.0125 m, with 12 requested
LBA modes. Solver resources are defined in `parameters.json`.
The default nonlinear material law is `ELASTIC`, and the initial modal
imperfection is mode 1 with signed amplitude 0.0001 L (ID `I01`).

## Geometry and mesh

- Longitudinal axis: **X**.
- Web midsurface: `Y=0`, `-a <= Z <= a`.
- Top and bottom flange midsurfaces: `Z=+a` and `Z=-a`, `0 <= Y <= b`.
- Three connected longitudinal `COQUE_3D / QUAD9` surfaces share nodes.
- Two transverse **deformable end plates** span `0 <= Y <= b`, `-a <= Z <= a`.
  In LA/LBA they are elastic. Their initial thickness is `0.5 * web_thickness_m`, as in the existing
  column example. They are **not** rigid diaphragms.

For this thin-wall midsurface idealization, the centroid is

```math
A=2bt_f+2at_w,\qquad Y_C=\frac{b^2t_f}{A},\qquad Z_C=0.
```

The mesh generator automatically creates *real QUAD9 corner nodes* at
`REF_A=(0,Yc,0)` and `REF_B=(L,Yc,0)` for every configured mesh size.
It also creates three midspan stress-monitoring nodes. Every element edge
is no longer than the requested target size; `mesh.json` records actual
subdivisions, centroid and element sizes.

The profile is an **idealized sharp-corner, thin-wall section**; no fillets
or thickness overlap corrections are modeled.

## Supports and axial loading

| Node group | Location | Prescribed degrees of freedom |
| --- | --- | --- |
| `REF_A` | Centroid at `X=0` | `DX=DY=DZ=0` |
| `REF_B` | Centroid at `X=L` | `DY=DZ=0` |
| `TWIST_A` | Web midsurface at `X=0`, `Y=Z=0` | `DRX=0` |
| `TWIST_B` | Web midsurface at `X=L`, `Y=Z=0` | `DRX=0` |

**Why are the torsional constraints applied on the web?** The centroid nodes
belong only to the transverse end plates (normal to the X axis). At those
nodes `DRX` is a drilling rotation, whose stiffness is numerically stabilized
in `COQUE_3D`. The web nodes provide a physical in-plane rotation about X.
This preserves the intended pinned torsional conditions without tying axial
warping displacements or modifying the end-plate thickness.

All other degrees of freedom remain free. No rigid kinematic ties are
introduced along the cross sections.

The reference compression is distributed as edge forces on **both ends**
of the three *longitudinal* plates:

```math
q_{\mathrm{flange}}=\frac{P_{\mathrm{ref}}t_f}{A},\qquad
q_{\mathrm{web}}=\frac{P_{\mathrm{ref}}t_w}{A}.
```

The line-load intensities are in MN/m.

The resultants are `+P_ref` on end A and `-P_ref` on end B. Their line
of action passes through the cross-section centroid. End plates receive
no direct edge forces.

## LA, LBA and stress check

`Column_LA_LBA.comm` performs:

1. **LA:** elastic axial compression with `MECA_STATIQUE`.
2. **Stress check:** extracts the global axial stress `SIXX` from the
   *mid-surface layer* of each longitudinal plate at three midspan
   points, and compares it with the nominal compression `-P_ref/A`.
3. **LBA:** constructs `RIGI_GEOM` from the LA integration-point stress
   state and solves the elastic buckling eigenproblem with `CALC_MODES`.

The stress probes check the expected uniform axial compression **away from
the end plates**. Differences are reported in percent; they are not
silently accepted or used to modify the model. Check `LA_MOY_SIGM` in the
MED output as well. Local disturbances at the supports and possible
local plate-buckling modes are distinct from global flexural-torsional
buckling.

### Run

From `Columns/FlexuralTorsionalBuckling`:

```bash
# Prepare mesh M01 and Code_Aster input files; do not start the solver.
python3 run.py --stage lba --mesh-index 1 --prepare-only

# Run mesh M01.
python3 run.py --stage lba --mesh-index 1

# Run all configured mesh sizes.
python3 run.py --stage lba
```

Results are kept in `results/lba/Mxx/`:

| File | Content |
| --- | --- |
| `shell.mail`, `mesh.json` | Mesh and its geometry/subdivisions |
| `case.json`, `Column_LA_LBA.export` | Exact solver inputs |
| `Column_LA.med` | LA displacement and shell stress fields |
| `Column_LA_stress.csv` | Nominal and measured midspan `SIXX` (MN/m²) |
| `Column_LBA.med` | Buckling mode shapes |
| `Column_LBA_modes.csv` | Positive load factors and critical loads (MN) |
| `Column_LA_LBA.log`, `Column_LA_LBA.mess` | Solver diagnostics |

A successful *input preparation* replaces the previous prepared inputs
for the same mesh. A failed preparation preserves the previous folder.

## Nonlinear analysis

The nonlinear stage uses the same channel mesh, end loads and supports.
Select the material law and modal imperfection in `parameters.json`.
See [RIKS.md](RIKS.md) for material calibration, continuation, modal
normalization, tangent inertia and plots.

```bash
python3 run.py --stage lba --mesh-index 1
# Required only for a nonzero modal combination:
python3 run.py --stage imperfection --mesh-index 1
python3 run.py --stage riks --mesh-index 1
python3 run.py --stage figures --mesh-index 1
```

An empty modal list or all zero amplitudes gives the perfect geometry.
All nonzero coefficients are signed and normalized independently by L.
The explicit `imperfection.id` in the JSON (for example `I01`) and
the active modal amplitudes define a readable result folder, such as
`I01_M1_0001` for mode 1 with an amplitude of 0.0001 L.
Perfect geometry always uses `P00`, irrespective of the configured ID.
The same named combination and material overwrite their previous run
after input preparation succeeds. See RIKS.md for naming examples.
Old `imp_<hash>` and `perfect` folders are left untouched and excluded
from the new plotting workflow; regenerate the imperfection and Riks
runs to use the new names. Existing compatible LA/LBA results are reusable. Copy results before changing solver or material
parameters within the same case. Use `--prepare-only` to inspect
solver inputs without running Code_Aster.

| File | Purpose |
| --- | --- |
| `generate_mesh.py` | Channel mesh, supports, monitoring nodes and pilot group |
| `Column_LA_LBA.comm` | Linear elasticity and elastic buckling modes |
| `Column_Imperfection.comm` | Independent modal scaling and geometric superposition |
| `Column_Riks.comm` | Nonlinear equilibrium and through-thickness fields |
| `pivot_tracking.py` | Postprocess MUMPS factorization messages |
| `plot_results.py` | Equilibrium and tangent-inertia plots |
| `run.py` | Prepare and execute one stage |
| `RIKS.md` | Nonlinear formulation and usage |

The pilot group contains only the eight perimeter nodes of QUAD9 elements
carrying translations, deduplicated at shared edges. The ninth center-only
node must not be used by LONG_ARC. This new group changes the mesh file
fingerprint, so regenerate LBA results before the first imperfect run.

## Analytical reference: Brush and Almroth

The following benchmark is taken from Section 2.3, pp. 49–51,
Fig. 2.20 and Eqs. (2.71)–(2.73), of *Buckling of Bars, Plates, and Shells*
(1975). It is the thin-walled **bar-theory** solution for a simply supported
channel with free warping. In the original example, $a=4$ in,
$h=0.20$ in, $L=120$ in, $E=29\times10^6$ psi and
$G=11.2\times10^6$ psi.

Brush uses centroidal principal axes $y,z$, with $y$ as the symmetry
axis. The shear center lies on that axis, outside the channel.
The magnitude of its offset from the centroid is $|y_s|=2.5$ in,
and $z_s=0$. For the first longitudinal half-wave, the uncoupled
flexural and torsional reference loads are

```math
P_y=\frac{\pi^2EI_{yy}}{L^2},\qquad
P_z=\frac{\pi^2EI_{zz}}{L^2},\qquad
P_{\phi}=\frac{A}{I_o}\left(\frac{\pi^2EC_w}{L^2}+GJ\right).
```

Here $J$ is the Saint-Venant torsion constant, $C_w$ the warping
constant and $I_o$ the polar second moment about the shear center:

```math
I_o=I_{yy}+I_{zz}+A(y_s^2+z_s^2).
```

For this monosymmetric section, Eq. (2.73) factors into

```math
(P-P_z)\left[\frac{I_o}{A}(P-P_y)(P-P_{\phi})-P^2y_s^2\right]=0.
```

Thus $P_z$ is the independent flexural eigenvalue and the coupled
flexural-torsional eigenvalues satisfy

```math
\frac{I_o}{A}(P-P_y)(P-P_{\phi})-P^2y_s^2=0.
```

The lower positive root of this quadratic is below $P_z$ and governs.

### Published numerical reference loads

The original values in lbf are reproduced from pp. 50–51. The MN column
is a direct unit conversion using 1 lbf = 4.4482216152605 N; it does not
imply greater accuracy than the rounded values in the book.

| Quantity | Brush (lbf) | Converted (MN) |
| --- | ---: | ---: |
| Uncoupled flexural reference, $P_y$ | 678,000 | 3.015894 |
| Independent flexural buckling, $P_z$ | 106,100 | 0.471956 |
| Uncoupled torsional reference, $P_{\phi}$ | 89,600 | 0.398561 |
| **Governing coupled flexural-torsional load, $P_{\mathrm{cr}}$** | **85,500** | **0.380323** |

The loads $P_y$ and $P_{\phi}$ are reference terms in the coupled
equation, not separate eigenvalues of the coupled channel.
Brush also reports a mean critical compressive stress of 26,700 psi
(approximately 184.09 MN/m²).

### Comparison with the reported shell LBA

| Result | Critical load (MN) |
| --- | ---: |
| Brush: governing flexural-torsional load | 0.380323 |
| Code_Aster: previously reported first positive LBA mode | 0.379758 |

The signed relative difference, calculated using the unrounded conversion
of the published critical load, is

```math
\frac{P_{\mathrm{cr,FE}}-P_{\mathrm{cr,Brush}}}
{P_{\mathrm{cr,Brush}}}\times100\approx-0.149\%.
```

The Code_Aster value was reported from an earlier run, not recomputed
for this documentation update. The mesh index is not asserted here.
The result is a useful elastic benchmark, not a validation of the
nonlinear trajectories or of all shell buckling modes.

## Validation scope

The finite-element model has elastic end plates and a shell
representation of the section, so the numerical mode and boundary
behavior must be checked before comparing loads. Do not identify the
smallest shell eigenvalue with the global flexural-torsional mode
without inspecting its shape. A separate mesh convergence study is also
required.

**Execution status:** the nonlinear extension requires solver validation. Rerun LA/LBA for the updated mesh file. No new solver result is claimed here.
