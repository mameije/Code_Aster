# Flexural-torsional buckling of a channel column (Brush)

A teaching example for **LA/LBA and geometrically nonlinear elastic or elastoplastic analysis** in Code_Aster. The geometry and
loading follow the channel column example in Brush and Almroth, *Buckling of
Bars, Plates, and Shells*, Section 2.3, pp. 49-51, Fig. 2.20.

The code **does not** calculate torsion/warping section properties or solve
Brush's analytical characteristic equation. Those calculations and the final
comparison with the analytical reference are performed separately.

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

The reference axial compression is `1 MN`. The mesh sizes, number of LBA
modes and Code_Aster resources use the same parameter-file approach as
`Columns/InelasticBuckling`.

## Geometry and mesh

- Longitudinal axis: **X**.
- Web midsurface: `Y=0`, `-a <= Z <= a`.
- Top and bottom flange midsurfaces: `Z=+a` and `Z=-a`, `0 <= Y <= b`.
- Three connected longitudinal `COQUE_3D / QUAD9` surfaces share nodes.
- Two transverse **deformable end plates** span `0 <= Y <= b`, `-a <= Z <= a`.
  In LA/LBA they are elastic. Their initial thickness is `0.5 * web_thickness_m`, as in the existing
  column example. They are **not** rigid diaphragms.

For this thin-wall midsurface idealization, the centroid is

`A = 2*b*tf + 2*a*tw`, `Yc = b*b*tf/A`, `Zc = 0`.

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

`q_flange = P_ref*tf/A`, `q_web = P_ref*tw/A` (MN/m).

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
Each combination has a separate `imp_<hash>` result folder; the same
combination and material overwrite their previous run after input
preparation succeeds. Copy results before changing solver or material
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

## Validation scope

Brush reports approximately **85,500 lbf** for the minimum global
flexural-torsional buckling load of the **ideal bar model**. This is a
reference from the book, not a result computed by this project.

The finite-element model has elastic end plates and a shell
representation of the section, so the numerical mode and boundary
behavior must be checked before comparing loads. Do not identify the
smallest shell eigenvalue with the global flexural-torsional mode
without inspecting its shape. A separate mesh convergence study is also
required.

**Execution status:** the nonlinear extension requires solver validation. The reported elastic benchmark from the earlier run is approximately 0.379758 MN, within about 0.15% of Brush; rerun LA/LBA for the updated mesh file. No new solver result is claimed here.