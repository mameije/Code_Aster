# Rectangular plates under prescribed edge forces

One editable [parameters.json](parameters.json) describes the plate, its supports,
membrane loads and material. The labels VN1–VN3 below identify classroom examples.
The solver uses the physical parameters for every calculation and directory name.

**Verification status.** The numbers below are theoretical targets. A Code_Aster
run and a review of the computed modes and convergence are still required.
The reference environment is described in [INSTALLATION.md](../../INSTALLATION.md).

## First run

From the repository root, activate the solver environment and select the first
mesh. The supplied example is VN1 with four simple supports.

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

The last two stages of postprocessing, `figures` and `convergence`, work offline.
Use `--analysis lba` for the signed modal spectrum and first positive load
factor or `--analysis riks` for nonlinear trajectories. Missing mesh folders are
skipped in batch plots. A stale folder requires a new analysis.

## Reproduce the examples

Use MN, m, s throughout the JSON. Stresses in MN/m² are numerically equal to MPa.
Keep $b=0.254$ m, $h=0.00254$ m, $E=68948$ MPa and $\nu=0.30$.
Enter the table values in `geometry.a_m` and `loading`. For the second row
only, set `boundary_conditions.y_max` to `F`. All other edges use `S`.

| Example | $a$ (m) | Nx_MN_m | Ny_MN_m | Nxy_MN_m | Thin-plate target |
| --- | ---: | ---: | ---: | ---: | --- |
| VN1 | 0.508 | -0.003937007874015748 | 0 | 0 | 16.08 kN, mode (2,1) |
| VN1 free edge | 0.508 | -0.003937007874015748 | 0 | 0 | 2.686 kN, one longitudinal half-wave |
| VN2 equal compression | 0.254 | -0.001 | -0.001 | 0 | $k=2$, (1,1) |
| VN2 uniaxial | 0.254 | -0.001 | 0 | 0 | $k=4$, (1,1) |
| VN2 mode crossing | 0.254 | -0.001 | 0.00042857142857142855 | 0 | $k=7$, (1,1) and (2,1) |
| VN2 compression and tension | 0.254 | -0.001 | 0.001 | 0 | $k=25/3$, (2,1) |
| VN3 positive shear | 0.254 | 0 | 0 | 0.001 | $k_s\simeq9.325$ |
| VN3 negative shear | 0.254 | 0 | 0 | -0.001 | $k_s\simeq9.325$, reflected mode |

VN1 has a **total** reference force of 1 kN on each loaded side. VN2 and VN3
use a **line force** of 1 kN/m. The coefficient uses the critical magnitude
of the longitudinal line force for VN1 and VN2 and the shear line force for VN3,
divided by $X_E=\pi^2D/b^2$, with $D=Eh^3/[12(1-\nu^2)]$.

The convergence reference for VN3 is the 16 by 16 Ritz series. The two-term
approximation gives 11.10 and the engineering expression gives 9.34. Compare
both shear directions and inspect mode shapes in MED. At the VN2 crossing
the numerical eigenvectors can span different combinations of the two modes.
The reference function leaves other load paths and support conditions blank.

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

The two solver inputs apply the same balanced dead line forces in global axes.
Tension is positive. For $T=N_{xy}$ the tractions are

| Side | FX | FY |
| --- | ---: | ---: |
| x_min | $-N_x$ | $-T$ |
| x_max | $N_x$ | $T$ |
| y_min | $-T$ | $-N_y$ |
| y_max | $T$ | $N_y$ |

Check the three interior membrane stresses against the prescribed resultants
divided by thickness. Check that A and B carry negligible in-plane reactions in
LA. The edge-stress and effective-width study for prescribed shortening belongs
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
uniform nominal step with failure subdivisions. The norm uses DX, DY and DZ at
the same 25 points on every mesh. Arc length measures continuation progress.
Compare curves at common **physical** displacements and check step sensitivity.

The trajectory CSV records the load factor, edge resultants, corner displacement
ratios, total centre and quarter-point ordinates, maximum absolute transverse
ordinate on translation nodes and peak accumulated equivalent plastic strain
at integration points. The centre lies on a nodal line for mode (2,1).
MED includes displacement and bottom, middle and top stress fields.

With SYM, [pivot_tracking.py](pivot_tracking.py) reads the French MUMPS messages
and matches the last successful factorization to each archived step. It subtracts
the double-Lagrange baseline. Open circles bracket changes in the number of
negative directions. These intervals require refinement before interpreting a
critical point. NONSYM omits inertia diagnostics. A maximum recorded load may
simply be the last point. The convergence CSV also flags the first archived
equivalent plastic strain above 1e-10.

## Result folders and replacement

The folder name converts dimensions to mm and line forces to kN/m. For VN2
under uniaxial compression the layout is

```text
results/254x254x2.54_SSSS/Nx-1_Ny0_Nxy0/E68948_nu0.3/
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
