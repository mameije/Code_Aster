# Nonlinear axial compression — elastic or elastoplastic Riks

This stage studies a geometrically nonlinear column, with a **selectable
constitutive law** and an optional **normalized LBA-mode imperfection**.
It retains the same I-section, end plates, end loads and supports as LA/LBA.
It does not modify the separate static torque test for measuring J.

## Mechanics and supports

- Three connected longitudinal COQUE_3D/QUAD9 shells and two elastic
  transverse end plates with `t_end=0.5*t_web=0.0045 m`.
- Balanced axial end-edge `FORCE_ARETE` loads, with `FX=+q` on A and
  `FX=-q` on B. The only controlled action is the axial reference load
  `P_ref=1 MN`. No applied torque.
- `REF_A: DX=DY=DZ=DRX=0`.
- `REF_B: DY=DZ=0`.
- No additional support or rigid end-section kinematic equations.

`Column_Riks.comm` uses `STAT_NON_LINE`, `GROT_GDEP`,
and native `LONG_ARC` continuation. External loads are proportional
non-follower loads (`FIXE_PILO`); supports are `FIXE_CSTE`.

## Elastic and elastoplastic laws

Select the constitutive option in the common `parameters.json`:

```json
"riks": {
  "material_model": "ELASTOPLASTIC"
}
```

The alternatives are:

| `riks.material_model` | Code_Aster constitutive law | Material data |
| --- | --- | --- |
| `ELASTIC` | `RELATION="ELAS"` | `E`, `nu` |
| `ELASTOPLASTIC` | `RELATION="VMIS_ISOT_LINE"` | `E`, `nu`, `ECRO_LINE(SY,D_SIGM_EPSI)` |

The initial elastoplastic **illustrative** values are
`yield_stress_MN_m2=235` and
`hardening_tangent_MN_m2=2000`.
Both are adjustable and must be chosen consistently with the physical
steel intended for the comparison. The element uses `COQUE_3D/QUAD9`
throughout; solver compatibility and actual plastic yielding must be
verified for the target Code_Aster version.

## Selected LBA imperfection: normalization by column length

The `imperfection` section in `parameters.json` is:

```json
"imperfection": {
  "mode_positive": 2,
  "amplitude_over_L": 0.0
}
```

- `amplitude_over_L=0`: use the perfect generated mesh directly.
  No imperfection stage or prior LBA is required for this path.
- Any **nonzero signed** value: use the requested positive LBA mode.
  First run LBA, then the independent imperfection stage, and finally
  the nonlinear Riks stage.
- `mode_positive` indexes the sorted positive-mode rows in
  `Column_LBA_modes.csv`; `NUME_ORDRE` is retrieved from that row
  and used to extract the corresponding `modes___DEPL` MED field.
  The two indices must not be assumed equal.

Mode 2 is the **weak-axis global flexural mode** identified in the
current elastic column study. Another positive mode can be chosen by
changing the JSON without rewriting the mechanics.

For LBA mode `k`, let the translational nodal displacements be
`u_i^(k)=(ux_i,uy_i,uz_i)`. The modal amplitude is arbitrary. The
imperfection stage therefore computes:

\[
\begin{array}{rl}
u_{\max}^{(k)}
 &=\max_i\sqrt{u_{x,i}^{(k)2}+u_{y,i}^{(k)2}+u_{z,i}^{(k)2}}\\[8pt]
c&=\dfrac{\alpha L}{u_{\max}^{(k)}}\\[8pt]
\mathbf{x}_i^{\mathrm{imp}}
 &=\mathbf{x}_i+c\mathbf{u}_i^{(k)}
\end{array}
\]

with signed \(\alpha=\delta_0/L\). It then measures the actual
nodal coordinate changes and **requires**:

\[
\max_i\|\mathbf{x}_i^{\mathrm{imp}}-\mathbf{x}_i\|
=|\alpha|L
\]

to within numerical tolerance. The norm uses *all shell nodes*, including
the physical end plates, and all three translational components.
Rotations are not applied directly to the geometric nodal coordinates.
Changing the sign of \(\alpha\) reverses the eigenvector orientation.

For example, with \(L=2.53244823389878\) m,
`amplitude_over_L=0.001` gives
\(\delta_0=0.002532448234\) m (approximately 2.532 mm).

`Column_Imperfection.comm` records the selected positive-mode index,
MED order, signed \(\alpha\), requested and actual maximum amplitude,
original modal maximum and signed scale factor in
`Column_Imperfection.json`. The deformed mesh is also written to
`Column_Imperfect.mail` and `Column_Imperfect.med`.

Before Riks accepts that mesh, `run.py` checks the exact perfect-mesh
SHA256, the geometry/material/reference-load inputs, the selected
positive mode, the signed amplitude and the measured normalized amplitude.
An incompatible or stale imperfection is rejected.

## Arc-length continuation and Newton inertia

The solver uses the native `LONG_ARC` pilot on translations
`DX,DY,DZ` of all shell nodes in `PILOT_NODES`. This nodal group
is used solely to select pilot DOFs and does **not** impose a support.

The `riks` JSON block supplies AUTO/FIXED stepping, initial, minimum
and maximum nominal steps, total arc parameter, Newton convergence,
failed-step subdivision and `pivot_diagnostics`.
The recorded `arc_length_m=INST/arc_scale_factor` is a solver
continuation parameter, **not** a physical point displacement; its
metric is mesh-dependent and the initial step settings require calibration.

With `pivot_diagnostics=true`, the solver uses the same symmetric
Newton/MUMPS settings as the C03 verification case:

```python
NEWTON=_F(MATRICE="TANGENTE", REAC_ITER=1,
          MATR_RIGI_SYME="OUI")
SOLVEUR=_F(METHODE="MUMPS", TYPE_RESOL="SYMGEN",
           ELIM_LAGR="NON", NPREC=8)
INFO=2
INFO_DBG="FACTOR"
```

The separate `pivot_tracking.py` processor reads the finished
`.mess` file, discards failed/unarchived attempts, and matches each
successful factorization to an archived trajectory step. It determines
the Lagrange multiplier DOF baseline directly from the solver log:

\[
n_{-}^{\mathrm{physical}}=
n_{-}^{\mathrm{MUMPS}}-n_{\mathrm{Lagrange}}.
\]

This formula requires a **real symmetric tangent and independent
double-Lagrange constraints**. Its parallel MUMPS global-pivot behavior
must be checked in the actual solver messages, as discussed in C03.
A change in count brackets a loss or change of tangent stability;
it does not by itself identify a critical mode or the exact singular
point, and Newton factorization may precede the finally archived state.

The archived CSV contains `step_order`, `pseudo_time`,
`arc_increment_m`, `arc_length_m`, `LPF`, `P_MN`,
`ux_ref_b_m`, `shortening_m`, `shortening_over_L`.
When inertia diagnostics are enabled, it also includes
`negative_pivots`, `lagrange_dofs`, `negative_eigenvalues`.

## Commands

From `Columns/InelasticBuckling/`:

```bash
# Perfect-geometry nonlinear analysis (alpha = 0)
python3 run.py --stage riks --mesh-index 3

# For nonzero alpha in parameters.json, first compute the LBA mode
python3 run.py --stage lba --mesh-index 3

# Generate and normalize the selected mode (default: positive mode 2)
python3 run.py --stage imperfection --mesh-index 3

# Follow the imperfect-column Riks path
python3 run.py --stage riks --mesh-index 3
```

To check generated input without running Code_Aster, add
`--prepare-only` to any command. When `alpha\ne0`, preparation of
the imperfect stage still requires existing compatible LBA files,
and preparation of Riks still requires the completed imperfection stage.

The Riks results are separated by constitutive model and geometry:
`results/riks/elastic/perfect/Mxx`,
`results/riks/elastic/imperfect/Mxx`,
`results/riks/elastoplastic/perfect/Mxx`, and
`results/riks/elastoplastic/imperfect/Mxx`.
The imperfection stage is under `results/imperfection/Mxx`.

## Validation status

The implementation follows the established C03 workflow, but **the
column's new elastoplastic Riks analysis, its selected-mode mesh
imperfection and the inertia correction have not yet been executed
in Code_Aster 18.1.8**.

Confirm supported behavior-law options, true yielding, correct load
factor and geometric response, global MUMPS negative counts and
imperfection amplitude from the generated metadata before drawing
stability conclusions. A perfectly symmetric equilibrium branch may
persist numerically past a bifurcation; the inertia diagnostic alone
does not perform branch switching.
