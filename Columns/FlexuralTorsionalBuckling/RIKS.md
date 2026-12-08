# Nonlinear flexural-torsional buckling of the channel column

This example extends the elastic Brush channel model to geometrically
nonlinear equilibrium paths. It follows the independent stages and native
Code_Aster continuation of Columns/ElastoplasticBuckling, without changing that
example. All quantities use MN, m, s.

## Mechanical model

The X axis follows the column, the web is at Y=0, and the flanges extend
towards positive Y. Three longitudinal COQUE_3D/QUAD9 plates and two
deformable end plates share nodes. The thin-wall area is
```math
A=2bt_f+2at_w,\qquad Y_C=\frac{b^2t_f}{A},\qquad Z_C=0.
```

| Node | Restraint |
| --- | --- |
| REF_A | DX=DY=DZ=0 |
| REF_B | DY=DZ=0 |
| TWIST_A | DRX=0 |
| TWIST_B | DRX=0 |

The centroid supports are separate from the two longitudinal-web twist
restraints. End plates are not rigid diaphragms. A local web rotation
constraint does not guarantee zero section-wide twist for a deformable
section. The loads are balanced non-follower axial edge forces on the
three longitudinal plates, proportional to their thickness. Supports
are FIXE_CSTE and compression is FIXE_PILO. The end plates receive no
direct edge forces.

The three material options use the same selected material on all plates,
including the end plates, as in ElastoplasticBuckling. This is a modeling
choice, not a rigid or permanently elastic end fixture. For this initial
extension, the elastic properties are those of Brush, while the plastic
parameters below are illustrative and independently editable.

## Elastic, bilinear and power-law steel

The three constitutive options are selected in the common
`parameters.json` (initially `ELASTIC`), with the **same elastic modulus** and Poisson ratio
for the entire channel section and the two deformable end plates:

```json
"riks": {
  "material_model": "SMOOTH"
}
```

| Selection | `COMPORTEMENT.RELATION` | `DEFI_MATERIAU` data | Physical interpretation |
| --- | --- | --- | --- |
| `ELASTIC` | `ELAS` | `ELAS(E,NU)` | Linear elastic |
| `BILINEAR` | `VMIS_ISOT_LINE` | `ELAS`, `ECRO_LINE(SY,D_SIGM_EPSI)` | J2 plasticity, sudden tangent change at yield |
| `SMOOTH` | `VMIS_ISOT_PUIS` | `ELAS`, `ECRO_PUIS(SY,A_PUIS,N_PUIS)` | J2 plasticity with power-law hardening; tangent continuity depends on `n` |

The `BILINEAR` parameters are separately editable in
`material.bilinear`. The illustrative defaults are:

```json
"bilinear": {
  "yield_stress_MN_m2": 250,
  "tangent_modulus_MN_m2": 2000
}
```

`D_SIGM_EPSI` is the **post-yield uniaxial tangent modulus**
$E_T$, not the slope of the hardening function against accumulated
plastic strain. Its equivalent plastic hardening modulus is
$H=\frac{EE_T}{E-E_T}$.

### Power-law steel: analytical curve for any positive exponent

In the adopted model, the limit of proportionality and the onset of plastic flow coincide: Code_Aster still calls this threshold `SY`, which is populated from `proportional_limit_MN_m2`. It is not a claim that both limits must coincide in actual steel.

The native `ECRO_PUIS` law describes the monotonic uniaxial curve
(compression has the symmetric response under J2 plasticity):

```math
\varepsilon(\sigma)=
\begin{cases}
\sigma/E,&0\le\sigma\le\sigma_p,\\[3pt]
\sigma/E+a(\sigma_p/E)
\left((\sigma-\sigma_p)/\sigma_p\right)^n,
&\sigma>\sigma_p.
\end{cases}
```

Its uniaxial tangent on the plastic branch is

```math
E_t(\sigma)=
\frac{E}{
1+an\left((\sigma-\sigma_p)/\sigma_p\right)^{n-1}
}.
```

The input parameter `material.smooth.exponent` can be **any finite real
number `n > 0`**; integer values are not required. The original
artificial restriction `2 < n <= 12` has been removed.

- For `n = 1`, the uniaxial law is **bilinear**, with an abrupt tangent
  change at first yield. Its post-yield tangent is fixed by the
  `proof_stress` and `proof_plastic_strain` calibration; it need not
  match the separately adjustable `BILINEAR` option.
- For `n > 1`, the uniaxial tangent approaches `E` continuously at
  first yield. For `n > 2`, the ideal curve is also second-derivative
  continuous.
- For `0 < n < 1`, the uniaxial tangent immediately after yielding
  tends to zero. Such values are mathematically permitted by the input
  validation, but their behavior must be independently checked with the
  Code_Aster constitutive integrator before mechanical conclusions.

The `VMIS_ISOT_PUIS` integrator regularizes the hardening law extremely
close to zero accumulated plastic strain (about `p < 1e-10`).
Consequently, mathematical derivative continuity of the ideal law does
not imply identical behavior at the numerical regularization threshold.
Riks trajectory tables for `n=1.5` were reported for the original ElastoplasticBuckling example, not for this channel.
All material choices still require independent solver validation for the channel.

The example uses the following **explicitly illustrative parameters**:

```json
"smooth": {
  "proportional_limit_MN_m2": 200,
  "proof_stress_MN_m2": 250,
  "proof_plastic_strain": 0.002,
  "exponent": 1.5
}
```

The `proof_stress` is defined by a 0.2% offset plastic strain;
`proportional_limit_MN_m2` is the end of linear proportionality. They need
not be the same. The driver calculates `A_PUIS` analytically:

```math
a=\frac{E\varepsilon_{p,\mathrm{proof}}}{\sigma_p}
\left(\frac{\sigma_p}{\sigma_{\mathrm{proof}}-\sigma_p}\right)^n.
```

For the original ElastoplasticBuckling calibration,
$E=200000$ MN/m², $\sigma_p=200$ MN/m²,
$\sigma_{\mathrm{proof}}=250$ MN/m²,
$\varepsilon_{p,\mathrm{proof}}=0.002$, and $n=1.5$ (giving `A_PUIS=16`).
The driver computes `A_PUIS` automatically using the actual channel E and selected exponent.
This prevents the calibration point from changing as `n` varies.

These numerical choices define a **model steel curve**, not measured
material properties or a prescribed Eurocode material law. They must
be calibrated against the intended structural steel before any
quantitative material-buckling validation. The analytic curve and the
3D von-Mises elastoplastic constitutive model are distinct objects;
only the Code_Aster nonlinear computation determines the
multiaxial response.


## Modal geometric imperfections

```json
"imperfection": {
  "id": "I04",
  "modes": [
    {"mode_positive": 1, "amplitude_over_L": 0.0001},
    {"mode_positive": 2, "amplitude_over_L": -0.00005},
    {"mode_positive": 3, "amplitude_over_L": 0.0}
  ]
}
```

Each entry selects a positive index in the sorted LBA CSV, not the
solver NUME_ORDRE. Zero coefficients are ignored; indices must be unique.
An empty list or all zero coefficients selects the perfect geometry.
The sign refers to the stored MED eigenvector, whose sign is arbitrary.
Regenerating LBA can reverse a mode or change a nearly degenerate modal
basis. Inspect mode shapes and retain the original MED for reproducibility;
no automatic sign or cross-mesh mode matching is performed.

For the nodal translations $\boldsymbol{u}_i^{(k)}$ of mode $k$, define

```math
\begin{aligned}
m_k&=\max_i\left\|\boldsymbol{u}_i^{(k)}\right\|_2,\\
c_k&=\frac{\alpha_kL}{m_k},\\
\boldsymbol{X}_i^{\mathrm{imp}}&=\boldsymbol{X}_i^0+
\sum_kc_k\boldsymbol{u}_i^{(k)}.
\end{aligned}
```

The norm is three-dimensional (DX, DY, DZ), over available translational
nodes, including end plates. Rotational DOFs are not added to coordinates.
Each contribution has maximum norm $|\alpha_k|L$. Do not renormalize the
sum; its maximum generally differs from the sum of individual maxima.
The imperfection is a new unloaded reference geometry, not a preloaded
displacement state.

The driver resolves the MED order of each selected mode and verifies the
perfect mesh SHA256. The .comm extracts, scales and combines the fields,
copies the mesh, applies the combined translation once, and checks the
actual maximum nodal change against the predicted combined maximum.
Column_Imperfection.json records each modal norm, signed scale, requested
and actual individual maximum, transverse maximum, combined maximum,
and source MED and mesh fingerprints. The driver records the resulting
.mail fingerprint and verifies it before Riks. Reuse of an existing
eigenvector as geometry does not require identical E, nu or load factor;
a physical LBA reference for plotting does require compatible inputs.

At L=3.048 m, the two nonzero example amplitudes are 0.3048 mm and
0.1524 mm in absolute value. Their combined maximum depends on the
mode shapes and their signs.

## Analysis selection and workflow

| Analysis | Material model | Active modal coefficients |
| --- | --- | --- |
| GNA | ELASTIC | None |
| GNIA | ELASTIC | One or more |
| GMNA | BILINEAR or SMOOTH | None |
| GMNIA | BILINEAR or SMOOTH | One or more |

```bash
python3 run.py --stage lba --mesh-index 1
python3 run.py --stage imperfection --mesh-index 1
python3 run.py --stage riks --mesh-index 1
python3 run.py --stage figures --mesh-index 1
```

The imperfection stage is required only when active coefficients exist.
The LBA stage is needed for modal generation and normalized plots, but
not to execute a perfect Riks analysis. Omit --mesh-index to process all
configured meshes. Add --prepare-only for solver stages to inspect
inputs without solving. The stage prepares in a temporary sibling
directory before replacing old results. A solver failure after
preparation is not rolled back.

```text
results/lba/Mxx/
results/imperfection/I04_M1_0001_M2_-00005/Mxx/
results/riks/<material>/P00/Mxx/
results/riks/<material>/I04_M1_0001_M2_-00005/Mxx/
results/plots/<material>/
```

### Result folder names

The naming convention follows the explicit pattern IDs used in the Viento
project. Set `imperfection.id` to an identifier such as `I01` (I followed
by at least two digits). The suffix lists the nonzero modal contributions
in ascending positive-mode order. For relative amplitudes with magnitude
below one, remove the leading decimal point and zero, retaining all
fractional digits (0.0001 becomes 0001). Keep the negative sign, if any.
For magnitudes of one or more, use p as the decimal separator, including
p0 for integers; thus 1.0 becomes 1p0 and 1.25 becomes 1p25.
The name does not round or alter the physical amplitudes.

| ID | Active modal amplitudes | Folder |
| --- | --- | --- |
| Any | None | `P00` |
| I01 | Mode 1: 0.0001 | `I01_M1_0001` |
| I02 | Mode 2: 0.0001 | `I02_M2_0001` |
| I03 | Mode 1: 0.0001; mode 2: 0.00005 | `I03_M1_0001_M2_00005` |
| I04 | Mode 1: 0.0001; mode 2: -0.00005 | `I04_M1_0001_M2_-00005` |

Zero-amplitude modes are omitted from the folder name. Assign different
IDs to different patterns for clear plot legends; even if the same ID is
reused, different modal suffixes identify different folders. The complete
name and ID are stored in case.json, along with the modal composition.
SHA256 is retained only for source and mesh integrity checks.
Folder names exceeding 240 characters are rejected rather than truncated.

Rerunning the same named combination, material and mesh replaces the old
run; archive it first if changing other inputs. Previous hash-based
`imp_<hash>` and `perfect` directories are not renamed or deleted and
are skipped by the new plotter. Regenerate the imperfection and Riks
stages under the new naming convention if needed; no new LA/LBA run is
required solely because of this naming change.

## Native arc-length continuation

STAT_NON_LINE uses GROT_GDEP and LONG_ARC with DX,DY,DZ on PILOT_NODES.
This group contains the first eight nodes of each QUAD9, without duplicate
shared nodes or ninth center-only nodes (which lack translations).
The group introduces no mechanical constraint. Its norm depends on mesh
discretization, so the arc parameter is not a physical point displacement.

The riks block retains AUTO/FIXED stepping, total arc, initial/minimum/
maximum/fixed steps, arc_scale_factor, Newton iteration limits, relative
residual, failed-step subdivision and matrix_symmetry. AUTO adapts the
increment; FIXED uses a uniform nominal grid with failure subdivision.
The default values are inherited starting values, not calibrated for the
channel. Record every archived converged state. A perfect symmetric
solution may remain on the primary branch after a bifurcation; there is
no automatic branch switching.

## Tangent inertia

The existing pivot_tracking.py is copied unchanged. The single
matrix_symmetry switch has the same meaning:

| Selection | Newton MATR_RIGI_SYME | MUMPS TYPE_RESOL | Inertia |
| --- | --- | --- | --- |
| SYM | OUI | SYMGEN | Yes |
| NONSYM | NON | NONSYM | No |

SYM uses ELIM_LAGR=NON, NPREC=8, INFO=2 and INFO_DBG=FACTOR.
After successful Riks execution, the parser reads the .mess file,
ignores attempts without an archived DEPL state, and matches the last
successful factorization preceding each archive by order and pseudo-time.
The first successful factorization supplies the initial tangent.
It extracts the Lagrange DOF baseline from the actual messages, then adds
negative_pivots, lagrange_dofs and negative_eigenvalues to the trajectory CSV.

For independent double-Lagrange constraints, the physical negative
inertia is the MUMPS negative count minus the Lagrange DOF count:

```math
n_-^{\mathrm{physical}}=n_-^{\mathrm{MUMPS}}-n_{\mathrm{Lagrange}}.
```

Seven scalar restraints suggest fourteen Lagrange DOFs for this model;
the actual count is read, not hard-coded. A symmetric tangent is required;
LU pivots in NONSYM are not an inertia measure. This counts eigenvalues
by sign, not their magnitudes or eigenvectors. In elastoplastic loading
the symmetrized algorithmic tangent is not in general a complete
physical stability criterion. The last Newton factorization can also
precede the final archived state. The plots bracket changes between
archived states rather than estimating an exact critical point.

## Equilibrium path and local twist

The CSV retains step_order, pseudo_time, arc_increment_m, arc_length_m,
LPF, P_MN, ux_ref_b_m, shortening_m, shortening_over_L, uy_mid_m and
uy_mid_over_L. It adds uz_mid_m, uz_mid_over_L and drx_mid_rad.

The compressive force is $P=\mathrm{LPF}\,P_{\mathrm{ref}}$.
Shortening is $\Delta=-u_x(\mathrm{REF\_B})$. At MID_WEB=(L/2,0,0) in the perfect mesh, DY and DZ
measure the two transverse components and DRX is the local longitudinal
web rotation about global X, in radians. These are increments relative
to the actual initial mesh, including for imperfect cases. DRX is a
local rotation, not a best-fit rigid-body rotation of the whole section.
No additional support is introduced at midspan.

## Through-thickness integration and Riks MED output

The `riks.coque_ncou` parameter in `parameters.json` specifies
the number of **through-thickness integration layers** for the
`COQUE_3D` shells (`COQUE_NCOU` in `AFFE_CARA_ELEM`).
The same positive integer is used for both flanges, the web, and
the transverse end plates. It does not change the mesh or degrees
of freedom.

```json
"riks": {
  "coque_ncou": 1
}
```

The default value, **1**, preserves the previous three-point Simpson
integration. Three layers give seven distinct geometric levels,
and five layers give eleven. Increasing `COQUE_NCOU` changes
constitutive integration and **may change the Riks solution**;
it is not merely a visualization option. It affects only Riks,
not LBA or imperfection generation.

For every archived converged state, `Column_Riks.med` retains `DEPL`
and exports the following through-thickness fields:

| Through-thickness position | Stress | von Mises stress | Equivalent plastic strain |
| --- | --- | --- | --- |
| `INF` (bottom surface) | `RIKS_INF_SIGM` | `RIKS_INF_SIEQ` | `RIKS_INF_PEEQ` |
| `MOY` (mid-surface) | `RIKS_MOY_SIGM` | `RIKS_MOY_SIEQ` | `RIKS_MOY_PEEQ` |
| `SUP` (top surface) | `RIKS_SUP_SIGM` | `RIKS_SUP_SIEQ` | `RIKS_SUP_PEEQ` |

For `BILINEAR` and `SMOOTH`, component `V1` of `VARI_ELNO`
represents accumulated equivalent plastic strain (PEEQ).
For `ELASTIC`, plastic strain does not exist and no PEEQ
fields are exported.

The selection spans the **full shell thickness**, rather than
only the first integration layer: `INF` is taken from layer 1,
and `SUP` from layer `COQUE_NCOU`. For odd layer counts,
the mid-surface uses `MOY` of the middle layer.
For even layer counts, the mid-surface lies on a layer interface:
`SUP` of the lower central layer is exported without averaging
the potentially different constitutive states on both sides.
`INF/SUP` refer to the local shell normal, not global Z.

The exported fields are nodally extrapolated **ELNO** fields for
ParaView visualization, not raw **ELGA** values at every integration
point. No Gauss-point maxima are reported. The equilibrium-path CSV,
pivot diagnostics, and Riks formulation are unchanged.
Recomputing Riks is required to obtain these fields in an existing
case, because previously generated MED files are not updated.
Save any results needed for comparison before rerunning a case.


## Figures

Plotting is independent of the solver. The selected material model
in parameters.json determines the results directory. All available
combinations for the selected mesh and compatible material parameters
are plotted together; incompatible geometries, elastic references,
material parameters and integration-layer counts are rejected.
The five abscissas are $s/L$, $\Delta/L$, $u_y/L$, $u_z/L$ and
the local rotation $\varphi_x$ in radians.
The common ordinate is $P/P_{\mathrm{cr,LBA}}^{(1)}$, from positive mode 1 on the same
perfect mesh with compatible elastic properties and reference load.
The reference is independent of the imperfection mode indices.
No analytical fallback is used. All archived points retain continuation
order. Inertia plots use one panel per trajectory and mark transitions
with open circles. NONSYM curves have no inertia counts.
SVG is the default output; typography, colors, sizes and export formats
are editable at the top of plot_results.py. The script requires
Matplotlib and Latin Modern Roman (fonts-lmodern on Ubuntu).

## Verification sequence

1. Rerun LA/LBA and inspect the first positive modes and axial stresses.
2. Run the perfect elastic path and inspect the actual pivot baseline.
3. Generate one nonzero modal coefficient and verify its measured maximum.
4. Generate two signed coefficients and verify the combined geometry.
5. Run GNIA and then GMNIA using the same prescribed imperfection.
6. Check increment sensitivity and compare COQUE_NCOU=1,3,5 for plasticity.
7. Inspect the MED fields and plots, including local twist.

These are proposed validation runs. No new Code_Aster run or nonlinear
benchmark is claimed by this extension.
