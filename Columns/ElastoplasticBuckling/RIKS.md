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

## Elastic, bilinear and power-law steel

The three constitutive options are selected in the common
`parameters.json`, with the **same elastic modulus** and Poisson ratio
for the entire I-section and the two deformable end plates:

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
$H=EE_T/(E-E_T)$.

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
New Riks trajectory tables have been reported for `n=1.5` (see below).
Every other exponent still requires independent solver validation.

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

For the currently configured example,
$E=200000$ MN/m², $\sigma_p=200$ MN/m²,
$\sigma_{\mathrm{proof}}=250$ MN/m²,
$\varepsilon_{p,\mathrm{proof}}=0.002$, and $n=1.5$ (giving `A_PUIS=16`).
The driver computes `A_PUIS` automatically for every selected exponent.
This prevents the calibration point from changing as `n` varies.

These numerical choices define a **model steel curve**, not measured
material properties or a prescribed Eurocode material law. They must
be calibrated against the intended structural steel before any
quantitative material-buckling validation. The analytic curve and the
3D von-Mises elastoplastic constitutive model are distinct objects;
only the Code_Aster nonlinear computation determines the
multiaxial response.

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

```math
\begin{array}{rl}
u_{\max}^{(k)}
 &=\max_i\sqrt{u_{x,i}^{(k)2}+u_{y,i}^{(k)2}+u_{z,i}^{(k)2}}\\[8pt]
c&=\dfrac{\alpha L}{u_{\max}^{(k)}}\\[8pt]
\mathbf{x}_i^{\mathrm{imp}}
 &=\mathbf{x}_i+c\mathbf{u}_i^{(k)}
\end{array}
```

with signed $\alpha=\delta_0/L$. It then measures the actual
nodal coordinate changes and **requires**:

```math
\max_i\|\mathbf{x}_i^{\mathrm{imp}}-\mathbf{x}_i\|
=|\alpha|L
```

to within numerical tolerance. The norm uses *all shell nodes*, including
the physical end plates, and all three translational components.
Rotations are not applied directly to the geometric nodal coordinates.
Changing the sign of $\alpha$ reverses the eigenvector orientation.

For example, with $L=2.5$ m,
`amplitude_over_L=0.001` gives
$\delta_0=0.0025$ m (2.5 mm).

`Column_Imperfection.comm` records the selected positive-mode index,
MED order, signed $\alpha$, requested and actual maximum amplitude,
original modal maximum and signed scale factor in
`Column_Imperfection.json`. The deformed mesh is also written to
`Column_Imperfect.mail` and `Column_Imperfect.med`.

When an existing LBA eigenvector is reused as a **geometric**
imperfection, `run.py --stage imperfection` checks the exact
original perfect-mesh SHA256 and actual availability of the selected
positive mode in `Column_LBA_modes.csv`. It no longer compares
`E`, `nu`, the reference force, `lba_num_modes` or derived section
constants. Those values are not needed to scale a stored MED
displacement field. If elastic properties are changed, reuse is a
deliberate geometric choice, not a fresh LBA eigenmode computation.

Before Riks consumes an existing imperfect mesh, it checks the
original perfect-mesh fingerprint, mode index, signed amplitude,
and measured normalized amplitude. Incompatible data are rejected.
`run.py` now stages new inputs in a temporary sibling directory,
keeping any earlier result intact **if preparation fails**.
A successful preparation replaces the previous result; a subsequent
Code_Aster execution failure is not rolled back.

A **separate physical-reference test** still applies when normalizing
Riks results with a critical load from LBA: the chosen LBA must match
the elastic geometry, material and load definition of the Riks
model. Reusing a modal shape geometrically does not justify
normalizing by an outdated critical load.

## Arc-length continuation and Newton inertia

The solver uses the native `LONG_ARC` pilot on translations
`DX,DY,DZ` of the **eight perimeter nodes of each QUAD9** in
`PILOT_NODES`. The ninth central QUAD9 node has no translational
degrees of freedom in `COQUE_3D` and **must be excluded**: selecting
it produces `<MECANONLINE5_50>` ("composante DX ... numérotation").
The mesh generator builds the pilot group from the first eight
connectivity nodes of every element, deduplicates shared nodes, and
checks that `MID_WEB`, `REF_A` and `REF_B` are physically eligible.

With the current `L=2.5 m`, M03 has **632 QUAD9 elements**
(600 longitudinal and 32 end-plate elements); the formerly documented
counts were for `L=2.53244823389878 m`. Obtain the current number
of `PILOT_NODES` and central nodes from the new `mesh.json` as
`pilot_nodes_with_translations` and
`quad9_center_only_nodes_excluded`.

This nodal group is used solely to select pilot DOFs and does
**not** impose an additional support. Its norm depends on the number
of selected nodes and must be considered when refining the mesh.

The same independent mesh regression check used in Verification C03
is provided here as `check_mesh.py`. Run `python3 check_mesh.py` to
validate every configured target size, both with and without end plates.
It parses the actual generated `shell.mail` and checks group membership,
center-node exclusions, and the eligibility of the three monitored nodes.

The `riks` JSON block supplies AUTO/FIXED stepping, initial, minimum
and maximum nominal steps, total arc parameter, Newton convergence,
failed-step subdivision and `matrix_symmetry`.
The recorded `arc_length_m=INST/arc_scale_factor` is a solver
continuation parameter, **not** a physical point displacement; its
metric is mesh-dependent and the initial step settings require calibration.

### Newton tangent symmetry and MUMPS factorization

The `parameters.json` file provides **one switch** for the whole Riks
solution. Only the following values are accepted:

```json
"matrix_symmetry": "SYM"
```

| JSON value | Newton (`MATR_RIGI_SYME`) | MUMPS (`TYPE_RESOL`) | Negative-pivot diagnostics |
| --- | --- | --- | --- |
| `"SYM"` | `"OUI"` | `"SYMGEN"` | Enabled |
| `"NONSYM"` | `"NON"` | `"NONSYM"` | Disabled |

- **SYM** retains the C03 symmetric-indefinite factorization settings:
  `ELIM_LAGR="NON"`, `NPREC=8`, `INFO=2`, and
  `INFO_DBG="FACTOR"`. The `pivot_tracking.py` script extracts
  negative-pivot counts from the solver log and appends the inertia
  columns to the equilibrium-path CSV.
- **NONSYM** uses the unsymmetrized Newton tangent with general MUMPS
  factorization. No inertia columns are produced: LU pivots do not
  measure the negative inertia of a symmetric tangent.
- The input is validated before running Code_Aster. No separate
  `pivot_diagnostics` switch is needed; diagnostics follow
  `matrix_symmetry` automatically.

**Results caution:** `run.py --stage riks` recreates the selected
result directory. To compare SYM and NONSYM runs, copy the first
result directory before launching the second one.

The separate `pivot_tracking.py` processor reads the finished
`.mess` file, discards failed/unarchived attempts, and matches each
successful factorization to an archived trajectory step. It determines
the Lagrange multiplier DOF baseline directly from the solver log:

```math
n_{-}^{\mathrm{physical}}=
n_{-}^{\mathrm{MUMPS}}-n_{\mathrm{Lagrange}}.
```

This formula requires a **real symmetric tangent and independent
double-Lagrange constraints**. Its parallel MUMPS global-pivot behavior
must be checked in the actual solver messages, as discussed in C03.
A change in count brackets a loss or change of tangent stability;
it does not by itself identify a critical mode or the exact singular
point, and Newton factorization may precede the finally archived state.

### Tracked equilibrium path and physical points

Riks uses the native `LONG_ARC` metric over the translations
`DX,DY,DZ` of **all QUAD9 perimeter nodes carrying those degrees of
freedom**, not the central QUAD9 nodes. This does not constrain
any physical nodes. The scalar arc-length parameter is logged as
`arc_length_m`, along with `arc_increment_m` and
`pseudo_time`. It is **not** a single-node displacement.

Two physical monitoring locations are separately extracted:

| Node group | Position $(x,y,z)$ | Tracked displacement |
| --- | --- | --- |
| `REF_B` | $(L,0,0)$ | Axial displacement $u_x$, shortening $-u_x$ |
| `MID_WEB` | $(L/2,0,0)$ | Weak-axis lateral displacement $u_y$ |

`MID_WEB` is a conforming existing QUAD9 web node and imposes
**no additional boundary condition**. The displacement is measured
in global Y, the lateral direction associated with the previously
identified weak-axis flexural mode 2.

The recorded CSV contains `step_order`, `pseudo_time`,
`arc_increment_m`, `arc_length_m`, `LPF`, `P_MN`,
`ux_ref_b_m`, `shortening_m`, `shortening_over_L`,
`uy_mid_m`, and `uy_mid_over_L`.
When inertia diagnostics are enabled, it also contains
`negative_pivots`, `lagrange_dofs`, and
`negative_eigenvalues`.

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
not LBA, imperfection generation, or the elastic torsion test.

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

## Normalized Riks plots

The three equilibrium plots and three tangent-inertia plots use
dimensionless abscissas `s/L`, `delta/L`, and `u_y(L/2)/L`,
and the ordinate `P/P_cr,LBA^(k)`, where `k` is the positive
LBA mode selected by `imperfection.mode_positive` and stored
in each Riks `case.json`.

The reference load `P_cr,LBA^(k)` is taken from
`results/lba/Mxx/Column_LBA_modes.csv`, using the row
`positive_mode=k` and column `critical_load_MN`.
`NUME_ORDRE` is **not** the positive-mode index.
Neither Euler's critical load nor the first LBA mode is used
as a fallback.

Perfect and imperfect trajectories must share the same selected
positive mode, LBA reference load, geometry, and original perfect
mesh. The plotting script checks their `case.json` data,
mesh provenance, and reference critical load. The matching LBA
results are required even for a perfect-column Riks run;
missing or incompatible references cause an explicit error.

`s/L` is a dimensionless version of the nominal arc-length
parameter. It remains dependent on the continuation metric and
mesh and must not be interpreted as a physical nodal displacement.
The original Riks CSV data retain their dimensional values;
normalization is applied only when plots are generated using
`python3 run.py --stage figures --mesh-index N`.
Riks does not need to be rerun if compatible LBA results exist.

## Commands

From `Columns/ElastoplasticBuckling/`:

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
`--prepare-only` to a solver stage (not to the figures stage). When `alpha\ne0`, preparation of
the imperfect stage still requires existing compatible LBA files,
and preparation of Riks still requires the completed imperfection stage.

The Riks results are separated by constitutive model and geometry. The same layout also applies to `bilinear`:
`results/riks/elastic/perfect/Mxx`,
`results/riks/elastic/imperfect/Mxx`,
`results/riks/smooth/perfect/Mxx`, and
`results/riks/smooth/imperfect/Mxx`.
The imperfection stage is under `results/imperfection/Mxx`.


## Riks figures: three separate abscissas

Following the conventions in Verification/C03, one postprocessing command
generates three separate equilibrium plots and three corresponding
tangent-inertia plots (when inertia data exist). From
`Columns/ElastoplasticBuckling/`:

```bash
python3 run.py --stage figures --mesh-index 3
# Equivalent standalone command:
python3 plot_results.py --mesh-index 3
# All configured meshes for which a trajectory exists:
python3 run.py --stage figures
```

The figures compare all available **perfect** and **imperfect**
Riks trajectories for the material model selected in
`parameters.json` (`riks.material_model`). The source data are read
from both results folders, irrespective of the current imperfection
amplitude selected in the JSON. Incompatible geometry or material
between two archived cases is rejected rather than silently combined.

| Equilibrium output | Tangent-inertia output | Abscissa |
| --- | --- | --- |
| `Mxx_P_vs_arc.svg` | `Mxx_inertia_vs_arc.svg` | Nominal arc parameter $s/L$ (-) |
| `Mxx_P_vs_shortening.svg` | `Mxx_inertia_vs_shortening.svg` | Axial shortening $\delta/L=-u_x(\mathrm{REF_B})/L$ (-) |
| `Mxx_P_vs_mid.svg` | `Mxx_inertia_vs_mid.svg` | Midspan lateral displacement $u_y(\mathrm{MID_WEB})/L$ (-) |

The ordinate is the normalized compressive load $P/P_{\mathrm{cr,LBA}}^{(k)}$ (-). The curves use the
**archived convergence order**, without sorting, interpolation or
smoothing. The midspan displacement is measured relative to each
model's **initial mesh**: for the imperfect model it does not include
the imposed initial geometric deviation.

Inertia panels use the C03 convention: colors show intervals of equal
physical negative-inertia count, while **open circles joined by a black
segment** bracket changes between successive converged states. These
segments are not estimates of an exact bifurcation state. If a
trajectory lacks the `negative_eigenvalues` column, the corresponding
panel states that inertia is unavailable. If all trajectories lack
inertia, no inertia figures are produced.

The files are saved under `results/plots/<material>/`, which is ignored
by Git. Figures have the agreed titles
"HEB 200 — Inelastic Buckling · Mesh Size = 50 mm" and
"HEB 200 — Tangent stiffness inertia · Mesh Size = 50 mm"
for the M03 target size; the mesh identifier appears only in
the filenames. The typography is Latin Modern Roman with Computer
Modern mathematics. Modify font sizes, line styles, colors, point sizes,
figure dimensions and output formats at the start of `plot_results.py`.
The default output is vector SVG with fonts converted to paths; add
`"pdf"` and/or `"png"` to `OUTPUT_FORMATS` for additional formats.

This stage **does not invoke Code_Aster, alter CSV files, delete other
results, or recover a missing CSV from a failed solver run**. An
explicitly selected mesh with no trajectory causes an error; the
all-mesh command skips meshes with no trajectory. Critical-load
comparisons using Shanley's tangent and reduced moduli remain
independent calculations and are not hard-coded into the figures.

## Current study: n=1.5, tangent-modulus prediction and Riks pivots

The values below use the two newly supplied Riks trajectory tables and
the current `parameters.json` pushed on 2026-12-04. No solver
run was performed for this documentation change. The CSV tables have
no mesh index or initial imperfection-amplitude field. In particular,
the present JSON has `imperfection.amplitude_over_L=0` for
the **perfect** run; the imperfect run necessarily used another setting.
Its archived `case.json` is needed to establish the exact signed
amplitude and other run-specific provenance.

### Current configuration snapshot

| Parameter | Current value | Units or comment |
| --- | ---: | --- |
| `geometry.length_m` | 2.5 | m |
| `material.E_MN_m2` | 200000 | MN/m² |
| `material.nu` | 0.3 | - |
| `material.smooth.proportional_limit_MN_m2` | 200 | MN/m² |
| `material.smooth.proof_stress_MN_m2` | 250 | MN/m² |
| `material.smooth.proof_plastic_strain` | 0.002 | - |
| `material.smooth.exponent` | 1.5 | - |
| `material.bilinear.yield_stress_MN_m2` | 250 | MN/m², alternative model |
| `material.bilinear.tangent_modulus_MN_m2` | 2000 | MN/m², alternative model |
| `riks.material_model` | SMOOTH | VMIS_ISOT_PUIS |
| `riks.matrix_symmetry` | SYM | Newton + MUMPS SYMGEN |
| `riks.coque_ncou` | 1 | one layer, three Simpson points |
| `riks.step_mode` | AUTO | adaptive increments |
| `riks.total_arc_length_m` | 2.5e-3 | nominal m |
| `riks.initial_arc_step_m` | 1e-4 | nominal m |
| `riks.fixed_arc_step_m` | 1e-4 | for FIXED mode |
| `riks.min_arc_step_m` | 1e-6 | nominal m |
| `riks.max_arc_step_m` | 5e-4 | nominal m |
| `riks.max_steps` | 100 | increments |
| `riks.arc_scale_factor` | 1 | - |
| `riks.fast_newton_iterations` | 4 | iterations |
| `riks.step_increase_percent` | 20 | percent |
| `riks.max_newton_iterations` | 25 | iterations |
| `riks.relative_residual_tolerance` | 1e-6 | - |
| `riks.failure_subdivision_count` | 2 | - |
| `riks.failure_subdivision_levels` | 5 | - |
| `resources.ncpus` | 2 | - |
| `resources.mpi_nbcpu` | 8 | - |
| `resources.memory_limit_MB` | 4096 | MB |
| `resources.time_limit_s` | 3600 | s |
| `imperfection.mode_positive` | 2 | selected LBA mode |
| `imperfection.amplitude_over_L` | 0 | current perfect run |

The `arc_length_m` output is a continuation parameter, not
the measured shortening or midspan displacement. The alternative
`BILINEAR` parameters remain available but are not used by this
`SMOOTH` run.

### Iterated ideal-column tangent-modulus formula

For the idealized three-plate cross-section (without end-plate
contributions) and the present `L=2.5 m`:

```math
\begin{array}{rl}
A&=2bt_f+(h-t_f)t_w=0.007665\ \mathrm{m}^2,\\[6pt]
I_{\min}&=2.001123875\,10^{-5}\ \mathrm{m}^4,\\[6pt]
P_E&=\dfrac{\pi^2EI_{\min}}{L^2}=6.320096321\ \mathrm{MN},\\[6pt]
\sigma_E&=\dfrac{P_E}{A}=824.539637\ \mathrm{MN/m}^2.
\end{array}
```

The analytically calibrated `n=1.5` steel law and its
uniaxial tangent modulus for $\sigma\geq200\ \mathrm{MN/m}^2$ are

```math
\begin{array}{rl}
\varepsilon(\sigma)&=\dfrac{\sigma}{200000}
+0.002\left(\dfrac{\sigma-200}{50}\right)^{1.5},\\[8pt]
E_t(\sigma)&=\dfrac{200000}{
1+12\sqrt{(\sigma-200)/50}}.
\end{array}
```

The ideal pinned-column condition is

```math
\begin{array}{rl}
\sigma&=\dfrac{\pi^2E_t(\sigma)I_{\min}}{AL^2},\\[8pt]
\sigma\left(1+12\sqrt{\dfrac{\sigma-200}{50}}\right)
&=824.539637.
\end{array}
```

Solve the last scalar equation iteratively for $\sigma>200$
(e.g. with a bracketed root solver or Newton iteration constrained
to the plastic branch). The result is

```math
\begin{array}{rl}
\sigma_{\mathrm{cr},t}&=203.244629\ \mathrm{MN/m}^2,\\[6pt]
E_t(\sigma_{\mathrm{cr},t})&=49298.935\ \mathrm{MN/m}^2,\\[6pt]
P_{\mathrm{cr},t}&=A\sigma_{\mathrm{cr},t}
=\boxed{1.557870\ \mathrm{MN}}.
\end{array}
```

This **Engesser tangent-modulus** value is a reference for a
homogeneous ideal pinned column. It is *not* the numerical LBA load
or the exact critical load of the shell-with-end-plates model.

### Supplied Riks tables: physical inertia and path endpoints

| Result | P (MN) | Physical negative-inertia count | Interpretation |
| --- | ---: | ---: | --- |
| Iterated tangent-modulus theory | **1.557870** | - | Ideal column |
| Perfect, step 11 | 1.588985 | 0 | 12 MUMPS negative pivots; 12 Lagrange DOFs |
| Perfect, step 12 | 1.623086 | 1 | 13 MUMPS negative pivots; 12 Lagrange DOFs |
| Perfect, last step 15 | 1.700040 | 1 | Midpoint $u_y$ remains numerically zero |
| Imperfect, last step 15 | 1.504048 | 0 | No load peak established |

The perfect model's counted inertia changes by one between two
**archived converged** states. We can only bracket the numerical
transition, not assign it to either endpoint:

```math
1.588985<P_{\mathrm{transition}}\leq1.623086\ \mathrm{MN}.
```

The two endpoints lie approximately **2.00% to 4.19% above** the
ideal-column prediction. This difference is not a direct numerical
error measure: the shell model includes end-plate compliance,
nonuniform material states and degrees of freedom absent from the
Engesser reference. The pivot count does not identify a buckling
eigenvector or prove that a bifurcation was resolved.

For the last available imperfect point (step 15):

```math
\begin{array}{rl}
P&=1.504048\ \mathrm{MN},\\[5pt]
\delta=-u_x(\mathrm{REF_B})&=0.002599193\ \mathrm{m},\\[5pt]
u_y(\mathrm{MID\_WEB})&=-0.002283575\ \mathrm{m},\\[5pt]
n_-^{\mathrm{physical}}&=0.
\end{array}
```

Its load still increases along the provided 15 increments.
No limit point or change of negative inertia is observed in the
**available** imperfect-path data. The lateral displacement is
measured with respect to the run's *already imperfect* initial mesh.

Verify the archived run-specific `results/riks/smooth/{perfect,imperfect}/Mxx/case.json`
before making a strictly controlled matched-case comparison. In
particular, the imperfect model's amplitude cannot be inferred solely
from the current perfect-run JSON or the CSV columns.

## Validation status

Converged `n=1.5` Riks data for perfect and imperfect columns have
been supplied and are discussed above. They were **not rerun** as
part of this change. A precise shell-model critical eigenmode,
mesh convergence, an ultimate load for the imperfect path, and
validation of other material exponents remain open.

Confirm supported behavior-law options, true yielding, correct load
factor and geometric response, global MUMPS negative counts and
imperfection amplitude from the generated metadata before drawing
stability conclusions. A perfectly symmetric equilibrium branch may
persist numerically past a bifurcation; the inertia diagnostic alone
does not perform branch switching.
