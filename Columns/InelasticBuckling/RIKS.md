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

## Elastic, bilinear and smoothly transitioning steel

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
| `SMOOTH` | `VMIS_ISOT_PUIS` | `ELAS`, `ECRO_PUIS(SY,A_PUIS,N_PUIS)` | J2 plasticity with power-law hardening and a smooth uniaxial tangent |

The `BILINEAR` parameters are separately editable in
`material.bilinear`. The illustrative defaults are:

```json
"bilinear": {
  "yield_stress_MN_m2": 235,
  "tangent_modulus_MN_m2": 2000
}
```

`D_SIGM_EPSI` is the **post-yield uniaxial tangent modulus**
$E_T$, not the slope of the hardening function against accumulated
plastic strain. Its equivalent plastic hardening modulus is
$H=EE_T/(E-E_T)$.

### Smooth power-law steel: analytical curve and derivative continuity

In the adopted model, the limit of proportionality and the onset of plastic flow coincide: Code_Aster still calls this threshold `SY`, which is populated from `proportional_limit_MN_m2`. It is not a claim that both limits must coincide in actual steel.

The native `ECRO_PUIS` law describes the monotonic uniaxial curve
(compression has the symmetric response under J2 plasticity):

$$
\varepsilon(\sigma)=
\begin{cases}
\sigma/E,&0\le\sigma\le\sigma_p,\\[3pt]
\sigma/E+a(\sigma_p/E)
\left((\sigma-\sigma_p)/\sigma_p\right)^n,
&\sigma>\sigma_p.
\end{cases}
$$

Its uniaxial tangent on the plastic branch is

$$
E_t(\sigma)=
\frac{E}{
1+an\left((\sigma-\sigma_p)/\sigma_p\right)^{n-1}
}.
$$

For $n>1$, the tangent approaches $E$ continuously when
$\sigma\to\sigma_p^+$. With $n=3$, the ideal monotonic
stress–strain curve is **C2** at the onset of yielding: both its first
and second derivatives are continuous. Code_Aster's native
`VMIS_ISOT_PUIS` algorithm regularizes the hardening function
at extremely small accumulated plastic strain
(approximately $p<10^{-10}$); this means the implemented tangent is
only **numerically nearly smooth** in that tiny region. This should
be verified in an independent uniaxial test before claiming strict
tangent continuity of the discretized constitutive algorithm.

The example uses the following **explicitly illustrative parameters**:

```json
"smooth": {
  "proportional_limit_MN_m2": 200,
  "proof_stress_MN_m2": 235,
  "proof_plastic_strain": 0.002,
  "exponent": 3
}
```

The `proof_stress` is defined by a 0.2% offset plastic strain;
`proportional_limit_MN_m2` is the end of linear proportionality. They need
not be the same. The driver calculates `A_PUIS` analytically:

$$
a=\frac{E\varepsilon_{p,\mathrm{proof}}}{\sigma_p}
\left(\frac{\sigma_p}{\sigma_{\mathrm{proof}}-\sigma_p}\right)^n.
$$

For the initial example, $E=200000$ MN/m²,
$\sigma_p=200$ MN/m², $\sigma_{\mathrm{proof}}=235$ MN/m²,
$\varepsilon_{p,\mathrm{proof}}=0.002$ and $n=3$, this yields
$a\approx373.17784$. The corresponding monotonic uniaxial
tangent at the proof stress is approximately
$E_t\approx5668.0$ MN/m².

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

$$
\begin{array}{rl}
u_{\max}^{(k)}
 &=\max_i\sqrt{u_{x,i}^{(k)2}+u_{y,i}^{(k)2}+u_{z,i}^{(k)2}}\\[8pt]
c&=\dfrac{\alpha L}{u_{\max}^{(k)}}\\[8pt]
\mathbf{x}_i^{\mathrm{imp}}
 &=\mathbf{x}_i+c\mathbf{u}_i^{(k)}
\end{array}
$$

with signed $\alpha=\delta_0/L$. It then measures the actual
nodal coordinate changes and **requires**:

$$
\max_i\|\mathbf{x}_i^{\mathrm{imp}}-\mathbf{x}_i\|
=|\alpha|L
$$

to within numerical tolerance. The norm uses *all shell nodes*, including
the physical end plates, and all three translational components.
Rotations are not applied directly to the geometric nodal coordinates.
Changing the sign of $\alpha$ reverses the eigenvector orientation.

For example, with $L=2.53244823389878$ m,
`amplitude_over_L=0.001` gives
$\delta_0=0.002532448234$ m (approximately 2.532 mm).

`Column_Imperfection.comm` records the selected positive-mode index,
MED order, signed $\alpha$, requested and actual maximum amplitude,
original modal maximum and signed scale factor in
`Column_Imperfection.json`. The deformed mesh is also written to
`Column_Imperfect.mail` and `Column_Imperfect.med`.

Before Riks accepts that mesh, `run.py` checks the exact perfect-mesh
SHA256, the geometry/material/reference-load inputs, the selected
positive mode, the signed amplitude and the measured normalized amplitude.
An incompatible or stale imperfection is rejected.

## Arc-length continuation and Newton inertia

The solver uses the native `LONG_ARC` pilot on translations
`DX,DY,DZ` of the **eight perimeter nodes of each QUAD9** in
`PILOT_NODES`. The ninth central QUAD9 node has no translational
degrees of freedom in `COQUE_3D` and **must be excluded**: selecting
it produces `<MECANONLINE5_50>` ("composante DX ... numérotation").
The mesh generator builds the pilot group from the first eight
connectivity nodes of every element, deduplicates shared nodes, and
checks that `MID_WEB`, `REF_A` and `REF_B` are physically eligible.

For M03, the mesh has 2687 nodes and 644 QUAD9 elements; the pilotage
group contains **2043 translational nodes**, while 644 element-center
nodes are excluded. The counts are written to `mesh.json` as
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

### Simetria de Newton y MUMPS

En `parameters.json`, modificar **un solo valor** para elegir el
tipo de matriz utilizado en todo el calculo Riks:

```json
"matrix_symmetry": "SYM"
```

| Valor | Newton (`MATR_RIGI_SYME`) | MUMPS (`TYPE_RESOL`) | Conteo de pivotes |
| --- | --- | --- | --- |
| `"SYM"` | `"OUI"` | `"SYMGEN"` | Si |
| `"NONSYM"` | `"NON"` | `"NONSYM"` | No |

- **SYM** conserva el procedimiento de C03: factorizacion simetrica
  indefinida, `ELIM_LAGR="NON"`, `NPREC=8`, `INFO=2` e
  `INFO_DBG="FACTOR"`. Al finalizar, `pivot_tracking.py` agrega
  las columnas de inercia al CSV.
- **NONSYM** utiliza la matriz tangente no simetrizada con factorizacion
  MUMPS general. No se calculan ni se agregan columnas de inercia,
  porque los pivotes de LU no representan el numero de autovalores
  negativos.
- Los valores no reconocidos se rechazan antes de lanzar Code_Aster.
  No existe un segundo interruptor para los pivotes: dependen
  exclusivamente de esta opcion.

**Atencion:** `run.py --stage riks` prepara de nuevo la carpeta de
resultados de la malla elegida. Si se cambia SYM por NONSYM y se
recalcula el mismo caso, se reemplazan los resultados anteriores.
Conservar una copia antes de comparar ambas opciones.

The separate `pivot_tracking.py` processor reads the finished
`.mess` file, discards failed/unarchived attempts, and matches each
successful factorization to an archived trajectory step. It determines
the Lagrange multiplier DOF baseline directly from the solver log:

$$
n_{-}^{\mathrm{physical}}=
n_{-}^{\mathrm{MUMPS}}-n_{\mathrm{Lagrange}}.
$$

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

## Integración en el espesor y campos MED de Riks

El parámetro `riks.coque_ncou` de `parameters.json` determina
el número de **capas de integración** en el espesor de las cáscaras
`COQUE_3D` (argumento `COQUE_NCOU` de `AFFE_CARA_ELEM`).
Se aplica el mismo entero positivo a ambas alas, al alma y a las placas
transversales de extremo; no cambia la malla ni los grados de libertad.

```json
"riks": {
  "coque_ncou": 1
}
```

**Valor predeterminado 1**: reproduce la integración de los cálculos
anteriores (tres puntos Simpson en el espesor). Ejemplos: 3 capas
corresponden a 7 niveles geométricos distintos y 5 capas a 11.
Aumentar `COQUE_NCOU` modifica la integración constitutiva y,
por tanto, **puede cambiar la solución de Riks**; no es solo una opción gráfica.
El parámetro afecta exclusivamente a Riks: ni el LBA, ni la generación
de imperfecciones, ni el ensayo elástico de torsión cambian.

Después de cada corrida Riks exitosa, `Column_Riks.med` conserva
`DEPL` e incorpora, para cada estado convergido archivado:

| Nivel de todo el espesor | Tensiones | Von Mises | Deformación plástica equivalente |
| --- | --- | --- | --- |
| `INF` (cara inferior) | `RIKS_INF_SIGM` | `RIKS_INF_SIEQ` | `RIKS_INF_PEEQ` |
| `MOY` (plano medio) | `RIKS_MOY_SIGM` | `RIKS_MOY_SIEQ` | `RIKS_MOY_PEEQ` |
| `SUP` (cara superior) | `RIKS_SUP_SIGM` | `RIKS_SUP_SIEQ` | `RIKS_SUP_PEEQ` |

En los casos `BILINEAR` y `SMOOTH`, la componente
`V1` de `VARI_ELNO` representa la deformación plástica
equivalente acumulada (PEEQ). Para `ELASTIC`, la plasticidad
no existe y se omiten los tres campos PEEQ.

El programa selecciona los **extremos de todo el espesor**, no los
extremos de la primera capa: `INF` de la capa 1 y `SUP`
de la capa `COQUE_NCOU`. En el centro de un número impar de
capas utiliza `MOY` de la capa central. Con un número
par, el plano medio cae sobre una interfaz entre capas: se extrae
`SUP` de la capa central inferior, sin promediar dos estados
constitutivos eventualmente diferentes. La dirección `INF/SUP`
es la normal local a cada placa, no la dirección global Z.

Los campos exportados son **ELNO**, extrapolados para visualización
en ParaView. No representan los valores constitutivos originales
`ELGA` en todos los subpuntos del espesor; no se incluyen
diagnósticos de máximos. El CSV de trayectoria, los pivotes y la
formulación Riks permanecen inalterados. Para visualizar nuevos
campos es necesario **volver a ejecutar Riks**; los MED anteriores
no se modifican retroactivamente. Como el programa regenera la
carpeta del cálculo Riks seleccionado, conviene conservar cualquier
resultado que se quiera comparar antes de volver a correrlo.

## Normalizacion de las figuras Riks

Las tres comparaciones de trayectoria y las tres figuras de inercia usan
abscisas adimensionales `s/L`, `delta/L` y `u_y(L/2)/L`,
y ordenada `P/P_cr,LBA^(k)`, con `k=imperfection.mode_positive`
almacenado en el `case.json` de cada corrida. El valor
`P_cr,LBA^(k)` se lee de `results/lba/Mxx/Column_LBA_modes.csv`
en la fila `positive_mode=k` y la columna `critical_load_MN`.
No se utiliza `NUME_ORDRE` como indice del modo ni se sustituye
la carga critica por Euler o por el primer autovalor.

Para comparar geometria perfecta e imperfecta, ambas deben compartir
el modo positivo, la referencia LBA, la geometria y la misma malla
perfecta. Se verifican los datos de `case.json`, la malla de origen
y la carga critica de la fila seleccionada. El LBA de esa malla es
necesario incluso si se calculo Riks sobre geometria perfecta sin
imperfeccion. Si falta o no es compatible, el posproceso se detiene
con un mensaje explicito; no se inventa una carga critica.

`s/L` normaliza el parametro nominal de longitud de arco, que sigue
siendo dependiente de la metrica de pilotaje y de la malla, y no debe
confundirse con un desplazamiento puntual. Las tablas CSV originales
de Riks mantienen las magnitudes dimensionales; la normalizacion
se realiza exclusivamente al generar las figuras con
`python3 run.py --stage figures --mesh-index N`.
No hay que volver a ejecutar Riks si ya se dispone del LBA compatible.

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
`Columns/InelasticBuckling/`:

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
| `Mxx_P_vs_arc.svg` | `Mxx_inertia_vs_arc.svg` | Nominal arc parameter $s$ (mm) |
| `Mxx_P_vs_shortening.svg` | `Mxx_inertia_vs_shortening.svg` | Axial shortening $\delta=-u_x(\mathrm{REF_B})$ (mm) |
| `Mxx_P_vs_mid.svg` | `Mxx_inertia_vs_mid.svg` | Midspan lateral displacement $u_y(\mathrm{MID_WEB})$ (mm) |

The ordinate is the compressive force $P$ in MN. The curves use the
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

## Validation status

The implementation follows the established C03 workflow, but **the
column's new elastoplastic Riks analysis, its selected-mode mesh
imperfection and the smooth material response, midpoint tracking and inertia correction have not yet been executed
in Code_Aster 18.1.8**.

Confirm supported behavior-law options, true yielding, correct load
factor and geometric response, global MUMPS negative counts and
imperfection amplitude from the generated metadata before drawing
stability conclusions. A perfectly symmetric equilibrium branch may
persist numerically past a bifurcation; the inertia diagnostic alone
does not perform branch switching.
