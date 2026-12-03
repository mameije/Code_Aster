# HEB 200 — COQUE_3D column verification

## Ensayo independiente de torsion elastica para medir J

Se mantiene la malla de tres placas y las **mismas condiciones de borde**
que en LA/LBA: referencias de las secciones extremas A y B, seccion
central M con `DRX=0` y anclaje axial `ANCHOR_M`. No se aplica compresion.

Se aplican momentos concentrados **iguales y opuestos** alrededor del eje X
en los nodos de referencia `REF_A` y `REF_B`. Dichos nodos son nodos
reales de `COQUE_3D`, vinculados a las secciones transversales mediante
`LIAISON_DDL` en el plano YZ. Las componentes `MX` y `DRX` son conjugadas
en trabajo virtual; el alabeo axial permanece libre.

~~~python
torsion=AFFE_CHAR_MECA(MODELE=model,FORCE_NODALE=(
    _F(GROUP_NO="REF_A",MX=+T),
    _F(GROUP_NO="REF_B",MX=-T),
))
~~~

El momento nominal es `torsion_test.torque_MNm=0.0001` (MN·m).
Se extraen `DRX` en ambas referencias mediante `POST_RELEVE_T` y
se calcula:

$
\begin{array}{rl}
G&=\dfrac{E}{2(1+\nu)}\\[6pt]
J_{\mathrm{MEF}}&=\dfrac{TL}{G|\theta_B-\theta_A|}\\[8pt]
J_{\mathrm{SV}}&\approx\dfrac13[2bt_f^3+(h-t_f)t_w^3]
\end{array}
$

`J_MEF` es una **rigidez torsional equivalente de este ensayo**, no una
medida independiente de la distribucion de tensiones por espesor. Una
diferencia con `J_SV` puede provenir de deformacion distorsional,
restricciones, cinemática del elemento o discretizacion. El ensayo no
identifica por si solo la causa; observar el campo deformado y refinar
la malla transversal son verificaciones posteriores.

Desde `Columns/InelasticBuckling`:

~~~bash
python3 run.py --stage torsion --mesh-index 2
~~~

El resultado se guarda exclusivamente en `results/torsion/M02/`:
`Column_TORSION_J.csv` (giros, J y error relativo) y
`Column_TORSION.med` (desplazamientos para ParaView).
LA/LBA permanece separado en `results/lba/Mxx/`.

**Estado:** implementación propuesta y operadores documentados revisados.
La preparacion efectiva de casos y la ejecucion de Code_Aster 18
estan pendientes de prueba en el equipo del usuario.


**Status:** standalone elastic LA/LBA example prepared. **Not yet run with Code_Aster 18.1.8.** The first solver run and eigenvector inspection are required before accepting the model.

The file organization follows the small, reproducible examples in **CodeAster-Verification**. The LA/LBA structural operators follow **Viento**. There are no cluster scripts, external campaigns, KC supervisors or automatic stopping rules.

## Structural model

- HEB 200 approximated by three plates, longitudinal axis **X**, explicitly specified length **2.53244823389878 m**.
- Three connected **COQUE_3D** midsurfaces, one for each flange and one for the web, with shared interface nodes.
- **QUAD9** elements; flange thickness **15 mm**, web thickness **9 mm**.
- The four rolled-profile fillets are **omitted**. This is a simplified three-plate HEB approximation, **not** the exact rolled cross-section.
- Las secciones **A, B y M (x=L/2)** son rígidas únicamente en su plano `YZ`, mediante `LIAISON_DDL`; no se usa `LIAISON_SOLIDE`. En `REF_A` y `REF_B` se fija solamente `DY=DZ=0`; en `REF_M` se fija `DRX=0` y en un único nodo físico `ANCHOR_M` de la sección central se fija `DX=0`.
- El **alabeo axial es libre por defecto** en ambos extremos. La carga axial se aplica en las seis líneas de borde `SEG3` mediante `FORCE_ARETE`, distribuida proporcionalmente a los espesores; no se impone ninguna ecuación de `DX` medio.
- Elastic material **E = 200000 MN/m²**, Poisson ratio **0.30**; units **MN–m–s**.

## Condiciones de borde y alabeo

El eje longitudinal es **X** y las coordenadas de la seccion son **Y, Z**. En cada extremo se usa el nodo existente de la malla situado en `(y,z)=(0,0)` como referencia. Las relaciones lineales de compatibilidad son:

$$
\begin{array}{rl}
u_{y,i}&=u_{y,R}-z_i\theta_{x,R}\\[6pt]
u_{z,i}&=u_{z,R}+y_i\theta_{x,R}
\end{array}
$$

Por defecto, **no se acoplan los desplazamientos longitudinales** de los nodos de los bordes. Se permite que \(u_{x,i}\) varíe sobre cada sección y, por tanto, que la sección alabee. La única restricción axial puntual es \(DX=0\) en `ANCHOR_M`, un nodo físico del alma en \(x=L/2\), distinto de `REF_M`; así se elimina la traslación rígida longitudinal sin imponer desplazamiento axial nulo al nodo de referencia central ni al resto de la sección.

### Referencia torsional central

La malla incluye una sección en `x=L/2` para todas las discretizaciones axiales actuales (10, 20, 40 y 80 elementos). En el centro del alma se identifica el nodo `REF_M=(L/2,0,0)`, perteneciente a `MID_SECTION`. El nodo de anclaje axial `ANCHOR_M=(L/2,0,z_f/n_z)` también pertenece a esa sección, pero es distinto de `REF_M`.

Los desplazamientos `DY` y `DZ` de **todos** los nodos de la sección `MID_SECTION` se relacionan con `REF_M` mediante las mismas ecuaciones de sección rígida en el plano que se emplean en A y B. El apoyo `DRX=0` se aplica **solo** a `REF_M`; `DRX` de A y B queda libre, y `DY`, `DZ` de `REF_M` no se restringen. Los desplazamientos `DX` de los nodos centrales son libres salvo en `ANCHOR_M`, donde se fija `DX=0`; el resto de la sección puede alabear.

Este dispositivo de referencia central no es neutro frente a las deformaciones locales: idealiza una sección indeformable en el plano `YZ` en mitad de la columna. Es adecuado para comprobar inicialmente la primera forma torsional global antisimétrica, pero las cargas críticas y los modos locales deberán compararse con una formulación que no imponga esa rigidez intermedia.

**Recursos de cálculo:** `ncpus=1`, `mpi_nbcpu=4` (cuatro procesos MPI).

### Carga axial distribuida

Los bordes de las dos alas y del alma se discretizan con elementos **SEG3** conectados a los **QUAD9** del modelo `COQUE_3D`. Para una compresión de referencia \(P\) y sección de tres placas:

$$
\begin{array}{rl}
A&=2bt_f+(h-t_f)t_w\\[4pt]
q_{\mathrm{ala}}&=\dfrac{Pt_f}{A}\\[4pt]
q_{\mathrm{alma}}&=\dfrac{Pt_w}{A}
\end{array}
$$

Mediante `FORCE_ARETE` se aplican las intensidades \(+q\) en A y \(-q\) en B. Las resultantes son respectivamente \(+P\) y \(-P\), sin carga puntual ni vinculación axial adicional. Los grupos de borde son `ALA_SUP_A`, `ALA_INF_A`, `ALMA_A` y sus equivalentes terminados en `_B`.

Si se activa la restriccion de alabeo, la ecuacion axial en ese extremo se sustituye por la condicion de seccion plana:

$$
u_{x,i}=u_{x,R}+z_i\theta_{y,R}-y_i\theta_{z,R}.
$$

Para controlar ambos extremos independientemente:

~~~json
"boundary_conditions": {
  "restrain_warping_at_a": false,
  "restrain_warping_at_b": false
}
~~~

Restricciones: `REF_A: DY=DZ=0`; `REF_B: DY=DZ=0`; `REF_M: DRX=0` (con `x=L/2`); `ANCHOR_M: DX=0`. Los dos extremos pueden girar alrededor del eje longitudinal. El giro generalizado `DRX` de `REF_M` participa en los vínculos de la sección central, por lo que allí se impone giro torsional nulo, sin restringir traslaciones transversales. Los desplazamientos longitudinales individuales no se acoplan en A, B ni M por defecto.

**Nota de estabilidad:** `DX=0` en el nodo físico `ANCHOR_M` elimina la traslación axial rígida y `DRX=0` en `REF_M` fija la referencia torsional en `x=L/2`. La sección central se hace indeformable **en su plano** mediante ecuaciones multipunto; **esto agrega rigidez transversal local y puede alterar modos distorsionales y locales**. El giro torsional nulo en el centro es compatible con una primera forma global antisimétrica, pero **no impone por sí mismo simetría de todas las deformadas** ni constituye una mera normalización algebraica del espectro de cáscara. Se deben verificar nuevamente los modos, las tensiones LA y la convergencia con la malla. Para giros finitos habrá que revisar la formulación lineal de los vínculos.

The column length is specified directly as `geometry.length_m` in `parameters.json`. The initial value preserves the physical length used in the previous version, but **no tabulated section properties or slenderness are needed to calculate it**. The area and inertias of the simplified three-plate section are calculated from the geometric dimensions and are used as analytical references for Euler buckling.

## Analytical checks

Let b be the flange width, h the overall depth, tf the flange thickness, tw the web thickness, hw=h−tf the distance between flange midsurfaces, and zf=hw/2.

$$
\begin{array}{rl}
A_s&=2bt_f+h_wt_w\\[6pt]
I_{y,s}&=2\left(bt_fz_f^2+\dfrac{bt_f^3}{12}\right)+\dfrac{t_wh_w^3}{12}\\[8pt]
I_{z,s}&=\dfrac{2t_fb^3}{12}+\dfrac{h_wt_w^3}{12}
\end{array}
$$

The corresponding Euler benchmarks are

$$
P_{E,i}=\dfrac{\pi^2EI_{i,s}}{L^2}.
$$

For the initial geometry, **A_s=0.007665 m²**, **Iy,s=5.619871875×10⁻⁵ m⁴**, **Iz,s=2.001123875×10⁻⁵ m⁴**. These give approximately **6.15918 MN** (weak axis) and **17.29717 MN** (strong axis).

**The first LBA eigenvalue is not assumed to be an Euler bending mode.** Interpret modes from their eigenvectors in ParaView and then compare the relevant flexural modes against Euler.

## Parameters and meshes

All inputs are in **parameters.json**. The physical length is an independent geometric input:

~~~json
"geometry": {
  "profile": "HEB 200",
  "length_m": 2.53244823389878,
  "width_m": 0.2,
  "height_m": 0.2,
  "flange_thickness_m": 0.015,
  "web_thickness_m": 0.009,
  "end_conditions": "pinned-pinned with in-plane rigid end and midspan sections"
}
~~~

The mesh settings are grouped separately:

~~~json
"mesh": {
  "axial_elements": [10, 20, 40, 80],
  "flange_width_elements": 4,
  "web_height_elements": 4
},
"lba_num_modes": 12
~~~

All three mesh discretization settings are grouped in `mesh`. The `axial_elements` list controls the **longitudinal subdivisions** for M01–M04. M01 contains **10 longitudinal divisions**, 4 divisions across each flange and 4 along the web: **120 QUAD9 elements**. Increase these numbers independently to study mesh convergence.

The modal extraction uses **CALC_MODES / PLUS_PETITE / NMAX_CHAR_CRIT** to request eigenvalues directly. No spectral search range is required. Repeated or closely spaced eigenvalues must still be checked numerically.

## Commands

Run from **Columns/InelasticBuckling/**:

~~~bash
# Prepare inputs without Code_Aster
python3 run.py --stage lba --mesh-index 1 --prepare-only

# Execute M01 LA/LBA
python3 run.py --stage lba --mesh-index 1

# Execute all configured mesh densities
python3 run.py --stage lba
~~~

Each case is isolated in **results/lba/Mxx/**. It has shell.mail, case.json, mesh.json, Column_LA_LBA.comm, Column_LA_LBA.export and, after a successful solver run, Column_LA.med, Column_LBA.med, Column_LBA_modes.csv and solver diagnostics.

`Column_LA.med` guarda los desplazamientos `DEPL` y las tensiones `SIGM_ELNO` del estado LA en tres niveles del espesor: `LA_INF_SIGM`, `LA_MOY_SIGM` y `LA_SUP_SIGM`. Se utiliza `CALC_CHAMP(CONTRAINTE=('SIGM_ELNO',))` seguido de `POST_CHAMP(EXTR_COQUE=...)`, como en `Viento/TanqueViento_GNIA_Riks.comm`, porque `IMPR_RESU` no admite exportar directamente los subpuntos `SIEF_ELGA` de `COQUE_3D/QUAD9` al formato MED (`SP_SHELL/QU9`). Las tensiones `SIGM_ELNO` son **extrapoladas a los nodos**, no valores originales en puntos de Gauss; `INF` y `SUP` dependen de la orientacion local de cada placa. En LA, para `P_ref=1 MN`, la compresion axial nominal es `-P_ref/A=-130.463 MN/m²`; verificar su distribucion en alas y alma, teniendo en cuenta los ejes locales y los efectos de borde. El campo original `SIEF_ELGA` se conserva para `RIGI_GEOM` sin modificaciones y el procedimiento de LBA no cambia.

Re-running a mesh removes its Mxx directory. When working under a Windows-mounted directory in WSL, close ParaView files loaded from that directory beforehand.

## Later analyses — not implemented yet

Use the same shell geometry and conditions for **Column_GNA_Riks.comm**, **Column_GNIA_Riks.comm** and **Column_GMNIA_Riks.comm**. The implementation should follow the concise **C03 Verification** workflow, not the multi-machine infrastructure of Viento.

The future nonlinear trajectory will record **MUMPS negative pivots**, their Lagrange-multiplier baseline and the count associated with each converged state, as in Verification C03.

**Validación pendiente:** la nueva formulación con bordes SEG3, fuerzas distribuidas y vínculos en el plano debe ejecutarse en Code_Aster 18.1.8. Hasta entonces no se dan por validadas las tensiones de compresión LA, las restricciones multipunto ni los modos LBA.
