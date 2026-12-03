# HEB 200 — COQUE_3D column verification

## Ensayo independiente de torsion elastica para medir J

El ensayo de torsion es **independiente** de LA/LBA. Para transmitir
los momentos concentrados a las secciones, vincula los desplazamientos
en su plano mediante `LIAISON_DDL` en A, B y M; el apoyo del ensayo
incluye `REF_M: DX=DRX=0` en `x=L/2`. Esta condicion de borde
**no se traslada** al modelo LA/LBA. No se aplica compresion axial.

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

**Estado del ensayo de torsion:** se conserva su formulacion propia
para medir `J_MEF`. No se modifica su aplicacion de par ni sus
restricciones en esta PR. Como sus condiciones de borde son diferentes,
la rigidez torsional equivalente no debe interpretarse directamente
como la del modelo LA/LBA.

**Estado LA/LBA:** variante nueva con tres placas longitudinales y
restricciones nodales en A y B. Se retiraron los cierres transversales,
las prolongaciones y las restricciones de la seccion media. Su campo
LA, espectro LBA y modos deben verificarse mediante una nueva ejecucion.

The file organization follows the small, reproducible examples in **CodeAster-Verification**. The LA/LBA structural operators follow **Viento**. There are no cluster scripts, external campaigns, KC supervisors or automatic stopping rules.

## Modelo estructural

- Seccion **HEB 200 idealizada por tres placas longitudinales conectadas**: ala superior, alma y ala inferior; eje longitudinal **X**.
- Longitud fisica **L=2.53244823389878 m**, con extremos `x=0` y `x=L`; sin prolongaciones.
- Tres superficies medias `COQUE_3D`, con nodos compartidos en las intersecciones de alas y alma. No se agregan chapas de cierre transversales.
- Elementos **QUAD9**; espesor de alas **15 mm**, espesor de alma **9 mm**.
- No se incluyen los cuatro radios de acuerdo del perfil laminado; no es la seccion laminada exacta.
- En **LA/LBA** no se imponen relaciones cinematicas multipunto (`LIAISON_DDL` ni `LIAISON_SOLIDE`). Las restricciones se aplican exclusivamente a los grupos nodales detallados debajo.
- Material elastico: **E=200000 MN/m²**, **ν=0.30**; unidades **MN–m–s**.

## Condiciones de borde LA/LBA

El eje longitudinal es **X**, con **Y** y **Z** en el plano de la seccion.
Los nodos `REF_A=(0,0,0)` y `REF_B=(L,0,0)` son nodos fisicos
del alma, en el centro geometrico de las secciones extremas.

| Grupo nodal | Posicion | Restricciones |
| --- | --- | --- |
| `REF_A` | `(0,0,0)` | `DX=0, DY=0, DZ=0` |
| `FLANGES_A` | Ambos bordes de ala en `x=0` | `DZ=0` |
| `WEB_A` | Borde del alma en `x=0` (sin `REF_A`) | `DY=0` |
| `REF_B` | `(L,0,0)` | `DY=0, DZ=0` |
| `FLANGES_B` | Ambos bordes de ala en `x=L` | `DZ=0` |
| `WEB_B` | Borde del alma en `x=L` (sin `REF_B`) | `DY=0` |
| `MID_SECTION` | `x=L/2` | **Ninguna** |

Los grupos `FLANGES_A` y `FLANGES_B` contienen cada uno **18 nodos**:
nueve por ala, incluidos los nodos intermedios `QUAD9`.
Los grupos `WEB_A` y `WEB_B` contienen cada uno **8 nodos**:
el alma tiene nueve nodos sobre su borde `SEG3`, pero se excluye
expresamente el nodo central `REF_A` o `REF_B` para que el mismo
`DY=0` no se asigne en dos factores `DDL_IMPO` distintos.

Estas condiciones restringen los desplazamientos normales de las
superficies medias en los bordes transversales de A y B, pero no
prescriben los desplazamientos axiales de todos los nodos ni sus giros.

El desplazamiento `DX` de `REF_A` establece el origen axial.
Las restricciones transversales de `REF_B` impiden el giro rigido
global alrededor de los ejes **Y** y **Z**. Las condiciones normales
`DZ=0` en los bordes de alas y `DY=0` en los bordes del alma
tambien eliminan el movimiento rigido alrededor de **X**.
Las restricciones distribuidas pueden afectar el alabeo y la
contraccion transversal por Poisson cerca de los extremos.
**No se fija ningun grado de libertad en el centro de la columna.**
El nodo `REF_M` puede mantenerse en los metadatos de malla para el
ensayo de torsion, pero no participa en `DDL_IMPO` de LA/LBA.

**Recursos:** `ncpus=1`, `mpi_nbcpu=4`.

### Carga axial distribuida

Los bordes de las dos alas y del alma se discretizan con elementos **SEG3** conectados a los **QUAD9** del modelo `COQUE_3D`. Para una compresión de referencia \(P\) y sección de tres placas:

$$
\begin{array}{rl}
A&=2bt_f+(h-t_f)t_w\\[4pt]
q_{\mathrm{ala}}&=\dfrac{Pt_f}{A}\\[4pt]
q_{\mathrm{alma}}&=\dfrac{Pt_w}{A}
\end{array}
$$

Mediante `FORCE_ARETE` se aplican las intensidades \(+q\) en A y \(-q\) en B: A en `x=0` y B en `x=L`. Las resultantes son respectivamente \(+P\) y \(-P\), sin cargas concentradas sobre `REF_A` ni `REF_B`. Los grupos `SEG3` son `ALA_SUP_A`, `ALA_INF_A`, `ALMA_A` y sus equivalentes terminados en `_B`. Estas lineas coinciden con los bordes fisicos de las tres placas longitudinales.

Las opciones `boundary_conditions.restrain_warping_at_a/b`
se mantienen exclusivamente para el ensayo independiente
`Column_TORSION.comm`. LA/LBA no las utiliza.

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
  "web_thickness_m": 0.009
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

La cantidad de elementos axiales entre A y B corresponde a
`[10,20,40,80]` para los modelos M01–M04, respectivamente.
Con cuatro elementos transversales en cada ala y cuatro en el alma,
los totales son **120, 240, 480 y 960 QUAD9**.
Ambas etapas (`lba` y `torsion`) utilizan esta misma malla;
cada etapa conserva su archivo `.comm` y sus condiciones de borde.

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

**Validacion pendiente:** ejecutar el nuevo LA/LBA en Code_Aster 18.1.8,
verificar `FLANGES_A` y los apoyos, comprobar que no haya grados de
libertad rigidos ni modos espurios, examinar el campo previo
`LA_INF_SIGM`, `LA_MOY_SIGM`, `LA_SUP_SIGM` y comparar el
espectro LBA con las variantes anteriores. La compresion axial
nominal de referencia es `-P_ref/A=-130.463 MN/m²`; no debe
presuponerse uniformidad exacta junto a las restricciones.
El ensayo de torsion permanece independiente y sin modificaciones.
