# HEB 200 — COQUE_3D column verification

**Status:** standalone elastic LA/LBA example prepared. **Not yet run with Code_Aster 18.1.8.** The first solver run and eigenvector inspection are required before accepting the model.

The file organization follows the small, reproducible examples in **CodeAster-Verification**. The LA/LBA structural operators follow **Viento**. There are no cluster scripts, external campaigns, KC supervisors or automatic stopping rules.

## Structural model

- HEB 200 approximated by three plates, longitudinal axis **X**, explicitly specified length **2.53244823389878 m**.
- Three connected **COQUE_3D** midsurfaces, one for each flange and one for the web, with shared interface nodes.
- **QUAD9** elements; flange thickness **15 mm**, web thickness **9 mm**.
- The four rolled-profile fillets are **omitted**. This is a simplified three-plate HEB approximation, **not** the exact rolled cross-section.
- Each end section is **rigid only within its YZ plane**, using explicit **LIAISON_DDL** equations relative to its centroidal reference node. No LIAISON_SOLIDE is used. END_A fixes only DX, DY, DZ; END_B fixes only DY and DZ.
- **Axial warping is free by default at both ends**, and may be suppressed independently using two booleans in parameters.json. The axial reference-node load is distributed through one area-weighted mean-DX constraint per end, without making all DX displacements equal.
- Elastic material **E = 200000 MN/m²**, Poisson ratio **0.30**; units **MN–m–s**.

## Condiciones de borde y alabeo

El eje longitudinal es **X** y las coordenadas de la seccion son **Y, Z**. En cada extremo se usa el nodo existente de la malla situado en `(y,z)=(0,0)` como referencia. Las relaciones lineales de compatibilidad son:

$$
\begin{array}{rl}
u_{y,i}&=u_{y,R}-z_i\theta_{x,R}\\[6pt]
u_{z,i}&=u_{z,R}+y_i\theta_{x,R}
\end{array}
$$

Por defecto, las fibras de la seccion **no** tienen la condicion `u_{x,i}=u_{x,R}`: pueden alabear. Para transferir la fuerza axial aplicada en `REF_B` sin concentrarla en un nodo, se utiliza **solo una ecuacion** de promedio axial ponderado por area:

$$
u_{x,R}=\sum_iw_i u_{x,i},\qquad\sum_iw_i=1.
$$

Los pesos `w_i` se obtienen por integracion Simpson de las lineas de alas y alma con sus respectivos espesores. Esta condicion identifica el desplazamiento axial medio con el desplazamiento de referencia, **no** impone alabeo nulo.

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

Las restricciones sobre los nodos de referencia son: `REF_A: DX=DY=DZ=0`, `REF_B: DY=DZ=0`; **no** se impone `DRX` en ningun extremo.

**Advertencia de estabilidad:** al dejar libres los dos giros torsionales de referencia, subsiste un movimiento rigido alrededor de X. La matriz LA puede resultar singular; no se agrego ninguna restriccion extra que no haya sido solicitada. Antes de aceptar un nuevo resultado LBA habra que decidir como eliminar solo ese modo rigido sin alterar el comportamiento de torsion que se quiere estudiar. Las relaciones de borde son lineales y necesitaran una revision especifica antes de emplearse con giros geometricamente grandes en GNA/GNIA/GMNIA.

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
  "end_conditions": "pinned-pinned with in-plane rigid end sections"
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

Re-running a mesh removes its Mxx directory. When working under a Windows-mounted directory in WSL, close ParaView files loaded from that directory beforehand.

## Later analyses — not implemented yet

Use the same shell geometry and conditions for **Column_GNA_Riks.comm**, **Column_GNIA_Riks.comm** and **Column_GMNIA_Riks.comm**. The implementation should follow the concise **C03 Verification** workflow, not the multi-machine infrastructure of Viento.

The future nonlinear trajectory will record **MUMPS negative pivots**, their Lagrange-multiplier baseline and the count associated with each converged state, as in Verification C03.

**Validation boundary:** the Python generator and input preparation can be checked without Code_Aster. The new COQUE_3D LA/LBA, its boundary multipoint constraints, modes and MED outputs have **not yet been solver-validated**.
