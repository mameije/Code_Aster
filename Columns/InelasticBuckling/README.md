# HEB 200 column — elastic multifiber verification

**Scope:** exclusively a **POU_D_EM** multifiber beam model. The former **POU_D_E** elastic LBA, its modal postprocessing, and the separate analytical nonlinear-material preflight are not part of this example.

**Status:** Code_Aster 18.1.8 input prepared, but the elastic multifiber solver run has **not** been verified yet. Units: **MN–m–s**.

## Geometry

A straight HEB 200 is discretized with SEG2 elements along global X. Its independent tabulated properties are:

| Property | Value |
| --- | ---: |
| A | 0.007808 m² |
| Iy | 5.696e-5 m⁴ |
| Iz | 2.003e-5 m⁴ |
| Jx, Saint-Venant | 5.959e-7 m⁴ |
| E | 200000 MN/m² |
| Nu | 0.30 |
| Weak-axis slenderness | 50 |

The column length is defined by

$$
\begin{array}{rl}
r&=\sqrt{\dfrac{I_{\mathrm{weak}}}{A}}\\[6pt]
L&=\dfrac{\lambda r}{K}
\end{array}
$$

with K=1 and L approximately 2.53245 m.

END_A restrains DX, DY, DZ and DRX; END_B restrains DY and DZ. The bending rotations are free at both ends, and DX is free at END_B.

## Increase the number of fibers

The parametric cross-section is defined in the **fiber_section** block of **parameters.json**. It contains width, height, flange/web thicknesses, root radius, and four mesh controls:

~~~json
"flange_width_subdivisions": 10,
"flange_thickness_subdivisions": 3,
"web_height_subdivisions": 16,
"fillet_bands": 8
~~~

Each rectangular subdivision contributes four Gauss fibers; each circular-root band contributes eight. The total fiber count is

$$
N_f=8n_{\mathrm{fw}}n_{\mathrm{ft}}+8n_{\mathrm{web}}+32n_{\mathrm{fillet}}.
$$

The default is **624 fibers**. For example, increasing the controls to **20, 3, 32, 16** gives **1248 fibers**. No Python or Code_Aster source editing is needed.

The cross-section quadrature computes

$$
\begin{array}{rl}
A_f&=\displaystyle\sum_kA_k\\[7pt]
I_{y,f}&=\displaystyle\sum_kA_kz_k^2\\[7pt]
I_{z,f}&=\displaystyle\sum_kA_ky_k^2\\[7pt]
S_y&=\displaystyle\sum_kA_ky_k\\[7pt]
S_z&=\displaystyle\sum_kA_kz_k
\end{array}
$$

and checks the area, inertias and first moments against the reference section. For 624 fibers the differences are approximately **+0.000382% (A)**, **+0.001894% (Iy)** and **+0.018174% (Iz)**. All fiber positions and areas are exported in **section_fibers.csv**.

## Increase the number of beam elements

A separate list directly controls the **exact number of longitudinal SEG2 elements**:

~~~json
"mesh_element_counts": [10, 20, 40, 80]
~~~

Use **--mesh-index 1** for 10 elements, index 2 for 20, and so on; edit or extend the array for further refinement. Increasing the longitudinal number of elements does not change the integration fibers in each section, and vice versa.

## Material choice and elastic tests

The material block currently specifies:

~~~json
"material": {
  "selected": "elastic",
  "E_MN_m2": 200000,
  "nu": 0.3
}
~~~

The elastic law is implemented using **DEFI_COMPOR / MULTIFIBRE / ELAS** and **STAT_NON_LINE**, with **GROT_GDEP**. A nonelastic selection raises an explicit error until an elastoplastic material law has been implemented and validated.

Three small-load cases use the same supports and section:

| Case | Applied load at END_B | Measured DOF | Small-deformation reference |
| --- | --- | --- | --- |
| axial | FX = -0.01 MN | DX | \(P_aL/(EA_f)\) |
| bending_y | MY = +0.001 MN·m | DRY | \(M_yL/(3EI_{y,f})\) |
| bending_z | MZ = +0.001 MN·m | DRZ | \(M_zL/(3EI_{z,f})\) |

For bending, the load is a **single end moment** acting on the simply-supported beam, not constant curvature. With GROT_GDEP enabled, the numerical results should approach the linear-elastic references as the applied loads decrease.

## Run

From **Columns/InelasticBuckling/**:

~~~bash
python3 run.py --stage fiber --material elastic --mesh-index 1 --prepare-only
python3 run.py --stage fiber --material elastic --mesh-index 1
python3 run.py --stage fiber --material elastic
~~~

The first command only prepares M01; the second runs three independent Code_Aster elastic checks; the third runs every configured longitudinal mesh. Omit **--material** to use the selected JSON material, or supply **--aster COMMAND** for a different Code_Aster launcher.

Output is written under **results/fiber/Mxx/**: the subdirectories **axial**, **bending_y** and **bending_z** contain the individual results, and a completed run writes **validation.csv**. Preparing a mesh replaces that Mxx result directory; close ParaView files from it before rerunning on WSL-mounted Windows disks.

## Verification boundary and next steps

The quadrature and files for the three elastic tests are prepared. **Code_Aster execution, convergence, MED output and numerical displacements have not yet been checked on the actual solver.** The model does not yet solve an elastic bifurcation eigenproblem, postbuckling or plasticity. Those are later stages of the **same multifiber model**, not reasons to reintroduce a POU_D_E model.

**Torsion caution:** the open-section warping of HEB 200 is not captured automatically by adding longitudinal fibers. The independent Saint-Venant constant Jx does not replace a restrained-warping formulation.
