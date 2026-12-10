# Independent elastic torsion test — equivalent Saint-Venant J

This is a **separate static test with applied end torques**. It is not
an axial compression or buckling calculation. Its only purpose is to
measure an equivalent torsional rigidity and compare it with a
thin-wall Saint-Venant reference.

## Model and parameters

The model uses three conforming longitudinal `COQUE_3D / QUAD9`
midsurfaces (`FLANGE_TOP`, `WEB`, `FLANGE_BOTTOM`).
There are **no physical transverse end plates** in this test.
The three-plate I-section geometry and elastic material are defined
in the shared **`parameters.json`**. The solver input for this test
is generated independently and contains only the quantities needed by
`Column_TORSION.comm`.

Initial data: `L=2.53244823389878 m`, `b=h=0.2 m`,
`t_f=0.015 m`, `t_w=0.009 m`,
`E=200000 MN/m²`, `nu=0.3`. Units: MN–m–s.

The same `mesh.element_sizes_m` list selects the target QUAD9
element size in all longitudinal and transverse directions.
For each size, the mesher derives `nx=ceil(L/size)`,
`ny=ceil(b/size)` and `nz=ceil((h-t_f)/size)`, with a minimum
of two elements per direction. This test uses only the longitudinal
shells; **no transverse end-plate elements are created**.

## Torque distribution and boundary conditions

A concentrated torque cannot be treated as a uniform applied torque
on an individual shell node without a kinematic load-distribution
mechanism. For this test, **only end sections A and B** receive
in-plane `LIAISON_DDL` equations. These idealized end-section
kinematic ties act as torque distributors (diaphragm-like constraints).
No ties are imposed at midspan or along the column length.

For every end-section node `i` with coordinates `(y_i,z_i)`
relative to the reference node `R`, the constraints are:

```math
\begin{array}{rl}
u_{y,i}&=u_{y,R}-z_i\theta_{x,R}\\[4pt]
u_{z,i}&=u_{z,R}+y_i\theta_{x,R}
\end{array}
```

The axial displacement `u_x` is **not coupled** to the reference
rotation. Axial warping is not restricted by a planarity relation.

The reference-node boundary conditions in this proposed fixture are:

| Group | Prescribed degrees of freedom |
| --- | --- |
| `REF_A` | `DX=DY=DZ=DRX=0` |
| `REF_B` | `DY=DZ=0` |

There is no `REF_M` support or midspan kinematic tie.

`Column_TORSION.comm` applies equal and opposite end torques:

```python
torsion=AFFE_CHAR_MECA(MODELE=model,FORCE_NODALE=(
    _F(GROUP_NO="REF_A",MX=+T),
    _F(GROUP_NO="REF_B",MX=-T),
))
```

The initial torque is `T=0.0001 MN.m`; it is configured in the `torsion_test` section
of `parameters.json`. The end-section constraints distribute
the torques; no axial compression is applied.

## Evaluation of J

The calculation extracts the rotational degree of freedom `DRX`
at each physical reference node and defines

```math
\begin{array}{rl}
G&=\dfrac{E}{2(1+\nu)}\\[6pt]
\Delta\theta&=\theta_B-\theta_A\\[6pt]
J_{\mathrm{FE}}&=\dfrac{TL}{G|\Delta\theta|}\\[6pt]
J_{\mathrm{SV}}&\approx\dfrac{1}{3}\left[2bt_f^3+(h-t_f)t_w^3\right]
\end{array}
```

The output CSV retains the existing field name `J_MEF_m4`.
The FE value is a test-dependent equivalent stiffness; it can be
affected by mesh resolution, cross-sectional distortion, and end
constraints. It is not an independent direct measurement of
the three-dimensional through-thickness stress distribution.

## Commands and results

From `Columns/ElastoplasticBuckling/`:

```bash
# Prepare inputs without running the solver
python3 run.py --stage torsion --mesh-index 2 --prepare-only

# Run the independent torsion test
python3 run.py --stage torsion --mesh-index 2
```

Inputs and outputs are located only in `results/torsion/Mxx/`.
The main results are `Column_TORSION_J.csv` and
`Column_TORSION.med`.

**Verification remains pending.** The support and torque-distribution
fixture in this revision differs from the original midspan-restrained
test. Compare the deformation field and recalculated J against the
analytical reference, not against previous results as if their
boundary conditions were identical.
