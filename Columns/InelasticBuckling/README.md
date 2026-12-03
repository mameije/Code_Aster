# Axial compression and linear buckling of an idealized HEB 200 column

This example performs **only linear elastic axial compression (LA)** and
**linearized bifurcation analysis (LBA)**. All physical loading is axial;
no other analysis or loading fixture is configured by this driver.

## Structure and mesh

- Longitudinal axis: X. The YZ plane contains the I-section.
- Length: `L=2.53244823389878 m`, between end sections A (`x=0`) and
  B (`x=L`). No axial extensions are used.
- Three conforming longitudinal `COQUE_3D / QUAD9` midsurfaces:
  `FLANGE_TOP`, `WEB`, `FLANGE_BOTTOM`.
- Flange width `b=0.2 m`, section depth `h=0.2 m`,
  flange thickness `t_f=0.015 m`, web thickness `t_w=0.009 m`.
  Rolled-section fillets are not represented.
- Two conforming transverse **elastic end plates**, `END_PLATE_A`
  and `END_PLATE_B`. Their midsurfaces are in the YZ plane and
  intersect the three longitudinal plates through shared nodes.
- End-plate thickness is `t_end = t_w * end_plate_thickness_ratio_to_web`.
  The initial ratio is **0.5**, or **4.5 mm**. This is a deformable
  shell plate, not a rigid kinematic constraint.
- The element material is linear elastic with `E=200000 MN/m²`,
  `nu=0.3`, using MN–m–s units.

The end-plate shell characteristics are assigned separately in
`Column_LA_LBA.comm`, with `VECTEUR=(0.,1.,0.)` tangent to their YZ plane.

## Boundary conditions

Only the following two physical reference-node groups receive prescribed
degrees of freedom:

| Group | Location | Prescribed DOFs |
| --- | --- | --- |
| `REF_A` | `(0,0,0)` | `DX=DY=DZ=DRX=0` |
| `REF_B` | `(L,0,0)` | `DY=DZ=0` |

The references are actual mesh nodes at the centers of the end-web edges.
There are **no other nodal restraints and no multipoint constraints**.
The end plates provide finite shell stiffness; they do not enforce
a completely rigid cross section.

## Axial loading and LA/LBA

The reference compression `P_ref=1 MN` acts through the six
`SEG3` groups along the ends of the **longitudinal plates**.
The transverse end plates do not receive direct `FORCE_ARETE` loads.

For the three-plate idealization:

\[
\begin{array}{rl}
A&=2bt_f+(h-t_f)t_w\\[4pt]
q_{\mathrm{flange}}&=\dfrac{P_{\mathrm{ref}}t_f}{A}\\[4pt]
q_{\mathrm{web}}&=\dfrac{P_{\mathrm{ref}}t_w}{A}
\end{array}
\]

The edge-traction groups are `TOP_FLANGE_A/B`, `WEB_EDGE_A/B`, and
`BOTTOM_FLANGE_A/B`. Each A group receives positive `FX`, and each
B group receives negative `FX`, giving axial resultants `+P_ref`
and `-P_ref`, respectively.

`Column_LA_LBA.comm` performs `MECA_STATIQUE` to calculate the
actual pre-buckling stresses. The `SIEF_ELGA` field supplies
`RIGI_GEOM`, and `CALC_MODES(TYPE_RESU="MODE_FLAMB",
OPTION="PLUS_PETITE")` extracts the lowest eigenvalues.

`Column_LA.med` contains displacements and the nodally extrapolated
shell stress fields `LA_INF_SIGM`, `LA_MOY_SIGM`, and
`LA_SUP_SIGM`, produced using `CALC_CHAMP` and `POST_CHAMP`.
The geometric stiffness uses the integration-point stress field, not
these visualization fields. `Column_LBA.med` contains modal shapes.
`Column_LBA_modes.csv` contains the critical load factors and
the corresponding loads in MN.

For reference, the nominal axial stress is
`-P_ref/A=-130.463 MN/m²`; it need not be uniform near supports
and intersections.

## Analytical references

The idealized three-plate section, with `h_w=h-t_f` and
`z_f=h_w/2`, has

\[
\begin{array}{rl}
A_s&=2bt_f+h_wt_w\\[6pt]
I_{y,s}&=2\left(bt_fz_f^2+\dfrac{bt_f^3}{12}\right)+\dfrac{t_wh_w^3}{12}\\[8pt]
I_{z,s}&=\dfrac{2t_fb^3}{12}+\dfrac{h_wt_w^3}{12}
\end{array}
\]

The Euler comparison loads for pinned ends are

\[
P_{E,i}=\frac{\pi^2EI_{i,s}}{L^2}.
\]

Their initial values are **6.15918 MN** (weak-axis bending) and
**17.29717 MN** (strong-axis bending). They are analytical benchmarks,
not guaranteed eigenvalues for the deformable end-plated shell model.
Identify each numerical mode from its eigenvector before comparing it
with a reference solution.

## Parameters and meshes

All inputs for this analysis are contained in **`parameters.json`**.
The mesh uses `axial_elements=[10,20,40,80]` and four
transverse elements per flange and in the web.

| Mesh | Longitudinal QUAD9 | End-plate QUAD9 | Total QUAD9 |
| --- | ---: | ---: | ---: |
| M01 | 120 | 32 | 152 |
| M02 | 240 | 32 | 272 |
| M03 | 480 | 32 | 512 |
| M04 | 960 | 32 | 992 |

The number of requested buckling modes is `lba_num_modes=12`.
The resources are configured with `ncpus=1` and `mpi_nbcpu=4`.

## Commands

Run from `Columns/InelasticBuckling/`:

```bash
# Generate M02 inputs without running the solver
python3 run.py --mesh-index 2 --prepare-only

# Run M02 compression and linear buckling
python3 run.py --mesh-index 2

# Run every configured mesh density
python3 run.py
```

Results are written exclusively to `results/lba/Mxx/`.
Each execution recreates the selected result directory.
Close files opened in ParaView before recreating a result directory.

## Verification status

The changed end-plate and support model must be executed and verified
with Code_Aster. Inspect end-plate connectivity, the LA stress
distribution, possible local end modes, and the first global buckling
eigenvectors. No Code_Aster result is asserted by this document.
