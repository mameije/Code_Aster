# Elastic and elastoplastic buckling of an idealized HEB 200 column

This self-contained study investigates elastic bifurcation and elastic or
elastoplastic equilibrium paths of a shell model of a steel column.

| Document | Scope |
| --- | --- |
| This README | Geometry, supports, LA/LBA, Euler references and reported nonlinear comparisons |
| [RIKS.md](RIKS.md) | Material laws, prescribed single-mode imperfection, arc-length continuation, tangent inertia and Engesser reference |
| [TORSION.md](TORSION.md) | Independent elastic torsion test; verification pending |
| [Installation](../../INSTALLATION.md) | Reference software environment |

The following linear-analysis sections describe **linear elastic axial compression (LA)** and
**linearized bifurcation analysis (LBA)**. The mechanical loading of
this analysis is exclusively axial. The solver commands are kept in
the dedicated `Column_LA_LBA.comm` file.

## Structure and mesh

- Longitudinal axis: X. The YZ plane contains the I-section.
- Length: `L=2.5 m`, between end sections A (`x=0`) and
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

```math
\begin{array}{rl}
A&=2bt_f+(h-t_f)t_w\\[4pt]
q_{\mathrm{flange}}&=\dfrac{P_{\mathrm{ref}}t_f}{A}\\[4pt]
q_{\mathrm{web}}&=\dfrac{P_{\mathrm{ref}}t_w}{A}
\end{array}
```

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

```math
\begin{array}{rl}
A_s&=2bt_f+h_wt_w\\[6pt]
I_{y,s}&=2\left(bt_fz_f^2+\dfrac{bt_f^3}{12}\right)+\dfrac{t_wh_w^3}{12}\\[8pt]
I_{z,s}&=\dfrac{2t_fb^3}{12}+\dfrac{h_wt_w^3}{12}
\end{array}
```

The Euler comparison loads for pinned ends are

```math
P_{E,i}=\frac{\pi^2EI_{i,s}}{L^2}.
```

At the current `L=2.5 m`, these values are **6.32010 MN** (weak-axis)
and **17.74909 MN** (strong-axis). They are analytical benchmarks,
not guaranteed eigenvalues for the deformable end-plated shell model.
Identify each numerical mode from its eigenvector before comparing it
with a reference solution.

## Parameters and automatic mesh sizes

Geometric, material, loading and mesh inputs are configured in
`parameters.json`. One **target element side length**, in metres,
determines *all* subdivisions for each mesh. The initial values are:

```json
"mesh": {
  "element_sizes_m": [0.2, 0.1, 0.05, 0.025]
}
```

For each selected target size $\ell_e$, the generator computes:

```math
\begin{array}{rl}
n_x&=\max\left(2,\left\lceil\dfrac{L}{\ell_e}\right\rceil\right)\\[6pt]
n_y&=\max\left(2,\left\lceil\dfrac{b}{\ell_e}\right\rceil\right)\\[6pt]
n_z&=\max\left(2,\left\lceil\dfrac{h-t_f}{\ell_e}\right\rceil\right)
\end{array}
```

Here $n_x$ is the longitudinal subdivision count, $n_y$ the
subdivision count **across each flange width**, and $n_z$ the count
**over the web height**. The same $n_y$ and $n_z$ define the
rectangular QUAD9 mesh of *both transverse end plates*. Nodes on the
common flange/web/end-plate intersections are shared. The minimum of
two QUAD9 per direction is intentional. Each actual element side
length is less than or equal to the requested target size.

| Model | Target size (m) | $n_x$ | $n_y$ | $n_z$ | Longitudinal QUAD9 | Two end plates | Total |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| M01 | 0.200 | 13 | 2 | 2 | 78 | 8 | 86 |
| M02 | 0.100 | 25 | 2 | 2 | 150 | 8 | 158 |
| M03 | 0.050 | 50 | 4 | 4 | 600 | 32 | 632 |
| M04 | 0.025 | 100 | 8 | 8 | 2400 | 128 | 2528 |

The generator records the **target size, actual subdivision counts,
and actual element dimensions** in the corresponding `mesh.json`.
These are **new mesh definitions**: the labels M01–M04 should not be
treated as identical to meshes from earlier revisions.

The number of requested buckling modes is `lba_num_modes=12`.
The current resources are `ncpus=2`, `mpi_nbcpu=8`,
`memory_limit_MB=4096`, and `time_limit_s=3600`.

## Commands

Run from `Columns/ElastoplasticBuckling/`:

Before a nonlinear run, validate the actual QUAD9 topology and the
pilot node groups (as in Verification C03):

```bash
python3 check_mesh.py
```

The check excludes the ninth (center) QUAD9 node from `PILOT_NODES`,
which uses `DX,DY,DZ` for Code_Aster `LONG_ARC`.


```bash
# Generate M03 inputs without starting Code_Aster
python3 run.py --stage lba --mesh-index 3 --prepare-only

# Run M03 axial compression and LBA
python3 run.py --stage lba --mesh-index 3

# Run all configured LA/LBA mesh sizes
python3 run.py --stage lba
```

Results are written under `results/lba/Mxx/`. Input preparation now
builds a temporary sibling folder before replacing an existing run.
**An error during preparation preserves the previous result folder.**
A successful preparation replaces it; a subsequent Code_Aster failure
is not rolled back. Close files opened in ParaView before replacement.

To regenerate a modal imperfection, a stored LBA eigenvector can be
reused when the perfect mesh SHA256 matches and the selected positive
mode is present in `Column_LBA_modes.csv`. Scaling an existing modal
field does **not** require unchanged `E`, `nu`, elastic reference
force, current `lba_num_modes`, or derived section properties.
A changed signed imperfection amplitude therefore does not require
rerunning LBA. Reusing a modal shape with changed elastic properties
is a **geometric choice**, not a newly calculated eigenmode.

The use of an **LBA critical load to normalize Riks plots** is
different: it still requires a physically compatible elastic LBA
reference. See [RIKS.md](RIKS.md).

## Reported nonlinear comparison: n=1.5 and L=2.5 m

Two Riks trajectory tables for perfect and imperfect geometry have been
supplied for this study. For the current three-plate section and ideal
pinned-column theory, the iterated tangent-modulus estimate is
**P_cr,t = 1.557870 MN**. The perfect Riks trajectory's symmetric
tangent changes from 12 to 13 negative MUMPS pivots (12 Lagrange DOFs)
between **P=1.588985 MN and P=1.623086 MN**. The imperfect trajectory
ends at **P=1.504048 MN**, without a reported peak or physical negative
inertia in its 15 nonzero recorded increments.

These are distinct observables: an analytical ideal-column estimate,
a bracket for finite-element tangent-inertia change, and the final
supplied imperfect equilibrium point. The user-supplied CSV does not
include the mesh index or imperfect run's signed initial amplitude;
retrieve those from the corresponding archived `case.json` files.
See [RIKS.md](RIKS.md) for the mathematical derivation and full
configuration table.

## Verification status

These reported successful Riks increments do not by themselves
establish mesh convergence, the exact shell-model bifurcation,
its eigenmode, or the imperfect column's ultimate load.
Inspect LA stress distributions and the modal LBA results before
quantitative stability conclusions.

## Related nonlinear and torsion stages

The unified `run.py` launcher also provides a separate
`--stage riks` analysis. See [RIKS.md](RIKS.md) for the selectable
`ELASTIC`, `BILINEAR`, and `SMOOTH` steel laws; the
normalized positive-LBA-mode imperfection; and the full nonlinear
trajectory with axial shortening, arc-length parameter, and midspan
horizontal displacement. The LA/LBA boundary conditions and its
`Column_LA_LBA.comm` script remain independent.

The independent elastic torsion test is documented in [TORSION.md](TORSION.md).
The current imperfection configuration accepts a single positive LBA mode
and signed amplitude, unlike the channel case, which supports combinations.
All generated results are local; the reported nonlinear comparisons are
historical evidence, not newly verified runs.
