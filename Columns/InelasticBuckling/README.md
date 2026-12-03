# HEB 200 — COQUE_3D column verification

## Overview

This example studies elastic linearized buckling (LA/LBA) of an idealized
HEB 200 column represented by three connected longitudinal shell plates.
Two **elastic transverse end plates** are included in LA/LBA to limit
local end-section distortion. They are physical shell elements, not
rigid kinematic links.

An independent elastic torsion test is provided to estimate an equivalent
Saint-Venant torsion constant. It uses its own torque-distribution
constraints and **does not include the transverse end plates**.

The structural operators follow the elastic LA/LBA workflow used in
the existing Viento and CodeAster-Verification examples. Units: MN–m–s.

## Geometry and finite elements

- Longitudinal axis: **X**; cross-sectional coordinates: **Y** and **Z**.
- Length between end sections: **L = 2.53244823389878 m**, with
  `A: x=0` and `B: x=L`; there are no axial extensions.
- Idealized three-plate I-section:
  flange width `b=0.2 m`, overall depth `h=0.2 m`,
  flange thickness `t_f=0.015 m`, and web thickness `t_w=0.009 m`.
  Rolled-section fillets are omitted.
- Shell elements: **COQUE_3D / QUAD9**; longitudinal groups
  `FLANGE_TOP`, `WEB`, and `FLANGE_BOTTOM`.
- LA/LBA also includes `END_PLATE_A` at `x=0` and
  `END_PLATE_B` at `x=L`. Both are QUAD9 surfaces in the YZ plane.
  Their midsurfaces span
  `-b/2 <= y <= b/2` and
  `-(h-t_f)/2 <= z <= (h-t_f)/2`.
- The end-plate thickness is parameterized as
  `t_cap=t_w*end_plate_thickness_ratio_to_web`. The current ratio
  is **0.5**, giving **t_cap=0.0045 m (4.5 mm)**.
- All intersection nodes are shared between the transverse plates,
  longitudinal flanges, and web. No coupling conditions are required
  to connect these surfaces. The transverse COQUE section properties
  use a local tangent reference `VECTEUR=(0.,1.,0.)`.
- Material: `E=200000 MN/m²` and Poisson's ratio `nu=0.3`.

### LA/LBA boundary conditions

The only prescribed nodal degrees of freedom are:

| Nodal group | Position | Fixed DOFs |
| --- | --- | --- |
| `REF_A` | `(0,0,0)`; center of the web at A | `DX=DY=DZ=DRX=0` |
| `REF_B` | `(L,0,0)`; center of the web at B | `DY=DZ=0` |

There are **no other nodal supports or multipoint constraints** in
LA/LBA. In particular, the flange and web edge groups are not restrained,
and no midspan reference constraint is generated.

The elastic transverse plates provide finite stiffness at the ends;
their presence can influence local buckling, end-section warping, and
the torsional modes. Fixing `DRX` at just `REF_A` is not equivalent
to forcing the entire A cross-section to remain rigid.

### Axial loading

The same self-equilibrated reference compression is applied to the
six SEG3 edge groups of the **longitudinal** shell plates at `x=0`
and `x=L`. The transverse plates receive no direct edge forces.

For the idealized three-plate section:

\[
\begin{array}{rl}
A&=2bt_f+(h-t_f)t_w\\[4pt]
q_{\mathrm{flange}}&=\dfrac{P_{\mathrm{ref}}t_f}{A}\\[4pt]
q_{\mathrm{web}}&=\dfrac{P_{\mathrm{ref}}t_w}{A}
\end{array}
\]

At A, `FORCE_ARETE` applies `+q`; at B, it applies `-q`,
resulting in `+P_ref` and `-P_ref` respectively.
The element groups are now named in English:

| End A | End B | Direction |
| --- | --- | --- |
| `TOP_FLANGE_A` | `TOP_FLANGE_B` | `FX=+/-q_flange` |
| `WEB_EDGE_A` | `WEB_EDGE_B` | `FX=+/-q_web` |
| `BOTTOM_FLANGE_A` | `BOTTOM_FLANGE_B` | `FX=+/-q_flange` |

The six groups are `SEG3` **element groups** used for loading;
they are not nodal support groups.

### LA/LBA calculations and output

`Column_LA_LBA.comm` computes the static elastic state by
`MECA_STATIQUE`, extracts the integration-point stress
`SIEF_ELGA` to assemble `RIGI_GEOM`, and uses
`CALC_MODES(TYPE_RESU="MODE_FLAMB", OPTION="PLUS_PETITE")`
to obtain the smallest buckling eigenvalues.

`Column_LA.med` stores `DEPL` and three exported shell-stress
results: `LA_INF_SIGM`, `LA_MOY_SIGM`, and `LA_SUP_SIGM`.
They are constructed with `CALC_CHAMP(SIGM_ELNO)` and
`POST_CHAMP(EXTR_COQUE)`. Note that `SIGM_ELNO` values are
extrapolated to nodes, not raw Gauss-point stresses. Directly exporting
`SIEF_ELGA` subpoints from COQUE_3D/QUAD9 to MED is not supported
by the workflow used here.

`Column_LBA.med` contains the modal displacements; and
`Column_LBA_modes.csv` reports positive buckling load factors and
their critical loads in MN, together with Euler reference values.

For `P_ref=1 MN`, the nominal axial stress in the longitudinal
plates is `-P_ref/A=-130.463 MN/m²`. Local stresses near the
junctions and constraints need not be uniform.

## Independent elastic torsion test

`Column_TORSION.comm` estimates an equivalent torsional stiffness.
It uses only the three longitudinal shell plates, **without end plates**.
Equal and opposite concentrated moments about X are applied to
`REF_A` and `REF_B` and distributed by end-section
`LIAISON_DDL` equations.

These equations tie only the transverse displacement components to
the end reference rotations:

\[
\begin{array}{rl}
u_{y,i}&=u_{y,R}-z_i\theta_{x,R}\\[4pt]
u_{z,i}&=u_{z,R}+y_i\theta_{x,R}
\end{array}
\]

There is **no axial-displacement coupling**, so individual end nodes
can warp axially. There are no editable `restrain_warping_at_a` or
`restrain_warping_at_b` configuration flags.

The torsion test now also uses **only REF_A and REF_B**:
`REF_A: DX=DY=DZ=DRX=0`; `REF_B: DY=DZ=0`.
The former midspan reference has been removed. This changes the
torsion-test fixture compared with older results; the equivalent
torsion constant must be recalculated before comparison.

The equivalent section torsion constant is evaluated as

\[
\begin{array}{rl}
G&=\dfrac{E}{2(1+\nu)}\\[6pt]
J_{\mathrm{FE}}&=\dfrac{TL}{G|\theta_B-\theta_A|}\\[8pt]
J_{\mathrm{SV}}&\approx\dfrac{1}{3}\left[2bt_f^3+(h-t_f)t_w^3\right]
\end{array}
\]

`J_FE` (CSV field `J_MEF_m4`) is a test-dependent equivalent value.
It may differ from the thin-wall Saint-Venant approximation due to
distortional deformation, mesh resolution, or end constraints.
Its agreement does not by itself validate the LA/LBA boundary conditions.

Outputs are `results/torsion/Mxx/Column_TORSION_J.csv`
and `Column_TORSION.med`.

## Analytical references

For the simplified three-plate section, let `h_w=h-t_f` be the
distance between flange midsurfaces and `z_f=h_w/2`:

\[
\begin{array}{rl}
A_s&=2bt_f+h_wt_w\\[6pt]
I_{y,s}&=2\left(bt_fz_f^2+\dfrac{bt_f^3}{12}\right)+\dfrac{t_wh_w^3}{12}\\[8pt]
I_{z,s}&=\dfrac{2t_fb^3}{12}+\dfrac{h_wt_w^3}{12}
\end{array}
\]

The corresponding idealized pinned-end Euler loads are

\[
P_{E,i}=\frac{\pi^2EI_{i,s}}{L^2}.
\]

For the initial section, `A_s=0.007665 m²`,
`I_y=5.619871875e-5 m4` and `I_z=2.001123875e-5 m4`,
giving **6.15918 MN** (weak-axis flexure) and
**17.29717 MN** (strong-axis flexure).
The FE modal ordering need not match the Euler ordering.
These Euler loads are reference values, not guaranteed critical
loads for the end-plated shell model.

## Parameters and mesh densities

All user inputs are in `parameters.json`. Key parameters:

```json
"geometry": {
  "profile": "HEB 200",
  "length_m": 2.53244823389878,
  "width_m": 0.2,
  "height_m": 0.2,
  "flange_thickness_m": 0.015,
  "web_thickness_m": 0.009,
  "end_plate_thickness_ratio_to_web": 0.5
}
```

The discretization uses `axial_elements=[10,20,40,80]` and
four transverse elements in each longitudinal flange and in the web.
Each end plate adds `4×4=16` QUAD9 elements.

| Mesh | Longitudinal QUAD9 | End-plate QUAD9 | LA/LBA total | Torsion total |
| --- | ---: | ---: | ---: | ---: |
| M01 | 120 | 32 | 152 | 120 |
| M02 | 240 | 32 | 272 | 240 |
| M03 | 480 | 32 | 512 | 480 |
| M04 | 960 | 32 | 992 | 960 |

The number of eigenvalues requested is controlled by
`lba_num_modes=12`. No spectral search interval is imposed.
Repeated or closely spaced eigenvalues should be inspected numerically.

## Run commands

From `Columns/InelasticBuckling/`:

```bash
# Prepare M02 without running Code_Aster
python3 run.py --stage lba --mesh-index 2 --prepare-only

# Run M02 LA/LBA
python3 run.py --stage lba --mesh-index 2

# Run all configured LA/LBA meshes
python3 run.py --stage lba

# Run the independent torsion test
python3 run.py --stage torsion --mesh-index 2
```

Each case is isolated under `results/lba/Mxx/` or
`results/torsion/Mxx/`. A new run removes the corresponding
previous result directory. Close ParaView files from that directory
before rerunning under a Windows-mounted WSL path.

Solver resources currently specify `ncpus=1` and `mpi_nbcpu=4`.

## Validation status and further developments

**Code_Aster execution is pending for this variant.** Check the
conforming end-plate intersections, shell orientations, supports,
axial force transfer, LA stress fields, and all extracted LBA modes.
In particular, inspect possible end-web or flange-localized modes,
torsion, and strong- and weak-axis flexure.

Future nonlinear analyses could implement GNA, GNIA, and GMNIA using
the same clearly documented geometry and boundary assumptions.
They are not implemented by this example.
