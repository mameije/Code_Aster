# InelasticBuckling — HEB 200, slenderness 50

**Status:** Analytical preflight only. **No Code_Aster model or numerical results are yet verified in this draft.**

This case is intended to study an initially straight HEB 200 column with a
fiber-section beam, comparing the elastic reference with a smooth monotonic
steel law. Later steps will study straight and deflected loading paths,
load/unload fiber histories, Shanley's tangent-modulus bifurcation, the
reduced-modulus equilibrium condition, and MUMPS tangent inertia.

## Units and section

The unit system is **MN–m–s** (stresses in MN/m²). The tabulated HEB 200 section
properties are inherited from the archived `Columna1.comm` model, not
recomputed from its integration fibers:

| Quantity | Value |
| --- | ---: |
| Area `A` | 0.007808 m² |
| Second moment `Iy` | 0.00005696 m⁴ |
| Second moment `Iz` | 0.00002003 m⁴ |
| Young's modulus `E` | 200000 MN/m² |
| Poisson's ratio `nu` | 0.30 |
| Nominal/0.2%-offset reference stress | 250 MN/m² |

The **weak principal axis** is selected. The geometry is specified by its
effective slenderness, rather than by a fixed length:

\[
\lambda=\frac{KL}{r}=50,\qquad
r=\sqrt{\frac{I_{\mathrm{weak}}}{A}},\qquad K=1.
\]

The corresponding physical pinned-pinned length is approximately **2.53245 m**.
The strong-axis slenderness is approximately **29.65**. The section's fiber
integrals and exact end restraints must be validated before FE conclusions.

## Material selection

`parameters.json` supports **two named material models**:

- **`elastic`:** linear elastic with `E=200000 MN/m²`, serving as the Euler reference.
- **`rounded_steel`:** **illustrative, not experimental**, Ramberg–Osgood-type
  monotonic total stress–strain curve, with reference stress `250 MN/m²`,
  offset plastic strain `0.002`, exponent `n=10`, and the same elastic `E`.
  The curve is a configurable mathematical test law, **not a fitted material
  certificate or a standard steel constitutive model**.

For the rounded law (positive compression magnitudes):

\[
\varepsilon(\sigma)=\frac{\sigma}{E}+\alpha
\left(\frac{\sigma}{\sigma_{0.2}}\right)^n,
\qquad
E_t(\sigma)=\left[\frac1E+\frac{\alpha n}{\sigma_{0.2}}
\left(\frac{\sigma}{\sigma_{0.2}}\right)^{n-1}\right]^{-1}.
\]

In this model `sigma_0.2` denotes a **0.2%-offset stress**, not a point at
which plastic deformation begins abruptly. The resulting loading tangent
varies continuously, which makes this case useful for exploring Shanley's
first incremental bifurcation without the singular jump in `Et` associated
with ideal elastic-perfectly plastic material behavior.

### Code_Aster implementation concept — not yet tested

For the future fiber-beam `.comm` file:

- `elastic` will use `RELATION='ELAS'`.
- `rounded_steel` is intended to use `RELATION='VMIS_ISOT_TRAC'` with
  `DEFI_MATERIAU(ELAS=...,TRACTION=_F(SIGM=...))` and a
  `DEFI_FONCTION(NOM_PARA='EPSI',...)` traction curve.

Code_Aster's `TRACTION/SIGM` input represents **stress against total strain**;
its first point establishes the initial elastic limit. The generated
piecewise-linear traction candidate starts at `0.2*sigma_0.2` and adjusts the
plastic strain to zero there. The neglected Ramberg–Osgood plastic strain
below that point is approximately `2.048e-10` with the initial parameters.
This approximation, the piecewise-linear tangent, and compatibility with
`POU_D_EM` must be tested in Code_Aster before calling the implemented FE
curve equivalent to the analytical law.

The elastic law and the rounded-steel law differ under **unloading**: the
future elastoplastic law should unload with Young's modulus `E`, not with the
monotonic loading tangent `Et`. Simply using a nonlinear elastic law would
not reproduce Shanley's mechanism.

## Analytical checks

For a perfect pinned-pinned column with the chosen buckling axis:

\[
P_E=\frac{\pi^2EI}{L^2},\quad
\sigma_E=\frac{\pi^2E}{\lambda^2},\quad
P_{0.2}=A\sigma_{0.2}.
\]

The smoothly varying tangent-modulus reference satisfies the **implicit**
equation:

\[
\sigma_t=\frac{\pi^2E_t(\sigma_t)}{\lambda^2},\qquad P_t=A\sigma_t.
\]

This gives a **theoretical candidate for the first all-loading bifurcation**, not
a demonstrated physical path or critical load for the FE model. No
reduced-modulus value `Pr` is claimed until fiberwise loading/unloading and
the correct incremental equilibrium condition have been implemented.

## Reproducible analytical preflight

From this case directory, using only Python's standard library:

```bash
python3 run.py --stage preflight --material all
python3 run.py --stage preflight --material elastic
python3 run.py --stage preflight --material rounded_steel
python3 run.py --stage figures --material all
python3 run.py --stage all --material all
```

The command-line interface deliberately uses the same `run.py --stage ...`
structure as `CodeAster-Verification`:

| Stage | Purpose | Runs Code_Aster? |
| --- | --- | --- |
| `preflight` | Compute elastic and tangent-modulus analytical references | No |
| `figures` | Regenerate SVG plots from existing preflight CSV/JSON | No |
| `all` | Run the two currently implemented analytical stages | No |

`--material elastic|rounded_steel|all` is a case-specific selector.
An omitted material selects both models for easy comparison. The `figures`
stage never clears numerical results; missing preflight data produce an error.
Matplotlib is required only for SVG generation, not for `preflight`.

Future FE stages will follow Verification's naming conventions (`lba`, `riks`,
`figures`, `all`) and adopt its compatible options (`--mesh-index N`,
`--prepare-only`, `--aster CMD`) **when they have actual implementations**.
`--mesh-index` will be omitted to run all configured meshes, as in
Verification. These options and FE stages do **not** exist in this version.
Importantly, the current `all` is analytical only and will expand to the
full workflow after solver stages are implemented and tested.

The program writes the following **generated** files within `results/`,
which is ignored by the parent Git repository:

- `elastic_reference.json` — Euler reference.
- `rounded_steel_reference.json` — smooth-steel tangent-modulus reference.
- `rounded_steel_traction.csv` — tabulated total-strain / stress law and
  analytical loading-tangent values (candidate input for future Code_Aster).
- `material_comparison.svg` — comparison of the elastic and rounded steel curves.
- `analytical_loads.svg` — comparison of analytical tangent-modulus loads.

## Planned FE implementation

1. Reuse and verify the `POU_D_EM` beam and HEB 200 integration fibers from the
   archived `Columna1.comm` model; verify area and both second moments.
2. Verify elastic Euler load and mesh convergence, before introducing plasticity.
3. Verify one-fiber and cross-section stress–strain response, unloading and
   positive hardening under uniaxial compression.
4. Follow straight compressed states, lateral perturbations and deflected paths
   with explicit loading history and restraint definitions.
5. Compare the location of first bifurcation with theoretical `Pt`, then explore
   the separate reduced-modulus condition `Pr` and state stability.
6. Reuse the documented symmetric MUMPS pivot-inertia method of
   `CodeAster-Verification/Shells/C03_Sabir_Lock_Wardle`, after validating
   constraints and the factorization state at which inertia is recorded.

No Code_Aster calculation has been performed. Analytical outputs are not
numerical FE verification evidence. The benchmark should remain in a
development state until fiber-section, law, mesh, and path checks are complete.
