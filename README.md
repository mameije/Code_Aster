# Code_Aster

**Computational studies in structural stability**

**Canonical mechanical units:** MN–m–s (stress and pressure in MN/m²).

**Scientific lead and maintainer:** Mariano P. Ameijeiras  
**Code and documentation development:** Mariano P. Ameijeiras, with assistance from ChatGPT (OpenAI).  
**Institution:** Universidad Nacional de Córdoba, Argentina.

This independent research and graduate-level teaching repository is devoted to the
study of structural stability of columns, frames, plates, rings and shells using
[Code_Aster](https://code-aster.org/). The objective is to understand the mechanical
mechanisms of instability through analytical formulations and reproducible
finite-element models.

The scope includes elastic buckling, postbuckling, geometric imperfections,
mode interaction, nonlinear equilibrium paths and material nonlinearities.
The repository is under development; not every topic is implemented yet.

## Available studies

| Study | Model and analyses | Current evidence |
| --- | --- | --- |
| [Elastic and elastoplastic column buckling](Columns/ElastoplasticBuckling/README.md) | Idealized HEB 200, shell model; LA/LBA, single-mode imperfections, elastic and elastoplastic continuation; separate elastic torsion test | Euler references and reported power-law Riks trajectories; mesh convergence and ultimate load remain open |
| [Flexural-torsional column buckling](Columns/FlexuralTorsionalBuckling/README.md) | Channel section, shell model; LA/LBA, single or combined modal imperfections, elastic and elastoplastic continuation | Reported elastic LBA comparison with Brush and Almroth; nonlinear verification remains pending |
| [Rectangular plates](Plates/RectangularPlates/README.md) | Compression, combined normal forces and shear, with modal imperfections and Riks continuation | Thin-plate comparison targets for VN1–VN3. Solver validation pending |

Both column examples use native Code_Aster `COQUE_3D` shell modeling with `QUAD9`
elements and deformable end plates. They preserve their own geometry,
boundary conditions, material laws and solver inputs.

### Selected analytical and numerical comparisons

| Quantity | Reference (MN) | Reported numerical evidence (MN) |
| --- | ---: | ---: |
| Channel: global flexural-torsional buckling | 0.380323 (Brush and Almroth) | 0.379758 (earlier LBA; −0.149%) |
| HEB 200: ideal pinned-column tangent-modulus prediction, power-law exponent 1.5 | 1.557870 | Tangent-inertia transition bracket: 1.588985–1.623086 |

The second row compares different observables, not two independently
established critical eigenvalues. The reported imperfect HEB trajectory
ends at 1.504048 MN without an observed peak. These data are not new
solver runs or proof of mesh convergence. See the individual READMEs and
Riks documents for assumptions, source data and limitations.

## Analysis procedures

| Analysis | Meaning |
| --- | --- |
| LA | Linear elastic analysis |
| LBA | Linear bifurcation analysis about the reference stress state |
| GNA / GNIA | Geometrically nonlinear elastic analysis of perfect / imperfect geometry |
| GMNA / GMNIA | Geometrically and materially nonlinear analysis of perfect / imperfect geometry |

The nonlinear examples use native arc-length continuation (Riks) and allow
elastic, bilinear or smooth power-law material behavior. The choice of
material and initial geometry determines the analysis type. Symmetric
tangent-factorization inertia can be monitored along the path; it does not
by itself locate an exact critical point or switch equilibrium branches.

## Getting started

See [INSTALLATION.md](INSTALLATION.md) for the reference environment
and dependencies. With Code_Aster available:

```bash
git clone https://github.com/mameije/Code_Aster.git
cd Code_Aster
micromamba activate aster-mpi
cd Columns/FlexuralTorsionalBuckling
python3 run.py --stage lba --mesh-index 1
```

Each case has its own `parameters.json`, native `.comm` inputs and
Python launcher. Read the case documentation before running nonlinear
stages. Column launchers can replace existing results during preparation. The plate
launcher prepares inputs separately and checks completed runs before reuse.

## Repository structure and roadmap

| Location | Status and content |
| --- | --- |
| [Columns/](Columns/README.md) | Two implemented column studies |
| [Frames/](Frames/README.md) | Planned: Koiter–Roorda frame and built-up columns |
| [Plates/](Plates/README.md) | Rectangular plate buckling and postbuckling |
| [Rings/](Rings/README.md) | Planned studies |
| [Shells/](Shells/README.md) | Planned studies |
| [PluginsCoke3DVisualization/](PluginsCoke3DVisualization/README.md) | Optional ParaView visualization filter |
| [INSTALLATION.md](INSTALLATION.md) | Installation and dependencies |
| [LICENSE](LICENSE) | MIT license for original project materials |
| [CITATION.cff](CITATION.cff) | Citation metadata |

The separate [CodeAster-Verification](https://github.com/mameije/CodeAster-Verification)
repository focuses on verification against independent reference solutions
and numerical evidence. It is not required to run these examples.

## Results and reproducibility

The repository distributes source code, input configurations and scientific
documentation. Full solver outputs, meshes, MED files and generated plots
are produced locally under `results/` and are not tracked. The reported
comparisons are summarized in the documentation; complete historical run
archives are not distributed. Reproduce and assess results using the
individual case instructions.

## License and project stewardship

Original project code and documentation are offered under the
[MIT License](LICENSE). Code_Aster, ParaView and other third-party
dependencies and materials retain their own licenses and rights.
The project is independent of the official Code_Aster development team.

The official repository is developed and administered exclusively by its
maintainer and authorized collaborators. External contributions, pull
requests, issue submissions and discussion requests are not accepted.

Users are welcome to download, clone or fork the repository, and to use,
modify and redistribute their own copies under the MIT License. These
permissions do not grant write access to the official repository. Users
may independently maintain and develop their own forks.

**Scientific use:** research and teaching examples are provided without
a warranty of accuracy or fitness for structural design. Users must
independently assess mechanical assumptions, numerical convergence,
verification evidence and applicable design standards.

**Documentation updated:** 10 December 2026.
