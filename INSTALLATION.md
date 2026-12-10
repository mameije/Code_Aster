# Installation and reference environment

The reference environment is Code_Aster 18.1.8 on Ubuntu 22.04.5 LTS
(WSL 2), with Python 3.11.17 and a Micromamba environment named
`aster-mpi`. Other configurations may work but are not established
as equivalent here.

Follow the installation instructions in the companion repository:
[CodeAster-Verification — INSTALLATION.md](https://github.com/mameije/CodeAster-Verification/blob/main/INSTALLATION.md).
Only the compatible software environment is needed; cloning the
verification repository is not a prerequisite.

```bash
micromamba activate aster-mpi
python3 --version
command -v run_aster
```

The case launchers require Python and Code_Aster. The plotting scripts
use Matplotlib; Latin Modern Roman fonts are recommended (Ubuntu package
`fonts-lmodern`). For visualization of MED results, use ParaView with
a suitable MED reader. The optional local filter is described in
[its README](PluginsCoke3DVisualization/README.md).

Adjust solver resources and mesh sizes in each case's `parameters.json`
to suit available memory and processors. Use `--prepare-only` to inspect
generated solver inputs before execution. See the case READMEs for
the precise commands, dependencies between stages and overwrite behavior.

The original project materials are distributed under the MIT license.
Install external software separately under its own license.
