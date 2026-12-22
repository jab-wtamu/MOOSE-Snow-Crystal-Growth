# Installation and execution

[Overview](README.md) · [Numerical methods](docs/Numerical-Methods.md)

## Prepare MOOSE

Use a Linux shell with Bash, Git, GNU Make and a working [MOOSE development environment](https://mooseframework.inl.gov/getting_started/). Enable the Phase Field module, Exodus support and PETSc with hypre. Use the dependencies appropriate to the checkout. The snow inputs request BoomerAMG.

The source archive records MOOSE revision `1b8439a7978ecc4ccd188bad4ab2866c91fd350d`. This identifies the base checkout. The custom files in this repository are additional to that revision. For a fresh checkout, run the following from this repository.

```bash
export MOOSE_DIR="$HOME/src/moose"
git clone https://github.com/idaholab/moose.git "$MOOSE_DIR"
git -C "$MOOSE_DIR" checkout --detach 1b8439a7978ecc4ccd188bad4ab2866c91fd350d
```

Finish the framework dependency setup for that revision before building. If you already have a compatible checkout, set `MOOSE_DIR` to its absolute path and check `git -C "$MOOSE_DIR" rev-parse HEAD`. Record the revision used if it differs.

## Build the module

Use a dedicated checkout. The helper copies the headers and implementations into `modules/phase_field/{include,src}` and invokes Make there. It checks for conflicting files before copying and stops on differing contents. It leaves installed sources in the checkout. Use a fresh checkout to switch between different source versions.

```bash
BUILD_THREADS=2 bash scripts/build.sh
bash scripts/run.sh --check-all
```

All eight objects register with `PhaseFieldApp`. If a type is unknown, confirm that the selected executable is `$MOOSE_DIR/modules/phase_field/phase_field-opt` and rebuild that same checkout. An input check tests parsing and object setup. It cannot establish nonlinear convergence.

## Run a case

The launcher's input argument is a path from the repository root. Additional arguments pass directly to MOOSE. Begin with a single step before scheduling a full calculation.

```bash
bash scripts/run.sh --list
bash scripts/run.sh 03-Demange-No-Table/demange_direct.i Executioner/num_steps=1
```

For a parallel run, use the launcher supported by your MPI environment. This example uses four ranks and an isolated working directory.

```bash
input="$PWD/05-Demange-Hybrid/demange_hybrid.i"
mkdir -p runs
work=$(mktemp -d "$PWD/runs/hybrid.XXXXXXXX")
(cd "$work" && mpiexec -n 4 "$MOOSE_DIR/modules/phase_field/phase_field-opt" -i "$input")
```

Check the exit status, final accepted time and nonlinear convergence together. A converged intermediate step alone does not establish completion. Maintain separate directories for different meshes or restart histories.
