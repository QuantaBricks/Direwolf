[中文](../cn/README.md)

# Direwolf User Manual

Find the task you want to do, then open that chapter. Example chapters give the input file, output, and options for a task; technical module chapters describe functional modules and input references. Every chapter follows the same order: what it does, a ready-to-run input, what files and numbers you get, and finally the options you can change.

## Examples

| I want to... | Read this chapter |
|---|---|
| Compute the single-point energy of a fixed structure | [Energy calculation](examples/01_energy.md) |
| Optimize a molecular structure to the energy minimum | [Geometry optimization (OPT)](examples/02_opt.md) |
| Fix a bond length or angle, or scan a bond | [Geometry optimization (OPT)](examples/02_opt.md) |
| Find a reaction transition state (the top of the barrier) | [Transition-state search](examples/03_transition_state.md) |
| Compute UV-visible absorption spectra and see where electrons go | [Excited-state calculations](examples/04_excited_states.md) |
| Compute IR spectra, verify a minimum, or get free energies and zero-point energies | [Frequencies and thermochemistry](examples/05_freq_thermo.md) |
| Compute NMR shieldings, NICS, and spin-spin couplings | [NMR calculations](examples/06_nmr.md) |

## Technical modules

| I want to... | Read this chapter |
|---|---|
| Choose a basis set, or use different basis sets for different atoms | [Basis sets](modules/basis_sets.md) |
| Choose a functional, add dispersion, set accuracy and convergence | [Functionals and accuracy](modules/functionals.md) |
| Get functional, basis and dispersion from one name (R2SCAN-3c and others) | [Composite methods (-3c)](modules/composite_3c.md) |
| Compute energies, structures, and spectra in solution | [Calculations in solvent](modules/solvation.md) |
| Compute molecules containing heavy elements such as Pd, Pt, Fe, I | [Heavy elements (pseudopotentials)](modules/ecp.md) |
| Confirm which two molecules a transition state connects, and plot the reaction path | [Reaction path IRC](modules/irc.md) |
| Compute polarizabilities | [Polarizability](modules/polarizability.md) |
| Get RESP charges, cube files, Molden files, or save checkpoints for restarting | [Output files](modules/output_files.md) |
| SCF does not converge, change the initial guess, check stability | [SCF and initial guess](modules/scf_and_guess.md) |
| How to write input files, and the available coordinate formats | [Input file format](modules/input_files.md) |
| Look up how to write an input option and its default | [Input option reference](modules/options.md) |

## How to run

```
./Direwolf 输入文件.inp [输出文件.out]
```

- Lengths default to Å, energies to Hartree, and forces to Hartree/bohr.
- Minimal input: put the functional and basis set in `&molecule`, and one atom per line `element x y z` in `&atoms`.
- Multi-core run: write `n_threads = 8` in `&molecule`. Without it, the run is single-core.
- Example inputs are all under `examples/`. Run them from the repository root.

