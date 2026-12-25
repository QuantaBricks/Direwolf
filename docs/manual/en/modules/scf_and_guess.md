[中文](../../cn/modules/scf_and_guess.md)

# SCF: convergence, initial guess, and stability

## What it does

Adjust the SCF convergence level and initial guess. Change the initial guess to speed convergence. Use Newton-CG to finish SCF. Check the stability of the converged wavefunction and follow an unstable direction to recompute. Use `&professional` to tune the DIIS window, level shift, incremental Fock, and orbital canonicalization.

## Most common: water with default settings

```
&molecule
 functional = 'B3LYP'
 baselabel  = 'def2svp'
&end

&atoms
O  0.000000  0.000000  0.117790
H  0.000000  0.755450 -0.471160
H  0.000000 -0.755450 -0.471160
&end
```

(`examples/14_scf_and_guess/water_scf.inp`)

Defaults are `guess = 'harris'` and `scf_conv = 'regular'`.

## Options

`&molecule` block:

| Option | Default | Purpose |
|---|---|---|
| `scf_conv` | `'regular'` | convergence level: `'regular'`, `'fine'`, `'tight'`; calculations with forces default to at least `'fine'` |
| `guess` | `'harris'` | SCF initial guess: `'harris'` (superposition of atomic densities), `'gwh'`, `'read'` (read orbitals from a Molden file) |
| `guess_file` | input file prefix plus `.molden` | file read when `guess = 'read'` |
| `newton_cg` | automatic (cycle 64) | starting cycle for Newton-CG finishing; write 0 to disable |
| `stability` | off when omitted | wavefunction stability: 0 off, 1 check and report, 2 check and follow to a lower solution |

Set the convergence level to `'tight'`:

```
&molecule
 functional = 'B3LYP'
 baselabel  = 'def2svp'
 scf_conv   = 'tight'
&end
```

(`examples/14_scf_and_guess/water_scf_tight.inp`)

Use the `gwh` initial guess:

```
&molecule
 functional = 'B3LYP'
 baselabel  = 'def2svp'
 guess      = 'gwh'
&end
```

(`examples/14_scf_and_guess/water_guess_gwh.inp`)

Read the initial guess from an existing Molden file:

```
&molecule
 functional = 'B3LYP'
 baselabel  = 'def2svp'
 guess      = 'read'
 guess_file = 'water_scf.molden'
&end
```

(`examples/14_scf_and_guess/water_guess_read.inp`)

Run `water_scf.inp` first for this example. It writes `water_scf.molden` by default, which is read here.

Let Newton-CG participate in SCF from cycle 4:

```
&molecule
 functional = 'B3LYP'
 baselabel  = 'def2svp'
 newton_cg  = 4
&end
```

(`examples/14_scf_and_guess/water_newton_cg.inp`)

Check wavefunction stability:

```
&molecule
 functional = 'B3LYP'
 baselabel  = 'def2svp'
 stability  = 1
&end
```

(`examples/14_scf_and_guess/water_stability.inp`)

For an unstable reference, let the program follow to a lower solution:

```
&molecule
 functional = 'PBE0'
 baselabel  = 'def2-svp'
 stability  = 2
&end
```

(`examples/14_scf_and_guess/h2_stability2.inp`)

`&professional` block (advanced options):

| Option | Default | Purpose |
|---|---|---|
| `diis_window` | 10 (15 for elements 57–80, 89–112) | DIIS history length |
| `level_shift` | — | level shift, Ha |
| `incremental_fock` | — | incremental Fock on/off |
| `canonical` | 1 | re-diagonalize after the Newton finish so orbitals are eigenvectors of the Fock matrix; write 0 to disable, after which Hessian and TDDFT results are wrong |

```
&professional
 diis_window      = 6
 level_shift      = 0.3
 incremental_fock = 1
 canonical        = 1
&end
```

(`examples/14_scf_and_guess/water_professional.inp`)

## What you get

The `[SCF]` block of the output gives the density change, energy change, total energy, and exchange-correlation energy of each cycle. On convergence it prints `Convergence:` and `SCF converged`. The end of a default-level run:

```
  Convergence: dE=-8.713E-10 Hartree, dP= 1.588E-06
  SCF converged
```

The end of `scf_conv = 'tight'`:

```
  Convergence: dE= 2.416E-13 Hartree, dP= 4.612E-10
  SCF converged
```

`dE` is the energy change between consecutive cycles (Hartree), and `dP` is the density change. The converged total energy is printed in the `Total Energy (Hartree)` line of `[RESULTS]`.

The initial guess only affects how many SCF cycles are needed, not the converged result. The first cycle for the three guesses:

| Input | Cycle 1 `Density_change` | Cycle 1 `Total Energy (Hartree)` |
|---|---|---|
| `water_scf.inp` (default `'harris'`) | `0.072525451` | `-76.217758715` |
| `water_guess_gwh.inp` | `0.112529435` | `-76.302210308` |
| `water_guess_read.inp` | `0.000000508` | `-76.358336472` |

All three converge to `Total Energy (Hartree) = -76.358254380`. With `guess = 'read'`, `[SCF]` starts with:

```
[SCF]
  Checkpoint-file warm-start initial guess
```

This is the prompt text the program reuses on the Molden initial-guess path.

`newton_cg = 4` adds one line to the output:

```
  Newton-CG orbital optimization from cycle   4 (second-order SCF)
```

With `stability = 1` the check runs after SCF converges. For water:

```
  STABILITY: lowest orbital-Hessian eigenvalue =  2.902E-01  ( 40 Lanczos steps)
  STABILITY: wavefunction is stable
```

and the restricted-to-unrestricted triplet check:

```
  STABILITY (RKS -> UKS, triplet-type): lowest eigenvalue of A+B =  2.409E-01  ( 4 Davidson steps)
  STABILITY (RKS -> UKS): stable
```

`h2_stability2.inp` is H2 stretched to 2.0 Å. The program finds the restricted solution unstable, recomputes unrestricted, and re-converges along the unstable direction:

```
  Restricted solution unstable toward an unrestricted one (lowest triplet-type eigenvalue of A+B =-9.394E-02): restarting as an unrestricted (UKS) calculation
```

```
  STABILITY: lowest orbital-Hessian eigenvalue = -9.402E-02  (  9 Lanczos steps)
  STABILITY: wavefunction is UNSTABLE (negative eigenvalue)
  STABILITY: rotated orbitals along the unstable mode, re-converging SCF
```

The final converged value is `Total Energy (Hartree) = -1.011204077`, and the stability check passes:

```
  STABILITY: lowest orbital-Hessian eigenvalue =  1.409E-01  ( 12 Lanczos steps)
  STABILITY: wavefunction is stable
```

With `diis_window = 6` in `&professional`, the output shows:

```
  DIIS window size:           6
```

The other three options have no separate output line; the result still converges to `Total Energy (Hartree) = -76.358254380`.

## Limitations

- `scf_conv` accepts only `'regular'`, `'fine'`, `'tight'`. Optimizations, frequencies, NMR, and polarizability calculations automatically raise SCF to at least `'fine'`.
- `guess` accepts only `'harris'`, `'gwh'`, `'read'`. Other values stop with an error.
- With `guess = 'read'`, a missing `guess_file` stops with an error. If the file exists but does not match the current basis set, reading fails and the program falls back to the default guess.
- `newton_cg = 0` disables Newton-CG completely; when omitted, it is tried automatically from cycle 64.
- `stability = 2` follows at most 3 rounds. Open-shell systems skip the `RKS -> UKS` check; calculations with a solvent also skip this check.
- Do not casually set `canonical = 0` in `&professional`; Hessian and TDDFT results are wrong with it off.

## Examples in this chapter

The examples are in `examples/14_scf_and_guess/`. Enter that directory and run `Direwolf <file>`. A blank result means this example is a larger system and was not rerun. `water_guess_read.inp` requires running `water_scf.inp` first: it writes `water_scf.molden`, which the former reads; a missing file stops with an error.

| File | Contents | Result |
|---|---|---|
| `water_guess_gwh.inp` | B3LYP / def2svp ; guess=gwh | E = -76.358254380 Ha |
| `water_guess_read.inp` | B3LYP / def2svp ; guess=read | E = -76.358254380 Ha |
| `water_scf.inp` | B3LYP / def2svp | E = -76.358254380 Ha |
| `water_scf_tight.inp` | B3LYP / def2svp | E = -76.358254380 Ha |
| `h2_stability2.inp` | PBE0 / def2-svp ; stability=2 | E = -1.011204077 Ha |
| `water_newton_cg.inp` | B3LYP / def2svp ; newton_cg=4 | E = -76.358254380 Ha |
| `water_professional.inp` | B3LYP / def2svp ; &professional | E = -76.358254380 Ha |
| `water_stability.inp` | B3LYP / def2svp ; stability=1 | E = -76.358254380 Ha |
