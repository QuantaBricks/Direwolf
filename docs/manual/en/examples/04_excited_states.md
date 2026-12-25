[中文](../../cn/examples/04_excited_states.md)

# Excited-state calculations

Compute which wavelengths a molecule absorbs, how strong each absorption is, and which orbitals the electron moves between. The method is time-dependent density-functional theory (TDDFT).

## Most common: compute the first 5 absorption peaks

```
&molecule
 functional   = 'PBE0'
 baselabel    = 'def2-svp'
&end
&tddft
 nroots = 5
&end
&atoms
 C    0.0000    0.0000    0.0000
 O    0.0000    0.0000    1.2050
 H    0.0000    0.9387   -0.5871
 H    0.0000   -0.9387   -0.5871
&end
```

The structure should be [optimized](02_opt.md) beforehand. To do both in one run: add `runtype = 'opt'` together with the `&tddft` block. The optimization stage does not run TDDFT; excited states are computed on the final optimized structure (`examples/09_excited_states/formaldehyde_opt_uv.inp`).

## What you get

The `[TDDFT]` block in the output has one row per excited state:

| Column | Meaning |
|---|---|
| Excitation energy | eV and Hartree |
| Wavelength | nm, i.e. the absorption-peak position |
| Oscillator strength f | absorption strength. **States with f near 0 are dark and invisible in the spectrum** |
| Main transitions | which occupied orbital the electron mainly moves from, and to which virtual orbital |

`<name>.json` contains the same content.

Formaldehyde example (PBE0/def2-SVP, gas phase):

| State | Excitation energy | Wavelength | f |
|---|---|---|---|
| 1 | 4.0040 eV | 309.65 nm | 0.0000 (n→π*, symmetry-forbidden) |
| 2 | 8.5191 eV | 145.54 nm | 0.1516 |
| 3 | 9.1641 eV | 135.29 nm | 0.0013 |

The output gives each state's position and strength (a stick spectrum). For a continuous spectrum, broaden each state with a Gaussian or Lorentzian using your plotting tool, with height proportional to f.

## Absorption spectra in solution

```
&cosmo
 solvent    = 'water'
 convention = 'cpcm'
&end
```

Append this to the input file. Formaldehyde's n→π* transition moves to 4.1049 eV in water, a blue shift of about 0.10 eV. `convention = 'cpcm'` makes the result follow the C-PCM convention of other programs; excitation energies agree with pyscf to within 1e-3 eV.

## Seeing where the electron goes

Every singlet state in the output has a hole-electron analysis line:

| Quantity | Meaning |
|---|---|
| `D_CT` | electron-transfer distance, Å. Large means a charge-transfer excitation |
| `q_CT` | amount of transferred charge |
| `sigma_h`, `sigma_e` | extent of the hole and electron distributions |
| `Lambda` | overlap of hole and electron; larger means a more local excitation |

To plot them:

```
&tddft
 cube = 'diff:1, hole:2, elec:2'
&end
```

This writes `<name>.s1.diff.cube` (electron minus hole for state 1), `.s2.hole.cube`, and `.s2.elec.cube`. Plot isosurfaces with any software that reads cube files.

A cleaner picture uses natural transition orbitals (NTO):

```
&tddft
 nto = '1, 3'
&end
```

Each state gets a `<name>.s<state>.nto.molden` containing hole orbitals H1, H2, ... and particle orbitals P1, P2, ...; the occupation numbers are the weights of each orbital pair. The weights are also listed in the `[NTO]` block. Orbital pairs with weight ≥ 0.01 also get cube files.

## Triplets, more roots, and faster runs

| Want | Syntax |
|---|---|
| Triplet states (closed-shell reference) | `triplets = .true.` |
| Tamm-Dancoff approximation | `tda = .true.` |
| Extra spare roots to avoid missing states | `robust = .true.` |
| Solvent optical dielectric constant (default 1.78) | `eps_opt = 1.78` |

All of these go in the `&tddft` block.


## Examples in this chapter

The examples are in `examples/09_excited_states/`. Enter that directory and run `Direwolf <file>`. A blank result means this example is a larger system and was not rerun.

| File | Contents | Result |
|---|---|---|
| `formaldehyde_hole_electron.inp` | PBE0 / def2-svp ; &tddft | E = -114.283696607 Ha |
| `formaldehyde_nto.inp` | PBE0 / def2svp ; &tddft | E = -114.283549840 Ha |
| `formaldehyde_opt_uv.inp` | PBE0 / def2-svp ; runtype=opt, &tddft, &output | E = -114.283986246 Ha |
| `formaldehyde_uv.inp` | PBE0 / def2-svp ; &tddft | E = -114.283696607 Ha |
| `formaldehyde_uv_water.inp` | PBE0 / def2-svp ; &tddft, &cosmo | E = -114.289556695 Ha |
