[中文](../../cn/examples/06_nmr.md)

# NMR calculations

## What it does

Compute the magnetic shielding tensor of every nucleus with gauge-including atomic orbitals (GIAO), obtaining the isotropic shielding, anisotropy, and diamagnetic and paramagnetic parts. Compute nucleus-independent chemical shifts (NICS) for molecular rings or specified points. Compute indirect nuclear spin-spin coupling constants J and reduced couplings K.

## Most common: NMR shielding of water

```
&molecule
 functional = 'HF'
 baselabel  = 'def2-svp'
 runtype    = 'nmr'
&end

&atoms
O    0.0000    0.0000    0.1173
H    0.0000    0.7572   -0.4692
H    0.0000   -0.7572   -0.4692
&end
```

(`examples/11_nmr/water_nmr.inp`)

## Options

`runtype = 'nmr'` turns on the NMR calculation. Options go in the `&nmr` block; write only the ones you change.

| Option | Default | Purpose |
|---|---|---|
| `jcoupling` | — | write `.true.` to also compute spin-spin couplings |
| `jcoupling_terms` | `'all'` | coupling terms to compute: `'all'`, or a comma-separated combination (no spaces) of `fc`, `sd`, `pso`, `dso` |
| `jcoupling_atoms` | `'all'` | atoms participating in couplings: `'all'`, or atom numbers and ranges such as `'2,3'`, `'1,3-5'` |
| `nics` | — | `'rings'` for every ring, or `'x y z; x y z'` for probe-point coordinates, Å |

Compute only the `fc` term between two specified nuclei:

```
&nmr
 jcoupling       = .true.
 jcoupling_terms = 'fc'
 jcoupling_atoms = '2,3'
&end
```

(`examples/11_nmr/water_jcoupling_terms.inp`)

NICS at a specified point:

```
&nmr
 nics = '0.0 0.0 1.0'
&end
```

(`examples/11_nmr/water_nics_point.inp`)

## What you get

The `[NMR]` block in `<name>.out` gives one line per atom, in ppm:

```
[NMR]
  Magnetic shielding tensors (ppm), GIAO; sigma_ab = d2E/dB_a dm_b

  atom  elem   isotropic   anisotropy   diamagnetic   paramagnetic
       1    O       347.679       37.724      379.853      -32.173
       2    H        31.180       20.153       31.161        0.019
       3    H        31.180       20.153       31.161        0.019
```

`isotropic` is the isotropic shielding, `anisotropy` is the anisotropy (principal values ordered by absolute value, `sigma_3 - (sigma_1 + sigma_2)/2`), and `diamagnetic` and `paramagnetic` are the diamagnetic and paramagnetic parts of the isotropic value. `nmr.atoms` in `<name>.json` stores the full tensor for each atom.

The chemical shift is the shielding of the reference minus the shielding of the target nucleus, both computed with the same method and basis set.

Writing `jcoupling = .true.` adds `[JCOUPLING]`. Below is the result for `water_jcoupling_terms.inp`, computing only the `fc` term for atoms 2 and 3:

```
[JCOUPLING]
  Indirect spin-spin coupling, Ramsey terms: FC Fermi contact, SD spin-dipole,
  PSO paramagnetic spin-orbit, DSO diamagnetic spin-orbit
  Terms included: fc
  Nuclei taking part: 2 (jcoupling_atoms = 2,3)
  Isotopes: 1H 13C 15N 17O 19F 29Si 31P 33S 35Cl and 7Li; J in Hz, K reduced, 1e19 T^2/J
  Response iterations (triplet, singlet): 10

  atom  atom   elem  elem   J_total  K_reduced        FC        SD       PSO       DSO
       2     3    H     H     -16.340     -1.360   -16.340    -0.000    -0.000     0.000
[JCOUPLINGEND]
```

The default `jcoupling_terms = 'all'` includes four terms: FC (Fermi contact), SD (spin-dipole), PSO (paramagnetic spin-orbit), and DSO (diamagnetic spin-orbit). `J_total` and `K_reduced` are the totals, in Hz and 1e19 T²/J respectively. Only atom pairs with a gyromagnetic ratio in the isotope table are listed: `1H`, `13C`, `15N`, `17O`, `19F`, `29Si`, `31P`, `33S`, `35Cl`, `7Li`. `nmr.jcoupling.pairs` in `<name>.json` contains the same data.

Writing `nics` adds `[NICS]`. `nics = 'rings'` takes NICS(0) at each ring center and NICS(+1) and NICS(-1) 1 Å above and below the ring plane, and gives their average and the zz component along the ring normal. Below is the benzene ring:

```
[NICS]
  Nucleus-independent chemical shifts, NICS = -sigma (ppm); zz along the ring normal (lab z for a point)

  ring  size  atoms                      NICS(0)  NICS(0)zz   NICS(+1)   NICS(-1)  NICS(1)avg  NICS(1)zz
       1     6  1 2 3 4 5 6                  -8.872    -13.185    -11.239    -11.239    -11.239    -29.501
[NICSEND]
```

NICS = -shielding (ppm). It is negative above an aromatic ring and positive above an antiaromatic ring. `nics = 'rings'` finds 3- to 8-membered rings from covalent radii. The probe-point form gives points by coordinates and `NICS_zz` along the laboratory z axis:

```
[NICS]
  Nucleus-independent chemical shifts, NICS = -sigma (ppm); zz along the ring normal (lab z for a point)

  point       x         y         z (Angstrom)       NICS      NICS_zz
        1    0.0000    0.0000    1.0000     -10.891     -34.288
[NICSEND]
```

`nmr.nics.probes` in `<name>.json` contains the same data.

## Limitations

- `runtype = 'nmr'` cannot be combined with `opt`, `freq`, `polar`, or `irc` in the same `runtype`.
- `jcoupling = .true.` supports closed-shell systems only. Open-shell systems or `uks = .true.` cause an error.
- Computing couplings with Hartree-Fock on a multiple bond (such as C=C in ethylene) hits a triplet instability and stops with an error. Switching `functional` to `PBE0` or `B3LYP` works.
- `nics = 'rings'` on a molecule with no 3- to 8-membered ring stops with an error.
- Shielding and couplings use RIJCOSX by default; `J = 'exact'`, `K = 'exact'` are also supported. Other `J` or `K` choices are changed to exact integrals and print a `[Notice]`.
- For quantitative comparison of coupling constants, use `def2tzvp`, `ccpvtz`, or larger basis sets. The `def2-svp` examples in this chapter are only for showing the syntax.

## Examples in this chapter

The examples are in `examples/11_nmr/`. Enter that directory and run `Direwolf <file>`. A blank result means this example is a larger system and was not rerun.

| File | Contents | Result |
|---|---|---|
| `benzene_nics.inp` | PBE0 / def2-svp ; runtype=nmr, &nmr | E = -231.802217434 Ha |
| `ethylene_jcoupling.inp` | PBE0 / def2-svp ; runtype=nmr, &nmr | E = -78.425324173 Ha |
| `water_nmr.inp` | HF / def2-svp ; runtype=nmr | E = -75.961092483 Ha |
| `water_jcoupling_terms.inp` | HF / def2-svp ; runtype=nmr, &nmr | E = -75.961092483 Ha |
| `water_nics_point.inp` | HF / def2-svp ; runtype=nmr, &nmr | E = -75.961092483 Ha |
