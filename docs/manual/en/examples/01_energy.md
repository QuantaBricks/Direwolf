[中文](../../cn/examples/01_energy.md)

# Energy calculation

## What it does

Compute the single-point energy of a fixed structure without moving atoms. The output gives the total energy and its components, for comparing methods, basis sets, or geometries on the same structure.

## Most common: energy of a water molecule

```
&molecule
 functional = 'PBE0'
 baselabel  = 'def2-svp'
&end

&atoms
O    0.0000    0.0000    0.1173
H    0.0000    0.7572   -0.4692
H    0.0000   -0.7572   -0.4692
&end
```

(`examples/01_energy/water_energy.inp`)

Omitting `runtype` gives a single-point energy calculation.

## Options

| Option | Default | Purpose |
|---|---|---|
| `functional` | `'PBE_PBE'` | functional; see [Functionals and accuracy](../modules/functionals.md) |
| `baselabel` | `'def2svp'` | basis set; see [Basis sets](../modules/basis_sets.md) |
| `icharge` | 0 | total charge of the system |
| `imult` | 1 | spin multiplicity 2S+1 |
| `runtype` | `'energy'` | single-point energy; this is the default |

A water cation with charge +1 and one unpaired electron:

```
&molecule
 functional = 'PBE0'
 baselabel  = 'def2-svp'
 icharge    = 1
 imult      = 2
&end

&atoms
O    0.0000    0.0000    0.1173
H    0.0000    0.7572   -0.4692
H    0.0000   -0.7572   -0.4692
&end
```

(`examples/01_energy/water_cation.inp`)

## What you get

The `[SCF]` section of `<name>.out` gives the energy at every cycle. On convergence it prints:

```
  Convergence: dE=-1.397E-09 Hartree, dP= 2.399E-06
  SCF converged
```

`[RESULTS]` gives the total energy and its components:

```
  converged            = Yes
  Total Energy (Hartree)  =        -76.276358283
  Hcore trace (Hartree)   =       -123.085077998
  Ecoul (Hartree)         =         46.894355256
  Exact exchange (Hartree)=         -2.239415794
  Exc (Hartree)           =         -7.035753510
  Nuclear repulsion (Ha)  =          9.189533763
```

`Total Energy (Hartree)` is the single-point total energy. `<name>.json` contains the same result.

The output of the water cation starts with its charge and multiplicity:

```
  Charge:            1   Multiplicity:            2
```

Its total energy is `-75.824462575` Ha.

## Limitations

- A single point computes the energy at the given structure and does not optimize it. For geometry optimization see [Geometry optimization](02_opt.md).
- Forces are not computed by default. To compute forces or optimize, use the corresponding task or write `calc_force`.
- When comparing energies of different structures or methods, keep the method and basis set consistent.

## Examples in this chapter

The examples are in `examples/01_energy/`. Enter that directory and run `Direwolf <file>`. A blank result means this example is a larger system and was not rerun.

| File | Contents | Result |
|---|---|---|
| `water_energy.inp` | PBE0 / def2-svp | E = -76.276358283 Ha |
| `water_cation.inp` | PBE0 / def2-svp ; icharge=1, imult=2 | E = -75.824462575 Ha |
