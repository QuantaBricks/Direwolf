[中文](../../cn/modules/polarizability.md)

# Polarizability

## What it does

Compute the static dipole polarizability tensor of closed-shell molecules. With `polar_omega`, also compute the dynamic polarizability at specified frequencies.

## Most common: static polarizability of water

```
&molecule
 functional = 'PBE0'
 baselabel  = 'def2-svp'
 J          = 'RI'
 K          = 'cosx'
 runtype    = 'polar'
&end

&atoms
O    0.0000    0.0000    0.1173
H    0.0000    0.7572   -0.4692
H    0.0000   -0.7572   -0.4692
&end
```

(`examples/12_polarizability/water_polar.inp`)

## Options

| Option | Default | Purpose |
|---|---|---|
| `runtype` | — | write `'polar'` to compute polarizability |
| `polar_omega` | — | frequencies of the dynamic polarizability; numbers in a.u., or with a unit such as `'589nm'`; separate multiple values with commas |

Compute static and dynamic polarizabilities at two frequencies together:

```
&molecule
 functional  = 'PBE0'
 baselabel   = 'def2-svp'
 J           = 'RI'
 K           = 'cosx'
 runtype     = 'polar'
 polar_omega = '0.05, 589nm'
&end
```

(`examples/12_polarizability/water_polar_dynamic.inp`)

To compute polarizability in solvent, add a `&cosmo` block to the input:

```
&cosmo
 solvent = 'water'
&end
```

(`examples/12_polarizability/water_polar_cosmo.inp`)

## What you get

The output file `<name>.out` gets a `[POLARIZABILITY]` block. It gives the 3×3 tensor `alpha_ij = -d²E/dF_i dF_j` (a.u.), the isotropic value `(xx+yy+zz)/3`, and the anisotropy; the latter two are given in both a.u. and Å³. The static result for water:

```
[POLARIZABILITY]
  Static dipole polarizability (a.u.), alpha_ij = -d2E/dF_i dF_j
                      x             y             z
      x        3.1332       -0.0000       -0.0000
      y       -0.0000        7.0267        0.0000
      z       -0.0000        0.0000        5.2605
  Isotropic   (xx+yy+zz)/3 =       5.1401 a.u. =       0.7617 A^3
  Anisotropy               =       3.3767 a.u. =       0.5004 A^3
  Coupled-perturbed iterations: 24
```

The `polarizability` section of `<name>.json` contains the same tensor and isotropic value.

When `polar_omega` is written, the static result is followed by one dynamic tensor section per frequency. The `0.05` a.u. result from `water_polar_dynamic.inp`:

```
  Dynamic dipole polarizability (a.u.) at omega =   0.050000 a.u. =    1.3606 eV =     911.27 nm
                      x             y             z
      x        3.1568       -0.0000       -0.0000
      y       -0.0000        7.0705        0.0000
      z       -0.0000        0.0000        5.3005
  Isotropic   (xx+yy+zz)/3 =       5.1759 a.u. =       0.7670 A^3
  Anisotropy               =       3.3945 a.u. =       0.5030 A^3
```

The second frequency in the same input, `589nm`, corresponds to `0.077357` a.u., `2.1050` eV, `589.00 nm`, with isotropic value `5.2279 a.u. = 0.7747 A^3` and anisotropy `3.4190 a.u. = 0.5066 A^3`. Dynamic results are also in `polarizability.dynamic` of `<name>.json`.

For water in solvent (`water_polar_cosmo.inp`), an extra line `Solvent: equilibrium (static eps) for the static tensor` follows the isotropic value, and the static isotropic value is `5.4804 a.u. = 0.8121 A^3`.

## Limitations

- Closed-shell systems only. An open-shell reference stops with `polarizability: open-shell references are not implemented`.
- `runtype = 'polar'` cannot be combined with `'opt'`. Optimize the structure first, then compute polarizability separately on the optimized structure.
- Frequencies that are too high, entering the first-excitation region, stop the run with an error (water PBE0/def2-svp at `omega = 0.30` a.u. stops with `dynamic polarizability: omega beyond the first excitation (resonance region)`).
- The polarizability response is solved on the SCF grid. With functionals that include VV10 nonlocal correlation, the response omits the VV10 nonlocal kernel and the output prints a `Note` at the end.

## Examples in this chapter

The examples are in `examples/12_polarizability/`. Enter that directory and run `Direwolf <file>`. A blank result means this example is a larger system and was not rerun.

| File | Contents | Result |
|---|---|---|
| `water_polar.inp` | PBE0 / def2-svp ; runtype=polar | E = -76.276358283 Ha |
| `water_polar_cosmo.inp` | PBE0 / def2-svp ; runtype=polar, &cosmo | E = -76.284707371 Ha |
| `water_polar_dynamic.inp` | PBE0 / def2-svp ; runtype=polar, polar_omega | E = -76.276358283 Ha |
