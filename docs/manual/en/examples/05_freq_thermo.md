[中文](../../cn/examples/05_freq_thermo.md)

# Frequencies and thermochemistry

Compute molecular vibrational frequencies. There are three uses:

1. verify that an optimized structure is a true minimum (no imaginary frequencies) or a transition state (exactly one imaginary frequency);
2. obtain the IR spectrum;
3. obtain thermodynamic quantities: zero-point energy, enthalpy, entropy, free energy.

## Most common: optimize then compute frequencies

```
&molecule
 functional = 'B3LYP'
 baselabel  = 'def2-svp'
 runtype    = 'opt, freq'
&end
&atoms
 O    0.0000    0.0000    0.1500
 H    0.0000    0.7700   -0.4800
 H    0.0000   -0.7700   -0.4800
&end
```

To compute frequencies on an existing structure only: `runtype = 'freq'`. **The structure must already be optimized**, otherwise the frequencies have no meaning.

## What you get

In the output file:

| Block | What to look at |
|---|---|
| `[FREQUENCIES]` | all frequencies, cm⁻¹. **Negative numbers are imaginary frequencies**. The first 6 (5 for linear molecules) are translations and rotations near 0 |
| `[NORMALMODES]` | each mode's frequency, IR intensity (km/mol), and atomic displacement directions |
| `[IR]` | IR peak positions and intensities |
| `[THERMO]` | zero-point energy, thermal corrections (E, H, G), entropy |

There are also three files, named after the output file (`water.out` gives `water.*`):

- `water.freq.molden`: view vibration animations in Molden, Jmol, or Avogadro;
- `water.hess`: Hessian matrix;
- `water.modes.csv`: displacements of every atom in every mode.

## How to read the results

| What you see | Meaning |
|---|---|
| no imaginary frequencies | a minimum; usable |
| one small imaginary frequency (tens of cm⁻¹) | usually not fully optimized. Re-optimize with `convergence = 'tight'` and recompute |
| one large imaginary frequency | correct if you are looking for a transition state; if you seek a minimum, you landed on a saddle point; perturb along the imaginary mode and re-optimize |
| several imaginary frequencies | not the desired structure |

## Free energy

`[THERMO]` in the output uses 298.15 K and 1 atm by default.

**For reaction free energies in solution**: add a solvent and change the standard state to 1 mol/L:

```
&freq
 concentration = 1.0
&end
&cosmo
 solvent = 'water'
&end
```

The 1 mol/L free energy is 1.894 kcal/mol above the 1 atm value (298.15 K).

**Changing the temperature**:

```
&freq
 temperature = 350.0
&end
```

Vibrational entropy uses quasi-RRHO (smoothing below 100 cm⁻¹), and the rotational symmetry number is detected automatically. Imaginary modes and modes at or below 1 cm⁻¹ are excluded from the vibrational sums; the output lists them.

## Limitations

- `K = 'RI'` cannot be used; use the default `cosx` or `'exact'`;
- external point charges cannot be added;
- for IR intensities in solvent, main peaks are accurate to about 10%.


## Examples in this chapter

The examples are in `examples/07_freq_thermo/`. Enter that directory and run `Direwolf <file>`. A blank result means this example is a larger system and was not rerun.

| File | Contents | Result |
|---|---|---|
| `water_freq.inp` | B3LYP / def2-svp ; runtype=freq |  |
| `water_opt_freq.inp` | B3LYP / def2-svp ; runtype=opt, freq | E = -76.358408006 Ha |
