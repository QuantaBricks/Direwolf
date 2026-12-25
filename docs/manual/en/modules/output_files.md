[中文](../../cn/modules/output_files.md)

# Output files: RESP charges, cube, Molden, checkpoints

## What it does

Write RESP charges and a Molden orbital file by default, write electron-density and electrostatic-potential cube files when requested, and save and read checkpoints for restarting.

## Most common: output RESP charges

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

(`examples/13_output_files/water_resp.inp`)

RESP charges are on by default; no option is needed.

## Options

`&output` block:

| Option | Default | Purpose |
|---|---|---|
| `resp_charges_on` | on | fit and output RESP charges, adding a `RESP_q` column to the atom table; write `.false.` to skip |
| `cube` | off when omitted | write cube files; this chapter writes `'den, esp'` to get both density and electrostatic potential |
| `write_molden` | on | write a Molden orbital file; write `.false.` to skip |
| `molden_file` | input file prefix plus `.molden` | name of the Molden file |

Write both density and electrostatic-potential cubes, and turn off RESP charges and the Molden file:

```
&output
 cube           = 'den, esp'
 resp_charges_on = .false.
 write_molden   = .false.
&end
```

(`examples/13_output_files/water_cube.inp`)

Change the Molden file name:

```
&output
 molden_file = 'water_orbitals.molden'
&end
```

(`examples/13_output_files/water_molden.inp`)

`&checkpoint` block:

| Option | Default | Purpose |
|---|---|---|
| `chk_read` | off | read the density matrix from `chk_file` as the SCF initial guess |
| `chk_write` | off | write the density matrix to `chk_file` after SCF converges |
| `chk_file` | — | checkpoint file name |

Write a checkpoint:

```
&checkpoint
 chk_write = .true.
 chk_file = 'water.chk'
&end
```

(`examples/13_output_files/water_chkwrite.inp`)

Read a checkpoint:

```
&checkpoint
 chk_read = .true.
 chk_file = 'water.chk'
&end
```

(`examples/13_output_files/water_chkread.inp`)

Run `water_chkwrite.inp` first to create `water.chk`, then run `water_chkread.inp`.

## What you get

Every run writes `<name>.out`, plus `<name>.json` (machine-readable results) and `<name>.bib` (citation information).

### RESP charges

The default atom table in `[RESULTS]` has one extra column, `RESP_q`:

```
  Atom    Z  Mulliken_q    Lowdin_q      RESP_q
       1    8   -0.305362   -0.143682   -0.728047
       2    1    0.152681    0.071841    0.364024
       3    1    0.152681    0.071841    0.364024
```

This is a two-stage RESP fit. Before `[RESULTS]` the output also prints a summary such as the number of fit grid points. With `resp_charges_on = .false.` the atom table has only the two columns `Mulliken_q` and `Lowdin_q`.

### Cube files

`cube = 'den, esp'` writes two cube files:

- `<name>.den.cube`: electron density, in e/bohr³;
- `<name>.esp.cube`: electrostatic potential, in Eh/e.

Messages in the output:

```
  cube file written: water_cube.den.cube, 301950 points, spacing 0.200 bohr
```

```
  cube potential from the RI-J fitted density; against the exact density at 512 grid points:
  max |dV|  2.60E-03 rms  8.94E-04 Eh/e
```

```
  cube file written: water_cube.esp.cube, 301950 points, spacing 0.200 bohr
```

With the default RI-J enabled, `esp` uses the fitted density for the potential, and the output prints the maximum and RMS difference from the exact-density potential over 512 points. The start of a cube file gives the grid and units:

```
Direwolf cube: electron density (e/bohr^3)
grid 301950 points: 75 61 66 spacing  0.200 bohr
```

```
Direwolf cube: electrostatic potential (Eh/e)
```

The grid box extends 6 bohr beyond the molecule, with default spacing 0.2 bohr. For larger molecules the spacing is coarsened automatically, with a cap of about 3×10⁶ points.

### Molden file

A Molden file is written by default with the name `<name>.molden`. `molden_file` changes the path; the example writes `water_orbitals.molden`. The file begins:

```
[Molden Format]
[Atoms] AU
O     1    8        0.0000000000        0.0000000000        0.0000000000
```

It contains the basis set in `[GTO]` and the orbitals in `[MO]`, and can be opened in any molecular viewer that supports Molden format. Writing `write_molden = .false.` prevents this file from being written.

### Checkpoints

`chk_write = .true.` writes the converged density matrix to `chk_file`. A later run reads the same file as its initial guess with `chk_read = .true.`. The reading run has an extra line at the start of `[SCF]`:

```
[SCF]
  Checkpoint-file warm-start initial guess
```

This example starts at the converged energy from cycle 1:

```
  Convergence: dE=-2.842E-14 Hartree, dP= 2.084E-08
  SCF converged
```

Reading a checkpoint only changes the initial guess; SCF still runs as usual. Checkpoints store the density matrix, not orbitals.

## Limitations

- A checkpoint file is an unformatted binary density matrix. If the basis set or molecule changes so the dimensions do not match, the program falls back to the default guess without an error. A missing `chk_file` also falls back to the default guess without an error.
- `write_molden = .false.` suppresses the Molden file; writing `molden_file` then produces no file.
- `cube` writes the converged wavefunction cube in a single-point run; in an optimization or IRC it writes the cube of the last step.
- For atoms with an ECP, the `den` and `esp` nuclei use effective charges only, and the density contains only valence electrons.


## Examples in this chapter

The examples are in `examples/13_output_files/`. Enter that directory and run `Direwolf <file>`. A blank result means this example is a larger system and was not rerun. `water_chkread.inp` requires running `water_chkwrite.inp` first to create `water.chk`.

| File | Contents | Result |
|---|---|---|
| `ibuprofen_resp.inp` | Two-stage RESP (restrained ESP-fit) charges on ibuprofen, matching — B3LYP / def2svp ; &output |  |
| `water_chkread.inp` | PBE_PBE / 6-31g ; &checkpoint | E = -76.298303632 Ha |
| `water_chkwrite.inp` | PBE_PBE / 6-31g ; &checkpoint | E = -76.298303632 Ha |
| `water_cube.inp` | PBE_PBE / 6-31g ; &output cube | E = -76.298303632 Ha |
| `water_molden.inp` | PBE_PBE / 6-31g ; &output molden_file | E = -76.298303632 Ha |
| `water_resp.inp` | PBE0 / def2-svp ; &output | E = -76.276358283 Ha |
