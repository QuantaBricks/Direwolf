[中文](../../cn/modules/irc.md)

# Reaction path (IRC)

Starting from a transition state, follow the path of steepest descent in both directions until reaching the reactant and product. Use it to confirm which two molecules the transition state connects, and to obtain the reaction energy curve.

**Prerequisite**: the input structure must be a transition state (exactly one imaginary frequency). Obtain it first with [Transition-state search](../examples/03_transition_state.md).

## Most common

```
&molecule
 runtype    = 'irc'
 functional = 'PBE0'
 baselabel  = 'def2-svp'
&end
&irc
 step       = 0.10
 max_points = 40
&end
&atoms
 N  -0.000003093  -0.000010744   0.133432833
 H   1.002847340   0.000019346   0.133518868
 H  -0.501408573   0.868493101   0.132825291
 H  -0.501435674  -0.868501703   0.133515457
&end
```

(`examples/03_irc/nh3_irc.inp`)

`irc` cannot be combined with `opt` or `freq` in the same `runtype`.

**What you get**

| File | Contents |
|---|---|
| `<name>.irc.xyz` | the whole path from the reactant end through the transition state to the product end, playable in a molecular viewer |
| `<name>.irc.dat` | path length, energy, energy relative to the transition state (kcal/mol), and force at every point |

Plotting: `python3 examples/03_irc/plot_irc.py <name>` draws the energy curve and the distances that change most.

`[IRCRESULT]` in the output file explains why each direction stopped.

## Following only one side

```
&irc
 direction = 'forward'     ! 或 'backward'
&end
```

## The path ends before reaching the minimum

The program stops when the bond orders no longer change. At this point the molecule is recognizable as the reactant or product, but is not yet a strict minimum. To get the minimum, run an [optimization](../examples/02_opt.md) on the endpoint structure. If the path is too short, increase `max_points`.

## More options (`&irc`)

| Option | Default | Purpose |
|---|---|---|
| `step` | 0.10 | arc length per point (amu^1/2·bohr); increase for a coarser path, decrease for a finer one |
| `max_points` | 50 | maximum number of points per direction |
| `recomp_hess` | 5 | recompute the Hessian every N points; 0 means only at the transition state |
| `max_force` | 3e-4 | stop when the maximum force falls below this, Hartree/bohr |
| `bond_order_change` | 0.01 | stop when the bond-order change is below this for the last 3 points; 0 turns it off |
| `corrector` | on | apply a corrector step at each point, with no extra calculation cost |

## Cases verified to work

Open-shell systems, heavy atoms with ECPs, and reactions in aqueous solvent all work. Examples are in `examples/03_irc/`: ammonia inversion, HCN↔HNC, H+H2, Pd+H2, Cl⁻+CH3Cl (in water), I⁻+CH3I, SnH3+C2H4.

## Examples in this chapter

The examples are in `examples/03_irc/`. Enter that directory and run `Direwolf <file>`. A blank result means this example is a larger system and was not rerun.

| File | Contents | Result |
|---|---|---|
| `h3_irc.inp` | PBE0 / def2-svp ; runtype=irc, &irc |  |
| `hcn_hnc_irc.inp` | PBE0 / def2-svp ; runtype=irc, &irc |  |
| `nh3_irc.inp` | PBE0 / def2-svp ; runtype=irc, &irc |  |
| `pd_h2_irc.inp` | PBE0 / def2-svp ; runtype=irc, &irc |  |
| `pd_pme3_h2_irc.inp` | PBE0 / def2-svp ; runtype=irc, &irc |  |
| `sn2_cosmo_irc.inp` | PBE0 / def2-svp ; runtype=irc, &irc, &cosmo |  |
| `sn2_iodide_irc.inp` | PBE0 / def2-svp ; runtype=irc, &irc |  |
| `snh3_c2h4_irc.inp` | PBE0 / def2-svp ; runtype=irc, &irc |  |
