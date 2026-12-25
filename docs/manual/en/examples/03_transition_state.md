[中文](../../cn/examples/03_transition_state.md)

# Transition-state search

Find the highest-energy point along a reaction path (the top of the barrier). Once you have it, you can compute the activation energy, and use a [reaction path IRC](../modules/irc.md) to verify which two molecules it connects.

## Most common: start from a structure close to the transition state

```
&molecule
 runtype    = 'opt'
 functional = 'PBE0'
 baselabel  = 'def2-svp'
&end
&opt
 ts = .true.
&end
&freq
&end
&atoms
 N  0.00000000  0.00000000  0.00000000
 H  0.99931222  0.00000000  0.17776415
 H -0.49965611  0.86542977  0.17776415
 H -0.49965611 -0.86542977  0.17776415
&end
```

This is the transition state for ammonia inversion (`examples/02_transition_state/nh3_ts.inp`). The `&freq` block makes the program compute frequencies at the end as a check.

**What you get**

- the converged transition-state structure;
- the program checks the structure and prints one of:
  - `one imaginary mode - a transition state`: you found it; exactly one imaginary frequency;
  - a WARNING with the number of imaginary frequencies: not a transition state, but a minimum or higher-order saddle point. **Do not use this structure for IRC.**

## The starting structure is poor

Transition-state searches are sensitive to the starting point. If the start is too far from the true transition state, the search often falls into a minimum. A reliable approach is to scan first, then search:

1. run a [scan](02_opt.md) along your guessed reaction coordinate, for example `constraints = 'bond 4 5 1.0 1.6 7'`;
2. find the highest-energy point;
3. use the structure at that point as the start and write `ts = .true.` to search.

## The program climbs in the wrong direction

By default it climbs along the softest vibrational mode at the start. If that is not your reaction coordinate, tell the program which atoms are involved:

```
&opt
 ts        = .true.
 ts_follow = 'bond 1 2'
&end
```

| Syntax | Meaning |
|---|---|
| `'bond 1 2'` | choose the mode with the largest change in the bond length between atoms 1 and 2 |
| `'angle 1 2 3'` | same, for a bond angle |
| `'dihedral 1 2 3 4'` | same, for a dihedral |
| `'atoms 1-3 7'` | choose the mode that moves these atoms most |

Separate multiple items with semicolons.

## The search does not converge halfway through

- recompute the true Hessian more often: `recomp_hess = 3` (every 3 steps);
- start from an xtb Hessian: `hessian = 'xtb'`, inexpensive and preserves its negative curvature;
- for a loose ion-molecule complex, try `coord = 'cart'`.

The initial Hessian is a true Hessian by default (a transition-state search needs negative curvature), so no extra setting is needed.

## Next step: the reaction path (IRC)

Once you have the transition state, walk from it in both directions to confirm it connects the reactant and product you expect:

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
```

Write the transition-state structure (exactly one imaginary frequency) in the atoms block. The output is `<name>.irc.xyz` (the whole path) and `<name>.irc.dat` (energy and force at each point). For the step size, one-sided runs, Hessian recomputation and other options see [reaction path IRC](../modules/irc.md); the examples are in `examples/03_irc/`.

## Examples in this chapter

The examples are in `examples/02_transition_state/`. Enter that directory and run `Direwolf <file>`. A blank result means this example is a larger system and was not rerun.

| File | Contents | Result |
|---|---|---|
| `nh3_ts.inp` | PBE0 / def2-svp ; runtype=opt, &opt, &freq | E = -56.431620316 Ha |
| `nh3_ts_follow.inp` | PBE0 / def2-svp ; runtype=opt, &opt, &freq | E = -56.431620316 Ha |
| `nh3_ts_xtb.inp` | PBE0 / def2-svp ; runtype=opt, &opt, &freq | E = -56.431620307 Ha |
| `sn2_cl_ts_recalc.inp` | PBE0 / def2-svp ; runtype=opt, &opt, &freq | E = -959.672134531 Ha |
