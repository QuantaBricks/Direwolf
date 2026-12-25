#!/usr/bin/env python3
# Copyright (c) 2026 QuantaBricks
# SPDX-License-Identifier: AGPL-3.0-or-later

"""A Newton-CG finish of the SCF must leave canonical orbitals (SCF.f90, canonicalize_spin): the CPSCF Hessian reads the
orbital energies. Water (closed shell) and the water cation (open shell), PBE0/def2-SVP, RI-J + COSX, frequencies:
 - default (DIIS) against ENGINE_NEWTON=1 (Newton-CG from cycle 3): max |d freq| < 0.5 cm-1 (0.1 measured);
 - with ENGINE_NO_CANON=1 the Newton result must be off by more than 2 cm-1 (6.3 / 8.7 measured), so the test sees the bug.
Usage: python3 run_tests.py [path/to/Direwolf]   (run from anywhere; ~1 min)"""
import os, re, subprocess, sys, tempfile
here = os.path.dirname(os.path.abspath(__file__))
exe = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else os.path.join(here, '..', '..', 'Direwolf')
ATOMS = "O 0.0 0.0 0.117\nH 0.0 0.757 -0.468\nH 0.0 -0.757 -0.468"
cases = [('water', 1, 0), ('water_cation', 2, 1)]
def freqs(d, tag, env_extra):
    f = os.path.join(d, tag + '.inp')
    open(f, 'w').write("&molecule\n imult=%d\n icharge=%d\n functional='PBE0'\n baselabel='def2-svp'\n J='RI'\n K='cosx'\n"
                       " runtype='freq'\n"
                       " n_threads=4\n verbose=1\n&end\n&atoms\n%s\n&end\n" % (MULT, CHG, ATOMS))
    env = dict(os.environ); env.update(env_extra)
    subprocess.run([exe, f], cwd=d, env=env, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    t = open(os.path.join(d, tag + '.out')).read()
    t = t[t.index('[FREQUENCIES]'):]
    return [float(x) for x in re.findall(r'^\s+mode\s+\d+\s+(-?\d+\.\d+)', t, re.M)[6:9]]
bad = 0
with tempfile.TemporaryDirectory() as d:
    for name, MULT, CHG in cases:
        ref = freqs(d, name + '_ref', {})
        can = freqs(d, name + '_can', {'ENGINE_NEWTON': '1'})
        non = freqs(d, name + '_non', {'ENGINE_NEWTON': '1', 'ENGINE_NO_CANON': '1'})
        e_can = max(abs(a - b) for a, b in zip(ref, can)); e_non = max(abs(a - b) for a, b in zip(ref, non))
        ok = len(ref) == 3 and len(can) == 3 and len(non) == 3 and e_can < 0.5 and e_non > 2.0
        bad += not ok
        print('%s %-13s Newton vs DIIS %.2f cm-1 (< 0.5), without canonicalization %.2f cm-1 (> 2)' % ('ok  ' if ok else 'FAIL', name, e_can, e_non))
sys.exit(1 if bad else 0)
