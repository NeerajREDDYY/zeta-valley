"""Referee check 5 (light; reads stored eigenvectors only, no matrix is built).

Question: is <t^2> = (1/2pi) int t^2 F(t)^2 dt (note, statement (iii)) well defined
for a finite matrix?  For large t,  F(t) ~ 2 sin(tL/2)/sqrt(L) * (sum_j xi_j)/t,
so the integral converges only if sum_j xi_j = 0.
We print sum_j xi_j, the discrete moment sum_j xi_j^2 tau_j^2, and the exact
J_1 = sum_j xi_j^2 z^2/(z^2 - tau_j^2) at z = gamma_1 against the two-term value.
"""
import json, sys, glob, os
import mpmath as mp
mp.mp.dps = 60
g1 = mp.mpf('14.134725141734693790457251983562470270784257115699')
T2 = mp.mpf('10.20756475')
for f in sorted(glob.glob('results/exp19/runs/c*_N*.json'),
                key=lambda s: (int(os.path.basename(s).split('_')[0][1:]), int(os.path.basename(s).split('_N')[1].split('.')[0]))):
    d = json.load(open(f))
    keys = list(d.keys())
    vec = None
    for k in keys:
        v = d[k]
        if isinstance(v, list) and len(v) > 50 and isinstance(v[0], (str, float)):
            vec = (k, v)
            break
    if vec is None:
        print(os.path.basename(f), 'no vector; keys:', keys)
        continue
    name, v = vec
    xi = [mp.mpf(x) for x in v]
    c = mp.mpf(d.get('cutoff', d.get('c')))
    L = mp.log(c)
    n = len(xi)
    # decide layout: half vector j = 0..N, or full vector j = -N..N
    N = int(d['N'])
    if n == N + 1:
        full = [(j, xi[j]) for j in range(0, N + 1)]
        w = lambda j: 1 if j == 0 else 2
    elif n == 2 * N + 1:
        full = [(j - N, xi[j]) for j in range(n)]
        w = lambda j: 1
    else:
        print(os.path.basename(f), 'unexpected length', n, 'for N', N, 'key', name)
        continue
    norm = sum(w(j) * x * x for j, x in full)
    s = sum(w(j) * x for j, x in full) / mp.sqrt(norm)
    m2 = sum(w(j) * x * x * (2 * mp.pi * j / L) ** 2 for j, x in full) / norm
    J1 = sum(w(j) * x * x * g1 ** 2 / (g1 ** 2 - (2 * mp.pi * j / L) ** 2) for j, x in full) / norm
    print(f"{os.path.basename(f):16s} key={name:12s} sum_j xi_j = {mp.nstr(s, 6):>14s}   "
          f"sum xi_j^2 tau_j^2 = {mp.nstr(m2, 10)}   J_1(exact, z=gamma_1) = {mp.nstr(J1, 9)}   "
          f"1+<t^2>/gamma_1^2 = {mp.nstr(1 + T2 / g1 ** 2, 9)}")
