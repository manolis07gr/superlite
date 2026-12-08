#!/usr/bin/env python3
"""Stratified he4p0 shell composition of Dessart, Hillier & Kuncarayakti 2022
(A&A 658, A130) with the Fe group per layer, for Tools/ibn_cds_reference.py.

Input: the curves of their Fig. 4 (log X of He, C, N, O, Mg, Si, Ca, Fe and
the velocity against the mass coordinate, read from the vector paths of the
figure; columns m v he c n o mg si ca fe).  Fig. 4's Fe is the stable iron
(mass average 0.0176, Dessart et al. 2021: 0.016); their 56Ni (0.0445 Msun)
is not plotted and sits in the Fe/He shell (Sect. 4.4).  Here:
  56Ni   in proportion to the Fe of Fig. 4 above its outer (solar) value,
         normalized to M56; decayed 50 % to 56Co, 50 % to 56Fe (Sect. 4.1);
  fe     Fig. 4 Fe + 56Fe;   co  56Co + solar Co/Fe x Fig. 4 Fe;
  ni     11.2 % of the Fe group above its outer value + solar Ni/Fe of the
         outer value (as D22SCoNi);
  ti, cr constants (2.425e-5, 1.127e-4: the uniform twin's);
  ne, s, na fillers 0.4 O, 0.5 Si, 1e-3 O, scaled down where the sum
         exceeds 1; the remainder (sum < 1) to He and O in proportion.
Writes the profile (v and mass fractions, plus co56, the decay carrier).
usage: d22_fig4_profile.py fig4_curves.txt out.prof [--m56 0.0445]
"""
import argparse
import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument('curves'); ap.add_argument('out')
ap.add_argument('--m56', type=float, default=0.0445)
ap.add_argument('--nrow', type=int, default=160)
a = ap.parse_args()
d = np.loadtxt(a.curves)
m, v = d[:, 0], d[:, 1]
X = dict(zip(['he', 'c', 'n', 'o', 'mg', 'si', 'ca', 'fe'], d[:, 2:10].T))
COFE, NIFE = 3.3e-3, 0.057          # solar mass ratios (Asplund et al. 2009)
fe_out = X['fe'][-1]
ex = np.maximum(X['fe'] - fe_out, 0.0)
w = np.trapezoid(ex, m)
x56 = ex * a.m56 / w
x = {k: X[k].copy() for k in X}
x['fe'] = X['fe'] + 0.5 * x56
x['co56'] = 0.5 * x56
x['co'] = 0.5 * x56 + COFE * X['fe']
F = X['fe'] + x56
x['ni'] = 0.112 * np.maximum(F - F[-1], 0.0) + NIFE * F[-1]
x['ti'] = np.full_like(m, 2.425e-5)
x['cr'] = np.full_like(m, 1.127e-4)
fill = {'ne': 0.4 * X['o'], 's': 0.5 * X['si'], 'na': 1e-3 * X['o']}
core = sum(x[k] for k in ['he', 'c', 'n', 'o', 'mg', 'si', 'ca', 'fe', 'co', 'ni', 'ti', 'cr'])
fsum = sum(fill.values())
sc = np.clip((1.0 - core) / fsum, 0.0, 1.0)
for k in fill: x[k] = fill[k] * sc
rest = 1.0 - core - fsum * sc
if np.any(rest < -1e-9): raise SystemExit('Fe group + plotted species exceed 1')
ho = X['he'] + X['o']
x['he'] = X['he'] + rest * X['he'] / ho
x['o'] = X['o'] + rest * X['o'] / ho
EL = ['he', 'c', 'n', 'o', 'ne', 'na', 'mg', 'si', 's', 'ca', 'ti', 'cr', 'fe', 'co', 'ni']
# rows on an even mass grid (the velocity is monotonic in m)
mg = np.linspace(m[0], m[-1], a.nrow)
with open(a.out, 'w') as f:
    f.write('# he4p0 CDS composition, Dessart+22 Fig. 4 with the Fe group per layer (Tools/ibn/d22_fig4_profile.py): '
            '56Ni %.4f Msun in the Fe/He shell (as Fig. 4 Fe above its outer value), 50%% 56Co / 50%% 56Fe; '
            'stable Co, Ni solar-scaled; Ne = 0.4 O, S = 0.5 Si, Na = 1e-3 O fillers, scaled to fit; rest to He, O\n' % a.m56)
    f.write('# v[km/s] ' + ' '.join(EL) + ' co56\n')
    for mm in mg:
        f.write('%9.3f ' % np.interp(mm, m, v) + ' '.join('%.5e' % np.interp(mm, m, x[k]) for k in EL + ['co56']) + '\n')
mtot = m[-1]
for k in EL + ['co56']:
    print('%-5s mass-avg %.4e  inner %.4e  outer %.4e' % (k, np.trapezoid(x[k], m) / mtot, x[k][0], x[k][-1]))
print('fillers scale inner %.3f; rest outer %.2e' % (sc[0], rest[-1]))
