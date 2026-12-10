#!/usr/bin/env python3
"""A stratified composition profile of the he12p0 dense shell, for
Tools/ibn_cds_reference.py --comp-profile (an approximate twin of the
Dessart, Hillier & Kuncarayakti 2022 he12p0 CDS model).

The shell masses and average mass fractions of the seven main shells of the
he12p0 ejecta of Ertl et al. (2020) are those of Dessart et al. (2021,
A&A 656, A61, arXiv:2109.12350), Table A.13 (at 200 d; 56Ni decayed).  They are
laid out in Lagrangian mass, inner shell first; Dessart+22 (Sect. 4.1) then
mix them with a boxcar of width 0.06 M_ej run four times through the ejecta,
and put the whole ejecta mass into the Gaussian dense shell.  Here the mixed
profile is mapped to velocity with the cumulative mass of that Gaussian
(centre --vcds, sigma --scds), as ibn_cds_reference.py builds it.

The Fe group at the twin's epoch: 56Ni half decayed (Dessart+22: 50 % 56Co,
50 % 56Fe).  The initial 56Ni of each shell follows from its 56Co at 200 d
(the fraction of 56Ni still in 56Co at 200 d is f_Co = 0.180); co = 59Co +
56Co, fe = stable Fe + 56Fe, ni = 58Ni; the co56 column (56Co alone) carries
the decay power (--decay-col co56).  Ar, K and Sc are left out (no model atoms;
the builder renormalizes each row).

--match <input.str>: scale each element so that the shell's element masses
equal those of a given (uniform) twin, so that only the stratification
changes (the factors are printed).

usage: he12p0_strat_profile.py <out file> [--match input.str] [--vcds 2000 --scds 70 --nmix 4 --wmix 0.06]
"""
import argparse

import numpy as np

MSUN = 1.989e33
# Dessart et al. (2021) Table A.13, he12p0: shell masses [Msun] and average mass fractions
SHELLS = ['Fe/He', 'Si/S', 'O/Si', 'O/Ne/Mg', 'O/C', 'O/C/He', 'C/He/O']
MASS = [0.114, 0.057, 0.261, 2.727, 0.438, 1.581, 0.143]
TAB = {
    'he':   [0.185, 7.76e-06, 2.50e-06, 2.08e-06, 1.01e-03, 0.107, 0.296],
    'c':    [4.38e-06, 3.81e-05, 5.96e-03, 0.055, 0.241, 0.422, 0.496],
    'n':    [1.58e-07, 3.68e-07, 6.30e-06, 7.24e-05, 2.03e-05, 5.59e-06, 3.50e-07],
    'o':    [1.24e-05, 0.056, 0.760, 0.654, 0.728, 0.448, 0.189],
    'ne':   [1.45e-05, 4.04e-05, 0.020, 0.235, 0.018, 0.015, 0.015],
    'na':   [8.35e-07, 7.91e-07, 1.17e-04, 8.46e-03, 2.35e-04, 1.75e-04, 1.49e-04],
    'mg':   [2.63e-05, 1.94e-04, 0.026, 0.043, 8.66e-03, 4.17e-03, 9.96e-04],
    'si':   [0.022, 0.502, 0.147, 3.20e-03, 9.18e-04, 8.94e-04, 8.33e-04],
    's':    [0.020, 0.269, 0.034, 2.75e-04, 2.60e-04, 3.29e-04, 4.07e-04],
    'ca':   [9.97e-03, 0.033, 1.06e-03, 3.30e-05, 3.73e-05, 5.13e-05, 7.02e-05],
    'ti':   [3.81e-04, 6.09e-05, 2.68e-05, 6.16e-06, 5.89e-06, 4.36e-06, 3.49e-06],
    'cr':   [1.48e-03, 8.66e-04, 5.18e-05, 1.42e-05, 1.55e-05, 1.80e-05, 1.94e-05],
    'fe200': [0.535, 0.078, 7.69e-04, 7.64e-04, 8.72e-04, 1.19e-03, 1.36e-03],
    'co56_200': [0.115, 8.81e-03, 1.37e-09, 4.48e-12, 3.90e-13, 1.37e-13, 1.17e-14],
    'co59': [1.93e-03, 2.21e-03, 1.78e-04, 1.84e-04, 1.48e-04, 1.06e-04, 1.69e-05],
    'ni58': [0.049, 3.55e-03, 6.58e-04, 5.10e-04, 4.34e-04, 1.93e-04, 7.93e-05],
}
EL = ['he', 'c', 'n', 'o', 'ne', 'na', 'mg', 'si', 's', 'ca', 'ti', 'cr', 'fe', 'co', 'ni']


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('out')
    ap.add_argument('--match', default=None)
    ap.add_argument('--vcds', type=float, default=2000.0)
    ap.add_argument('--scds', type=float, default=70.0)
    ap.add_argument('--nmix', type=int, default=4)
    ap.add_argument('--wmix', type=float, default=0.06, help='boxcar width [M_ej]')
    a = ap.parse_args()

    # the Fe group at the twin's epoch (56Ni half decayed)
    tni, tco, t = 8.8, 111.3, 200.0
    fco = tco / (tco - tni) * (np.exp(-t / tco) - np.exp(-t / tni))
    x56 = np.array(TAB['co56_200']) / fco
    sh = {e: np.array(TAB[e], float) for e in EL if e in TAB}
    sh['fe'] = np.array(TAB['fe200']) - (x56 - np.array(TAB['co56_200'])) + 0.5 * x56
    sh['co'] = np.array(TAB['co59']) + 0.5 * x56
    sh['ni'] = np.array(TAB['ni58'])
    sh['co56'] = 0.5 * x56

    # the shells in Lagrangian mass, boxcar-mixed
    mej = sum(MASS)
    n = 5321
    m = (np.arange(n) + 0.5) * mej / n
    edges = np.concatenate([[0.0], np.cumsum(MASS)])
    k = np.clip(np.searchsorted(edges, m, side='right') - 1, 0, len(MASS) - 1)
    X = {e: sh[e][k] for e in sh}
    hw = max(1, int(round(0.5 * a.wmix * mej / (mej / n))))
    for _ in range(a.nmix):
        for e in X:
            xp = np.concatenate([np.full(hw, X[e][0]), X[e], np.full(hw, X[e][-1])])
            c = np.cumsum(np.concatenate([[0.0], xp]))
            X[e] = (c[2 * hw + 1:] - c[:-2 * hw - 1]) / (2 * hw + 1)

    if a.match:
        s = np.loadtxt(a.match, skiprows=3)
        names = open(a.match).read().splitlines()[2].split()[9:]
        w = s[:, 4] * (s[:, 2] / 1e5 < a.vcds + 6 * a.scds)
        ref = {e: np.sum(w * s[:, 8 + i]) / MSUN for i, e in enumerate(names)}
        print('element  stratified [Msun]  match [Msun]  factor')
        for e in EL:
            mm = np.sum(X[e]) * mej / n
            f = ref.get(e, 0.0) / mm if mm > 0 else 1.0
            print('%-3s %12.4e %12.4e %8.3f' % (e, mm, ref.get(e, 0.0), f))
            X[e] = X[e] * f
            if e == 'co':
                X['co56'] = X['co56'] * f

    # Lagrangian mass -> velocity in the Gaussian shell
    vf = np.linspace(a.vcds - 8 * a.scds, a.vcds + 8 * a.scds, 20001)
    dm = vf ** 2 * np.exp(-0.5 * ((vf - a.vcds) / a.scds) ** 2)
    cm = np.cumsum(dm)
    cm = (cm - cm[0]) / (cm[-1] - cm[0]) * mej
    vm = np.interp(m, cm, vf)
    sel = np.unique(np.concatenate([np.arange(0, n, 25), [n - 1]]))
    with open(a.out, 'w') as f:
        f.write('# he12p0 stratified shell: Dessart+21 Table A.13 shells, boxcar %.3f M_ej x %d, Gaussian shell '
                '%g +- %g km/s%s\n' % (a.wmix, a.nmix, a.vcds, a.scds, ', element masses matched to ' + a.match if a.match else ''))
        f.write('# v[km/s] ' + ' '.join(EL) + ' co56\n')
        for i in sel:
            f.write('%10.3f ' % vm[i] + ' '.join('%.5e' % X[e][i] for e in EL + ['co56']) + '\n')
    print('wrote', a.out, len(sel), 'rows; f_Co(200 d) = %.3f' % fco)


if __name__ == '__main__':
    main()
