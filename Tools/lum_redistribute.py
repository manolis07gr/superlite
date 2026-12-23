#!/usr/bin/env python3
"""Deposit the 'lumg' energy only where the hydro dissipates it.

The lum column of a SuperLite input structure is L(r) at the inner edge of
each cell; the lumg source (SOURCE/sourceenergy.f90) injects into cell i
dL_i = L_(i+1) - L_i where it is positive, and into the outermost cell
in_L_bol - L_n (that last term is not changed here: L_n is kept).
Outside the shock, L(r) of a radiative-transfer or hydro model can still
grow: that growth is the gas's own reprocessed (diffuse) emission or transfer
noise, not an energy source, and injecting it as heat into thin gas leaves
the thermal balance without a root (CSM_PHYSICS 4.16).

Rule (the same for every class):
  * cells 1..rs2 (the ejecta, whose growth is diffusion, and the shock
    region rs1..rs2) keep their dL;
  * outside rs2 every positive dL is set to 0 (L(r) non-increasing there;
    decreases are kept);
  * the removed energy is added to the shock cells rs1..rs2 in proportion
    to their positive dL (uniformly if none is positive), so L at the outer
    edge, i.e. in_L_bol, is unchanged.

Usage: lum_redistribute.py IN_STR OUT_STR RS1 RS2   (cells 1-based, as
in_shock_rs1/rs2).  Prints what it moves (keep it as the log); OUT_STR has
the header and columns of IN_STR with only the lum column changed.
"""
import sys
import numpy as np

LUMCOL = 7  # x_left x_right vx_left vx_right mass rad_temp temp lum ...


def main():
    if len(sys.argv) != 5:
        sys.exit(__doc__)
    src, dst = sys.argv[1], sys.argv[2]
    rs1, rs2 = int(sys.argv[3]), int(sys.argv[4])
    lines = open(src).read().split('\n')
    head = [l for l in lines if l.startswith('#')]
    rows = [l for l in lines if l.strip() and not l.startswith('#')]
    a = np.array([[float(x) for x in l.split()] for l in rows])
    n = len(a)
    if not 1 <= rs1 <= rs2 < n - 1:
        sys.exit('need 1 <= rs1 <= rs2 < number of cells (%d)' % n)
    L = a[:, LUMCOL]
    dL = np.diff(L)                     # dL[i]: cell i+1 (1-based), cells 1..n-1
    out = np.arange(n - 1) >= rs2       # 0-based: cells rs2+1..n-1
    moved = np.where(out & (dL > 0), dL, 0.0)
    E = moved.sum()
    sh = slice(rs1 - 1, rs2)
    w = dL[sh].clip(0)
    w = w / w.sum() if w.sum() > 0 else np.full(rs2 - rs1 + 1, 1.0 / (rs2 - rs1 + 1))
    dn = dL - moved
    dn[sh] += E * w
    Ln = L[0] + np.r_[0.0, np.cumsum(dn)]
    print('lum_redistribute: %s -> %s, shock cells %d-%d' % (src, dst, rs1, rs2))
    print('  L(inner edge of cell n) %.6e -> %.6e; L(outer edge of cell rs2) %.4e -> %.4e' % (L[-1], Ln[-1], L[rs2], Ln[rs2]))
    print('  moved %.4e erg/s = %.2f%% of L from %d cells outside rs2' % (E, 100 * E / L[-1], (moved > 0).sum()))
    for i in np.nonzero(moved)[0]:
        print('    cell %4d  dL %.4e -> 0' % (i + 1, moved[i]))
    for i in range(rs1 - 1, rs2):
        print('    shock cell %4d  dL %.4e -> %.4e' % (i + 1, dL[i], dn[i]))
    a[:, LUMCOL] = Ln
    with open(dst, 'w') as f:
        f.write('\n'.join(head) + '\n')
        for r in a:
            f.write(' '.join('%.6e' % x for x in r) + '\n')


if __name__ == '__main__':
    main()
