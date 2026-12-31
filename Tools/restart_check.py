#!/usr/bin/env python3
"""Flag cells whose T_e jumps at the first solve of a warm-started run.

usage: restart_check.py PARENT CHILD [--jump 0.10] [--quiet 0.01]

PARENT and CHILD are run directories with output.grd_temp (one row per
iteration, row 0 the start).  A cell is flagged when its T_e changes by
more than --jump (relative) in the child's first solve while it changed
by less than --quiet in the parent's last solve: a restart that moves a
settled cell is a restart artifact, not a model result (for example, the
un-averaged first Monte Carlo J of in_nltex_jseed = f with javg > 0,
which can push a thermally bistable layer to its other branch).
Exit status 1 if any cell is flagged.
"""
import argparse
import sys

import numpy as np


def temps(d):
    a = np.atleast_2d(np.loadtxt(d + '/output.grd_temp'))
    if a.shape[0] < 2:
        sys.exit('%s: output.grd_temp has fewer than 2 rows (no finished solve)' % d)
    return a


def main():
    p = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    p.add_argument('parent')
    p.add_argument('child')
    p.add_argument('--jump', type=float, default=0.10)
    p.add_argument('--quiet', type=float, default=0.01)
    a = p.parse_args()
    tp, tc = temps(a.parent), temps(a.child)
    if tp.shape[1] != tc.shape[1]:
        sys.exit('cell counts differ: %d vs %d' % (tp.shape[1], tc.shape[1]))
    start = np.abs(tc[0] / tp[-1] - 1)
    dpar = np.abs(np.log(tp[-1] / tp[-2]))
    dchild = np.abs(np.log(tc[1] / tc[0]))
    print('start T_e vs parent final: max relative difference %.2e' % start.max())
    print('parent last solve: max |dlnT| %.3f; child first solve: max |dlnT| %.3f'
          % (dpar.max(), dchild.max()))
    bad = np.where((dchild > a.jump) & (dpar < a.quiet))[0]
    for i in bad:
        print('  cell %3d: parent %8.0f -> %8.0f, child %8.0f -> %8.0f (%+.1f%%)'
              % (i + 1, tp[-2, i], tp[-1, i], tc[0, i], tc[1, i], 100 * (tc[1, i] / tc[0, i] - 1)))
    print('%d cell(s) flagged (jump > %.0f%% after a parent change < %.1f%%)'
          % (len(bad), 100 * a.jump, 100 * a.quiet))
    sys.exit(1 if len(bad) else 0)


if __name__ == '__main__':
    main()
