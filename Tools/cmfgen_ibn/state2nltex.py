# state2nltex.py <output.nltex_state> <input.str> <out file> : the ion-fraction table of output.nltex
# (per element: r, T_e, n_e, n_el, the fraction of each stage) from a saved SuperLite state, for runs
# kept only as a state (dc_fix_ionization.py reads this table).  The atom set of nltex_ions_conv.py.
import sys, os, numpy as np
st, strf, out = sys.argv[1:4]
sys.argv = ['x', 'none']
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '../ibn/nltex_ions_conv.py')).read().split("ROM=")[0])
ROMN = ['', 'I', 'II', 'III', 'IV', 'V', 'VI', 'VII', 'VIII']
Z, NS, H, X = rd(st); G = groups(Z, NS)
d = np.loadtxt(strf, comments='#'); r = 0.5*(d[:, 0]+d[:, 1])
cols = ['he','c','n','o','ne','na','mg','si','s','ca','ti','cr','fe','co','ni']
A = dict(he=4.0026,c=12.011,n=14.007,o=15.999,ne=20.18,na=22.99,mg=24.305,si=28.085,s=32.06,ca=40.078,ti=47.867,cr=51.996,fe=55.845,co=58.933,ni=58.693)
with open(out, 'w') as f:
    f.write('# NLTE elements per cell: ion fractions (last = top ion), electron density (from %s)\n' % st)
    for z in Z:
        g = [(s, sl) for zz, s, sl in G if zz == z]
        names = [SYM[z].capitalize()+ROMN[s] for s, sl in g[:-1]] + ['top_Z%d' % z]
        f.write('# element Z = %2d:  r[cm] T[K] ne n_el  %s\n' % (z, '  '.join(names)))
        for c in range(len(H)):
            nel = H[c, 2]*d[c, 8+cols.index(SYM[z])]/(A[SYM[z]]*1.6605e-24)
            f.write(' '.join('%11.4E' % x for x in [r[c], H[c, 3], H[c, 4], nel]+[X[c, sl].sum() for s, sl in g])+'\n')
