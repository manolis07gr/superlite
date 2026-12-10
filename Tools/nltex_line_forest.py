#!/usr/bin/env python3
# usage: nltex_line_forest.py <atom dir> <run dir> <cells,comma> <wavelengths,comma> [window km/s]
# needs <run dir>/output.nltex_state and output.profile
# Sobolev tau of every model-atom line in a cell (superlevel fractions split by Boltzmann),
# then the lines near given wavelengths: which ones overlap C II 1335 / Mg II 2800 etc.
import sys, numpy as np, glob, os
atoms, d, cells = sys.argv[1], sys.argv[2], [int(x) for x in sys.argv[3].split(',')]
targets=[float(x) for x in sys.argv[4].split(',')]; win=float(sys.argv[5]) if len(sys.argv)>5 else 300.  # km/s
sym={1:'h',2:'he',6:'c',7:'n',8:'o',10:'ne',11:'na',12:'mg',14:'si',16:'s',18:'ar',20:'ca',22:'ti',24:'cr',26:'fe',27:'co',28:'ni'}
L=open(d+'/output.nltex_state').read().splitlines(); tok=L[2].split()[3:]; Z=[int(t) for t in tok[0::2]]; NS=[int(t) for t in tok[1::2]]
nst=sum(NS); v=np.array(' '.join(L[4:]).split(),float); nc=v.size//(5+nst); v=v.reshape(nc,5+nst)
P=np.loadtxt(d+'/output.profile'); tt=P[:,1]/P[:,3]
cols=open(d+'/output.profile').readline().split()[1:]
def readatom(f):
    t=open(f).read().splitlines(); i0=next(i for i,l in enumerate(t) if l.startswith('nlev')); nl=int(t[i0].split()[1])
    lv=[]; i=i0+1
    while len(lv)<nl:
        a=t[i].split(); i+=1
        if a and a[0][0].isdigit(): lv.append((float(a[2]),float(a[3]),int(a[4])))
    j=next(k for k,l in enumerate(t) if l.startswith('nline')); n=int(t[j].split()[1]); ln=[]; k=j+1
    while len(ln)<n:
        a=t[k].split(); k+=1
        if a and a[0][0].isdigit(): ln.append((int(a[0]),int(a[1]),float(a[2]),abs(float(a[4]))))
    return lv,ln
import re
par=open(d+'/input.par').read()  # only the model atoms the run used (in_nltex_atoms)
used=set(re.findall(r'(\w+?\d+)\.atom',par.split('in_nltex_atoms')[1].split('\n')[0])) if 'in_nltex_atoms' in par else None
off=0; info=[]
for z,ns in zip(Z,NS):
    s=off
    for k in range(1,z+2):  # (an element's model atoms may start above the neutral, e.g. Co II)
        f='%s/%s%d.atom'%(atoms,sym[z],k)
        if not os.path.exists(f) or (used is not None and '%s%d'%(sym[z],k) not in used): continue
        lv,ln=readatom(f); nsl=max(x[2] for x in lv); info.append((z,k,s,lv,ln)); s+=nsl
    off+=ns
hc_k=1.4388
for c in cells:
    T=v[c,3]; rho=P[c,5]; out=[]
    for (z,k,s,lv,ln) in info:
        el=sym[z]; X=P[c,cols.index(el)] if el in cols else 0
        A={'he':4,'c':12,'n':14,'o':16,'ne':20,'na':23,'mg':24.3,'si':28.1,'s':32,'ca':40.1,'fe':55.8,'co':58.9,'h':1.008,'ar':39.9,'ti':47.9,'cr':52.0,'ni':58.7}[el]
        nel=rho*X/(A*1.6605e-24)
        g=np.array([x[0] for x in lv]); E=np.array([x[1] for x in lv]); sl=np.array([x[2] for x in lv])-1
        w=g*np.exp(-hc_k*E/T); W=np.zeros(sl.max()+1); np.add.at(W,sl,w)
        n=nel*v[c,5+s+sl]*w/W[sl]
        for (l,u,f,lam) in ln:
            nl,nu=n[l-1],n[u-1]
            tau=0.02654*f*lam*1e-8*tt[c]*(nl-g[l-1]/g[u-1]*nu)
            out.append((lam,tau,'%s%d %d-%d'%(el,k,l,u)))
    out.sort()
    lam=np.array([o[0] for o in out])
    print('== cell %d  v %.0f  T %.0f'%(c,P[c,2]/1e5,T))
    for t0 in targets:
        m=np.abs(lam/t0-1)*3e5<win
        sel=[out[i] for i in np.where(m)[0]]
        big=[x for x in sel if x[1]>1]
        print('  near %.1f (+-%d km/s): %d lines, %d with tau>1, sum tau %.2e'%(t0,win,len(sel),len(big),sum(x[1] for x in sel)))
        for x in sorted(sel,key=lambda q:-q[1])[:6]: print('     %9.2f %9.2e %s  dv %+6.0f'%(x[0],x[1],x[2],(x[0]/t0-1)*3e5))
