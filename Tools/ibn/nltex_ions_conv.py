"""ions.py: ion fractions and convergence diagnostics from SuperLite nltex_state files.
usage: ions.py table <state> [elements]     T, n_e, ion fractions per cell
       ions.py conv <state1> <state2> ...   per-iteration changes (ions and states above thresholds)
"""
import sys, re, numpy as np
ATOMS='/home/user/sl_runs/ibnh/atoms_co'
PAR='/home/user/superlite/Runs/iin_day20/D22SCoNi/input.par'
SYM={2:'he',6:'c',7:'n',8:'o',10:'ne',11:'na',12:'mg',14:'si',16:'s',20:'ca',22:'ti',24:'cr',26:'fe',27:'co',28:'ni'}
def rd(f):
    L=open(f).read().splitlines()
    tok=L[2].split()[3:]; Z=[int(t) for t in tok[0::2]]; NS=[int(t) for t in tok[1::2]]
    nst=sum(NS); v=np.array(' '.join(L[4:]).split(),float)
    per=5+nst; v=v.reshape(-1,per)
    return Z,NS,v[:,:5],v[:,5:]
atl=re.search(r"in_nltex_atoms *= *'([^']*)'",open(PAR).read()).group(1).split()
def groups(Z,NS):
    g=[]; o=0
    for z,ns in zip(Z,NS):
        fs=[a for a in atl if re.fullmatch(SYM[z]+r'\d+\.atom',a)]
        fs.sort(key=lambda a:int(re.findall(r'\d+',a)[0]))
        s=o; st=None
        for a in fs:
            txt=open(ATOMS+'/'+a).read().splitlines()
            stage=int(next(l for l in txt if l.startswith('ion ')).split()[1]); st=stage
            i0=next(i for i,l in enumerate(txt) if l.startswith('nlev')); nl=int(txt[i0].split()[1])
            sl=[int(l.split()[-1]) for l in txt[i0+2:i0+2+nl]]
            n=max(sl); g.append((z,stage,slice(s,s+n))); s+=n
        g.append((z,st+1,slice(s,o+ns))); o+=ns
    return g
ROM=['','I','II','III','IV','V','VI','VII','VIII']
if sys.argv[1]=='table':
    Z,NS,H,X=rd(sys.argv[2]); G=groups(Z,NS)
    els=[int(e) for e in sys.argv[3].split(',')] if len(sys.argv)>3 else [2,8,20,26,27]
    hdr='cell   T_e     n_e   '
    cols=[(z,st,sl) for z,st,sl in G if z in els]
    print(hdr+' '.join('%6s'%(SYM[z].capitalize()+ROM[st]) for z,st,sl in cols))
    for c in range(len(H)):
        print('%3d %7.0f %8.2e '%(c+1,H[c,3],H[c,4])+' '.join('%6.3f'%X[c,sl].sum() for z,st,sl in cols))
else:
    S=[rd(f) for f in sys.argv[2:]]; Z,NS=S[0][0],S[0][1]; G=groups(Z,NS)
    T=np.array([s[2][:,3] for s in S]); X=np.array([s[3] for s in S])
    ion=np.array([[X[k][:,sl].sum(1) for z,st,sl in G] for k in range(len(S))])  # (it, ion, cell)
    for k in range(1,len(S)):
        dT=np.abs(T[k]/T[k-1]-1)
        a=ion[k];b=ion[k-1]; m=(a>1e-2)&(b>1e-2); di=np.where(m,np.abs(a/np.maximum(b,1e-300)-1),0).max(0)
        for thr in (1e-4,1e-2):
            m2=(X[k]>thr)&(X[k-1]>thr); ds=np.where(m2,np.abs(X[k]/np.maximum(X[k-1],1e-300)-1),0).max(1)
            if thr==1e-4: ds4=ds
            else: ds2=ds
        print('step %d: median |dT/T| %.3f max %.3f | ion frac>1e-2: median %.3f max %.3f | states>1e-2 median %.3f | states>1e-4 median %.3f'%(k,np.median(dT),dT.max(),np.median(di),di.max(),np.median(ds2),np.median(ds4)))
    if len(S)>=3:
        d=np.diff(np.log(np.maximum(ion,1e-300)),axis=0)  # (step, ion, cell)
        big=(ion[1:]>1e-2).all(0)
        alt=(np.sign(d[1:])==-np.sign(d[:-1])).all(0)&big
        print('ions >1e-2 with alternating changes in all steps:',alt.sum(),'of',big.sum())
if sys.argv[1]=='conv' and len(S)>=3:
    lab=['%s%s'%(SYM[z].capitalize(),ROM[st]) for z,st,sl in G]
    d=np.log(np.maximum(ion[1:],1e-300))-np.log(np.maximum(ion[:-1],1e-300))
    m=(ion[1:]>1e-2)&(ion[:-1]>1e-2); d=np.where(m,d,0)
    # per element, count of cells where it is the largest change in last step
    import collections
    k=len(S)-2
    top=np.argmax(np.abs(d[k]),axis=0)
    print('largest ion change per cell in the last step, by ion:',collections.Counter(lab[i] for i in top).most_common(10))
    for c in range(ion.shape[2]):
        i=top[c]
        print('cell %2d T %6.0f %-6s'%(c+1,T[-1][c],lab[i])+' '.join('%.3f'%v for v in ion[:,i,c]))
