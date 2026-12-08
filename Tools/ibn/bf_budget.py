# bfbudget.py <state> <cell> : bound-free opacity [1/cm] by ion at sample wavelengths (levels share their super-level by Boltzmann)
import sys,re,numpy as np
sys.argv_s=sys.argv[:]; sys.argv=['x','table']; exec(open(__import__('os').path.join(__import__('os').path.dirname(__file__),'nltex_ions_conv.py')).read().split("ROM=")[0])
ROM=['','I','II','III','IV','V','VI','VII','VIII']
st,cell=sys.argv_s[1],int(sys.argv_s[2])
Z,NS,H,X=rd(st); G=groups(Z,NS)
rho=H[cell-1,2]; T=H[cell-1,3]; ne=H[cell-1,4]
# element number densities from input.str mass fractions
d=np.loadtxt('/home/user/superlite/Runs/iin_day20/D22SCoNi/input.str',comments='#')
cols=['he','c','n','o','ne','na','mg','si','s','ca','ti','cr','fe','co','ni']; A=dict(he=4.0026,c=12.011,n=14.007,o=15.999,ne=20.18,na=22.99,mg=24.305,si=28.085,s=32.06,ca=40.078,ti=47.867,cr=51.996,fe=55.845,co=58.933,ni=58.693)
xm={c:d[cell-1,8+i] for i,c in enumerate(cols)}
nel={z:rho*xm[SYM[z]]/(A[SYM[z]]*1.6605e-24) for z in Z}
WL=[700,850,905,950,1000,1100,1200,1300,1400,1500,1600]
kT=0.695*T  # cm^-1
res={}
off=0
for z,ns in zip(Z,NS):
    fs=sorted([a for a in atl if re.fullmatch(SYM[z]+r'\d+\.atom',a)],key=lambda a:int(re.findall(r'\d+',a)[0]))
    s0=off
    for a in fs:
        L=open(ATOMS+'/'+a).read().splitlines()
        stage=int(next(l for l in L if l.startswith('ion ')).split()[1])
        chi=float(next(l for l in L if l.startswith('chi')).split()[1])
        i0=next(i for i,l in enumerate(L) if l.startswith('nlev')); nl=int(L[i0].split()[1])
        lev=[l.split() for l in L[i0+2:i0+2+nl]]; g=np.array([float(t[2]) for t in lev]); E=np.array([float(t[3]) for t in lev]); sl=np.array([int(t[-1]) for t in lev])
        w=g*np.exp(-(E-E.min())/kT); share=np.zeros(nl)
        for k in set(sl): m=sl==k; share[m]=w[m]/w[m].sum()
        npop=nel[z]*X[cell-1,s0+sl-1]*share
        ip=next(i for i,l in enumerate(L) if l.startswith('nphot'))+2; i=ip; kap=np.zeros(len(WL))
        for lv in range(nl):
            t=L[i].split(); n=int(t[1]); dd=np.array([list(map(float,L[j].split()[:2])) for j in range(i+1,i+1+n)]); i+=1+n
            nu0=chi-E[lv]
            for q,wl in enumerate(WL):
                u=(1e8/wl)/nu0
                if u<1: continue
                s=np.interp(u,dd[:,0],dd[:,1]) if u<=dd[-1,0] else dd[-1,1]*(dd[-1,0]/u)**3
                kap[q]+=npop[lv]*s
        res['%s%s'%(SYM[z],ROM[stage])]=kap
        s0+=max(sl)
    off+=ns
es=ne*6.65e-25
print('cell',cell,'T %.0f ne %.2e  kappa_es %.2e'%(T,ne,es))
print('%-7s'%'ion'+''.join('%9d'%w for w in WL))
tot=sum(res.values())
for k,v in sorted(res.items(),key=lambda kv:-kv[1][6]):
    if v.max()>0.03*tot.max(): print('%-7s'%k+''.join('%9.1e'%x for x in v))
print('%-7s'%'total'+''.join('%9.1e'%x for x in tot))
