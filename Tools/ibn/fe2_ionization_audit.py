# fe2audit.py <run dir> <cell> : Fe II photoionization per level (group J of output.nltex_jmc x cross-sections), and recombination
import sys,re,numpy as np
run,cell=sys.argv[1],int(sys.argv[2])
sys.argv=['x','table']; exec(open(__import__('os').path.join(__import__('os').path.dirname(__file__),'nltex_ions_conv.py')).read().split("ROM=")[0])
Z,NS,H,X=rd(run+'/output.nltex_state')
L=open(run+'/output.nltex_jmc'); L.readline(); ng,nl,nc=map(int,L.readline().split()[3:]); L.readline()
nb=[]
while len(nb)<ng+1: nb+=list(map(float,L.readline().split()))
nb=np.array(nb); L.readline()
for ic in range(1,nc+1):
    L.readline(); a=[]
    while len(a)<ng: a+=list(map(float,L.readline().split()))
    n=0
    while n<nl: n+=len(L.readline().split())
    if ic==cell: J=np.array(a); break
h=6.62607e-27;k=1.380649e-16;c=2.99792458e10
T=H[cell-1,3]; ne=H[cell-1,4]
A=open(ATOMS+'/fe2.atom').read().splitlines()
chi=float(next(l for l in A if l.startswith('chi')).split()[1])
i0=next(i for i,l in enumerate(A) if l.startswith('nlev')); nlev=int(A[i0].split()[1])
lev=[l.split() for l in A[i0+2:i0+2+nlev]]; g=np.array([float(t[2]) for t in lev]); E=np.array([float(t[3]) for t in lev]); sl=np.array([int(t[-1]) for t in lev]); names=[t[1] for t in lev]
# Fe offset in the state vector
off=0; fe0=None
for z,ns in zip(Z,NS):
    if z==26: fe0=off
    off+=ns
fe1=open(ATOMS+'/fe1.atom').read(); nsl1=max(int(l.split()[-1]) for l in fe1.split('nlev')[1].splitlines()[2:2+int(fe1.split('nlev')[1].split()[0])])
s0=fe0+nsl1
w=g*np.exp(-E*h*c/(k*T)); x=np.zeros(nlev)
for q in set(sl):
    m=sl==q; x[m]=X[cell-1,s0+q-1]*w[m]/w[m].sum()
ip=next(i for i,l in enumerate(A) if l.startswith('nphot'))+2; i=ip
nu_lo=np.minimum(nb[1:],nb[:-1]); nu_hi=np.maximum(nb[1:],nb[:-1]); nuc=0.5*(nu_lo+nu_hi); dnu=nu_hi-nu_lo; lam=c*1e8/nuc
rate=np.zeros(nlev); band=np.zeros((nlev,4))
for lv in range(nlev):
    t=A[i].split(); n=int(t[1]); dd=np.array([list(map(float,A[j].split()[:2])) for j in range(i+1,i+1+n)]); i+=1+n
    nu0=(chi-E[lv])*c
    u=nuc/nu0; m=u>=1
    s=np.where(u<=dd[-1,0],np.interp(u,dd[:,0],dd[:,1]),dd[-1,1]*(dd[-1,0]/np.maximum(u,1e-30))**3)
    gam=4*np.pi*J*s/(h*nuc)*dnu*m
    rate[lv]=gam.sum()
    for b,(a1,a2) in enumerate([(0,504),(504,912),(912,1600),(1600,1e9)]):
        band[lv,b]=gam[(lam>=a1)&(lam<a2)].sum()
fl=x*rate
tot=fl.sum()
print('cell %d T %.0f ne %.2e  Fe II fraction %.3f; ionization per Fe II ion %.3e /s'%(cell,T,ne,x.sum(),tot/max(x.sum(),1e-300)))
print('by band (share): <504 %.2f 504-912 %.2f 912-1600 %.2f >1600 %.2f'%tuple(( (x[:,None]*band).sum(0)/tot)))
o=np.argsort(-fl)[:10]
print(' level  name                         E[eV]  pop/Fe   Gamma[1/s]  share  edge[A]')
for lv in o: print('%5d %-28s %6.2f %.2e %.2e %.3f %7.0f'%(lv+1,names[lv],E[lv]/8065.5,x[lv],rate[lv],fl[lv]/tot,1e8/(chi-E[lv])))
# cumulative share by level energy
Eev=E/8065.5
for cut in (0.5,1.5,3,5):
    print('levels below %.1f eV: share %.2f'%(cut,fl[Eev<cut].sum()/tot))
# which groups ionize the a6D ground (level 1)
LV=int(__import__("os").environ.get("LV","1")); ii=ip
for q_ in range(LV-1):
    ii+=1+int(A[ii].split()[1])
t=A[ii].split(); n=int(t[1]); dd=np.array([list(map(float,A[j].split()[:2])) for j in range(ii+1,ii+1+n)])
nu0=(chi-E[LV-1])*c; u=nuc/nu0; m=u>=1
s=np.where(u<=dd[-1,0],np.interp(u,dd[:,0],dd[:,1]),dd[-1,1]*(dd[-1,0]/np.maximum(u,1e-30))**3)
gam=4*np.pi*J*s/(h*nuc)*dnu*m
o=np.argsort(-gam)[:12]
print('level',LV,': groups that ionize it (lambda, share, J, sigma)')
for q in o: print('   %7.1f A  %.3f  J %.2e  sigma %.2e'%(lam[q],gam[q]/gam.sum(),J[q],s[q]))
