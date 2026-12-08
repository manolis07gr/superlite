# alpha.py <atom> : total recombination coefficient into the ion (Milne, LTE ratio, g of the next ion ground) vs T
import sys,numpy as np
f=sys.argv[1]; L=open(f).read().splitlines()
chi=float([l for l in L if l.startswith('chi')][0].split()[1]); gion=float([l for l in L if l.startswith('gion')][0].split()[1])
i0=[i for i,l in enumerate(L) if l.startswith('nlev')][0]; nl=int(L[i0].split()[1])
lev=[l.split() for l in L[i0+2:i0+2+nl]]; g=np.array([float(t[2]) for t in lev]); E=np.array([float(t[3]) for t in lev])
ip=[i for i,l in enumerate(L) if l.startswith('nphot')][0]+2
h=6.62607e-27;c=2.99792e10;k=1.380649e-16;me=9.10938e-28
cs={}
i=ip
while i<len(L) and len(cs)<nl:
    t=L[i].split(); lvl,n=int(t[0]),int(t[1]); d=np.array([list(map(float,L[j].split()[:2])) for j in range(i+1,i+1+n)]); cs[lvl]=d; i+=1+n
for T in [5000,7000,10000,12000,15000,20000]:
    tot=0; totg=0
    for lv in range(1,nl+1):
        nu0=(chi-E[lv-1])*c
        d=cs[lv]; u=d[:,0]; s=d[:,1]
        # extend nu^-3 to u=50
        uu=np.concatenate([u,np.geomspace(u[-1]*1.01,50,60)]); ss=np.concatenate([s,s[-1]*(u[-1]/np.geomspace(u[-1]*1.01,50,60))**3])
        nu=uu*nu0
        # alpha = (4pi/c^2) (g/gion) (h^2/(2pi me k T))^1.5 exp(h nu0/kT) int sigma nu^2 exp(-h nu/kT) dnu
        phi=(g[lv-1]/gion)*(h*h/(2*np.pi*me*k*T))**1.5
        a=4*np.pi/c**2*phi*np.trapezoid(ss*nu**2*np.exp(-h*(nu-nu0)/(k*T)),nu)
        tot+=a
        if lv==1: a1=a
    print('T %6d alpha_tot %.3e  (ground %.2e)'%(T,tot,a1))
