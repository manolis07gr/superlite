import numpy as np, glob, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
def ccm(lam,R=3.1):  # Cardelli+89 optical/NIR A_lam/A_V
    x=1e4/lam; y=x-1.82
    a=np.where(x<1.1,0.574*x**1.61,1+0.17699*y-0.50447*y**2-0.02427*y**3+0.72085*y**4+0.01979*y**5-0.77530*y**6+0.32999*y**7)
    b=np.where(x<1.1,-0.527*x**1.61,1.41338*y+2.28305*y**2+1.07233*y**3-5.38434*y**4-0.62251*y**5+5.30260*y**6-2.09002*y**7)
    return a+b/R
def obs(sn,mjd,z,ebv):
    cand=[]
    for p in glob.glob(f'/home/user/obs/spec/{sn}_{mjd}*'):
        w=np.loadtxt(p)[:,0]
        if w.min()<4500 and w.max()>6800: cand.append((w.max()-w.min(),p))
    f=max(cand)[1]; d=np.loadtxt(f); d=d[np.argsort(d[:,0])]
    lam=d[:,0]/(1+z); fl=d[:,1]*10**(0.4*3.1*ebv*ccm(d[:,0]))   # deredden (in observed frame, approx)
    return lam,fl,f
s=np.loadtxt('/home/user/sl_runs/d16/runH6/H6fi_v2/output.fi_spectrum',comments='#')
def nrm(l,f,a=5100,b=5400): return f/np.median(f[(l>a)&(l<b)])
def sm(l,f,w=8):
    g=np.arange(3500,9400,2.0); fg=np.interp(g,l,f); k=np.exp(-0.5*(np.arange(-4*w,4*w+1)/(w/2.355/2.0*2))**2); k/=k.sum(); return g,np.convolve(fg,k,'same')
gm,fm=sm(s[:,0],s[:,1],10)
objs=[('SN1998S','50892.0',0.00302,0.15,'SN 1998S, ~+20 d'),('SN1998S','50901.0',0.00302,0.15,'SN 1998S, ~+29 d'),('SN2010jl','55505.7',0.0107,0.027,'SN 2010jl, ~+25 d'),('SN2010jl','55530.5',0.0107,0.027,'SN 2010jl, ~+50 d')]
fig,ax=plt.subplots(2,1,figsize=(10,8))
ax[0].plot(gm,nrm(gm,fm),'k',lw=1.4,label='SuperLite model A, 20 d')
for i,(sn,m,z,e,lab) in enumerate(objs):
    l,f,fn=obs(sn,m,z,e); ax[0].plot(l,nrm(l,f)+0*i,lw=0.9,label=lab,alpha=0.85)
    mm=(gm>max(l.min(),3700))&(gm<min(l.max(),9000)); r=np.interp(gm[mm],l,nrm(l,f))/nrm(gm,fm)[mm]
    for a,b in [(3800,4500),(4500,5000),(6000,6400),(6400,6700),(7200,8500)]:
        q=(gm[mm]>a)&(gm[mm]<b)
        if q.sum()>10: print(lab,a,b,'obs/model %.2f'%np.median(r[q]))
ax[0].set_xlim(3500,9300); ax[0].set_ylim(0,4); ax[0].legend(fontsize=8); ax[0].set_ylabel('F_lam / F(5100-5400)')
c=2.998e5
for sn,m,z,e,lab in objs:
    l,f,_=obs(sn,m,z,e); v=(l/6562.8-1)*c/1e3; q=np.abs(v)<15; cont=np.median(f[(np.abs(v)>12)&(np.abs(v)<15)]); ax[1].plot(v[q],f[q]/cont,lw=0.9,label=lab)
v=(gm/6562.8-1)*c/1e3; q=np.abs(v)<15; cont=np.median(fm[(np.abs(v)>12)&(np.abs(v)<15)]); ax[1].plot(v[q],fm[q]/cont,'k',lw=1.4,label='SuperLite')
ax[1].set_xlabel('v (1000 km/s) Halpha'); ax[1].set_ylabel('F / continuum'); ax[1].legend(fontsize=8)
fig.tight_layout(); fig.savefig('/home/user/obs/cmp/iin_obs.png',dpi=110)
