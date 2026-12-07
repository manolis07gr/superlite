import numpy as np, glob
KPC=3.0857e21
def ccm(lam,R=3.1):
    """Cardelli+89 A_lam/A_V incl. UV (1250-3030 A) and optical/NIR."""
    x=1e4/np.asarray(lam,float); a=np.zeros_like(x); b=np.zeros_like(x)
    ir=x<1.1; a[ir]=0.574*x[ir]**1.61; b[ir]=-0.527*x[ir]**1.61
    op=(x>=1.1)&(x<3.3); y=x[op]-1.82
    a[op]=1+0.17699*y-0.50447*y**2-0.02427*y**3+0.72085*y**4+0.01979*y**5-0.77530*y**6+0.32999*y**7
    b[op]=1.41338*y+2.28305*y**2+1.07233*y**3-5.38434*y**4-0.62251*y**5+5.30260*y**6-2.09002*y**7
    uv=x>=3.3; xu=x[uv]; fa=np.where(xu>=5.9,-0.04473*(xu-5.9)**2-0.009779*(xu-5.9)**3,0); fb=np.where(xu>=5.9,0.2130*(xu-5.9)**2+0.1207*(xu-5.9)**3,0)
    a[uv]=1.752-0.316*xu-0.104/((xu-4.67)**2+0.341)+fa; b[uv]=-3.090+1.825*xu+1.206/((xu-4.62)**2+0.263)+fb
    return a+b/R
def obs(sn,mjd,z,ebv,wmin=None,wmax=None,pick='widest'):
    """observed spectrum: rest-frame wavelength, dereddened F_lambda (arbitrary units)"""
    cand=[]
    for p in glob.glob(f'/home/user/obs/spec/{sn}_{mjd}*'):
        w=np.loadtxt(p)[:,0]
        if (wmin is None or w.min()<wmin) and (wmax is None or w.max()>wmax): cand.append((w.max()-w.min(),p))
    f=max(cand)[1]; d=np.loadtxt(f); d=d[np.argsort(d[:,0])]; d=d[np.isfinite(d[:,1])]
    return d[:,0]/(1+z), d[:,1]*10**(0.4*3.1*ebv*ccm(d[:,0])), f
def cmfgen_fl(path,dist=1.0):
    c=np.loadtxt(path); c=c[np.argsort(c[:,0])]; return c[:,0],4*np.pi*(dist*KPC)**2*c[:,1]
def sl(path):
    s=np.loadtxt(path,comments='#'); return s[:,0],s[:,1]
def smooth(l,f,R=600,lo=1000,hi=10500):
    """resample to log grid with resolving power R (Gaussian)"""
    g=np.exp(np.arange(np.log(lo),np.log(hi),1/(4*R))); fg=np.interp(g,l,f,left=np.nan,right=np.nan)
    s=4/2.3548; k=np.exp(-0.5*(np.arange(-12,13)/s)**2); k/=k.sum()
    ok=np.isfinite(fg); out=np.full_like(fg,np.nan); out[ok]=np.convolve(np.where(ok,fg,0),k,'same')[ok]/np.convolve(ok*1.,k,'same')[ok]
    return g,out
def norm(l,f,a,b): m=(l>a)&(l<b)&np.isfinite(f); return f/np.median(f[m])
def wfile(path,z,ebv):
    """WISeREP ascii/txt: first two numeric columns; rest frame, dereddened"""
    rows=[]
    for l in open(path,errors='replace'):
        t=l.replace(',',' ').split()
        if len(t)<2: continue
        try: rows.append((float(t[0]),float(t[1])))
        except ValueError: continue
    d=np.array(rows); d=d[np.argsort(d[:,0])]; d=d[np.isfinite(d[:,1])]
    return d[:,0]/(1+z), d[:,1]*10**(0.4*3.1*ebv*ccm(d[:,0]))
