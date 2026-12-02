"""Compare SuperLite spectra with Dessart+22 Fig. 8 (Tools/dessart/fig8_extract.py tables): the SuperLite
spectrum smoothed (Gaussian in velocity) and scaled to the same 1010-9990 A flux; band ratios and rms.
usage: fig8_compare.py out.png fwhm_kms label:fig8table:spectrum [...]   (spectrum: wavelength [A], L_lambda)
Validation: the Zenodo he4p0 spectrum against its Fig. 8 curve gives every band within 1%, rms 0.019."""
import sys, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
def smooth_v(l,f,fwhm):
    if fwhm<=0: return l,f
    g=np.exp(np.arange(np.log(1000),np.log(10000),2e-4)); fg=np.interp(g,l,f); s=fwhm/3e5/2.3548/2e-4
    k=np.exp(-0.5*(np.arange(-int(4*s)-1,int(4*s)+2)/s)**2); k/=k.sum(); return g,np.convolve(fg,k,'same')
out,fw=sys.argv[1],float(sys.argv[2]); runs=[a.split(':') for a in sys.argv[3:]]
fig,ax=plt.subplots(2*len(runs),1,figsize=(11,4.2*len(runs)),gridspec_kw=dict(height_ratios=[3,1.1]*len(runs)))
for k,(lab,ft,sp) in enumerate(runs):
    d=np.loadtxt(ft); sh=float([l for l in open(ft) if 'shift)' in l][0].split('=')[-1]); lf,yf=d[:,0],d[:,1]-sh
    s=np.loadtxt(sp,comments='#'); g,y=smooth_v(s[:,0],s[:,1],fw); m=(g>=1010)&(g<=9990); g,y=g[m],y[m]
    yi0=np.interp(lf,g,y); y=y*np.trapezoid(yf,lf)/np.trapezoid(yi0,lf)
    a,b=ax[2*k],ax[2*k+1]; a.plot(lf,yf,color='#e87ba4',lw=1.3,label='CMFGEN, Dessart+22 Fig. 8'); a.plot(g,y,color='#2a78d6',lw=1.1,label='SuperLite (%.0f km/s smoothing, scaled to the same 1010-9990 A flux)'%fw)
    a.set_title(lab,fontsize=10,loc='left'); a.legend(fontsize=8); a.set_xlim(1000,10000)
    yi=np.interp(lf,g,y); b.plot(lf,yi-yf,color='0.2',lw=0.8); b.axhline(0,color='#e87ba4'); b.axhspan(-0.05,0.05,color='#e87ba4',alpha=0.12); b.set_xlim(1000,10000); b.set_ylim(-0.4,0.4); b.set_ylabel('SL − CMF')
    bands=[(1000,3000),(3000,4000),(4000,5000),(5000,6000),(6000,7000),(7000,8500),(8500,10000)]
    print(lab,'rms %.3f'%np.sqrt(np.mean((yi-yf)**2)),' band SL/CMF:',' '.join('%d-%d %.2f'%(p,q,np.trapezoid(yi[(lf>=p)&(lf<q)],lf[(lf>=p)&(lf<q)])/np.trapezoid(yf[(lf>=p)&(lf<q)],lf[(lf>=p)&(lf<q)])) for p,q in bands))
b.set_xlabel('λ [Å]'); fig.tight_layout(); fig.savefig(out,dpi=105)
