# usage: icn_obs.py label=fi_spectrum [label=fi_spectrum ...] [--png out.png]
import sys, os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); from common import *
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
W='/home/user/obs/wiserep/'
f8=np.loadtxt('/home/user/superlite/Runs/iin_day20/D22U12N/fig8_he12p0_full.txt'); f8=f8[np.argsort(f8[:,0])]
mods=[('CMFGEN he12p0 (D+22 Fig 8)',(f8[:,0],f8[:,1]+1e-3),'#e87ba4'),
      ]
args=sys.argv[1:]; png='icn_obs.png'
if '--png' in args: i=args.index('--png'); png=args[i+1]; del args[i:i+2]
for a,col in zip(args,['k','0.6','#36c','#c63','#963']):
    nm,path=a.split('=',1); mods.append(('SuperLite '+nm,sl(path),col))
objs=[('2019hgp/2019hgp_2019-06-12_22-02-47_WHT-4.2m_ACAM_ZTF.ascii',0.0641,0.017,'SN 2019hgp 06-12 (~+4 d)'),
      ('2019hgp/2019hgp_2019-06-17_21-44-01_NOT_ALFOSC_ZTF.ascii',0.0641,0.017,'SN 2019hgp 06-17 (~+9 d)'),
      ('2019hgp/2019hgp_2019-06-30_09-50-46_Keck1_LRIS_ZTF.txt',0.0641,0.017,'SN 2019hgp 06-30 (~+22 d)'),
      ('2021csp/2021csp_2021-02-16_11-47-17.444_FTN_FLOYDS-N_None.ascii',0.083,0.027,'SN 2021csp 02-16 (~+5 d)'),
      ('2021csp/2021csp_2021-02-25_14-22-18.584_FTN_FLOYDS-N_None.ascii',0.083,0.027,'SN 2021csp 02-25 (~+14 d)')]
N=(5300,5900)
BC=[(3700,4500),(4500,5300),(6200,7000),(7000,8000),(8000,9000)]
def cont(g,f):
    """running 10 % quantile of the R=300 flux within +-250 A (the icn_lines continuum)"""
    c=np.full_like(f,np.nan)
    for i in range(0,len(g),20):
        m=(np.abs(g-g[i])<250)&np.isfinite(f)
        if m.sum()>20: c[i]=np.quantile(f[m],0.10)
    ok=np.isfinite(c); return np.interp(g,g[ok],c[ok])
def cratio(g,f):
    """continuum-only colours: continuum band means over the continuum mean in 5300-5900 A"""
    c=cont(g,f); n=np.nanmean(c[(g>N[0])&(g<N[1])])
    return np.array([np.nanmean(np.where((g>a)&(g<b)&np.isfinite(f),c,np.nan))/n for a,b in BC])
fig,ax=plt.subplots(len(objs),1,figsize=(11,2.9*len(objs)),sharex=True)
for a,(fn,z,e,lab) in zip(ax,objs):
    l,f=wfile(W+fn,z,e); g,fo=smooth(l,f,R=300); a.plot(g,norm(g,fo,*N),color='#3a7',lw=1,label=lab)
    for nm,(ml,mf),col in mods:
        gm,fm=smooth(ml,mf,R=300); fmn=norm(gm,fm,*N); a.plot(gm,fmn,color=col,lw=1,label=nm)
        out=[]
        for b1,b2 in [(3700,4500),(4500,5300),(6200,7000),(7000,8000),(8000,9000)]:
            q=(g>b1)&(g<b2)&np.isfinite(fo)
            if q.sum()>20: out.append('%d-%d %.2f'%(b1,b2,np.nanmedian(norm(g,fo,*N)[q]/np.interp(g[q],gm,fmn))))
        print('%-28s %-28s obs/model: %s'%(lab,nm,'  '.join(out)))
        co,cm=cratio(g,fo),cratio(gm,fm)
        print('%-28s %-28s continuum obs/model: %s'%(lab,nm,'  '.join('%d-%d %.2f'%(b1,b2,r) for (b1,b2),r in zip(BC,co/cm) if np.isfinite(r))))
    a.legend(fontsize=7,loc='upper right'); a.set_ylim(0,3)
    for w0 in [4650,5696,5801,6580,7234,7774,8500]: a.axvline(w0,color='0.85',lw=0.6,zorder=0)
ax[0].set_xlim(3400,9500); ax[-1].set_xlabel('rest wavelength [A]  (grey: C III 4650, C III 5696, C IV 5801, C II 6580, C II 7234, O I 7774, Ca II 8500)')
fig.tight_layout(); fig.savefig(png,dpi=95)
