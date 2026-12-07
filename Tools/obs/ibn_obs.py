import sys; sys.path.insert(0,'/home/user/obs/cmp'); from common import *
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
mods=[('CMFGEN he4p0 stratified',cmfgen_fl('/home/user/dl/zenodo_8069692/all/pwr2e42_he4p0_CDS_3e15.fl'),'#e87ba4'),
      ('SuperLite stratified (SCo4)',sl('/home/user/sl_runs/d22/runsfix2/SCo4/output.fi_spectrum'),'k')]
objs=[('SN2006jc','54024.0',0.005574,0.017,'SN 2006jc ~+3 d'),('SN2006jc','54038.6',0.005574,0.017,'SN 2006jc ~+17 d'),
      ('SN2010al','55280.0',0.017155,0.040,'SN 2010al ~+2 d'),('SN2010al','55293.0',0.017155,0.040,'SN 2010al ~+15 d'),
      ('SN2011hw','55913.1',0.023,0.0995,'SN 2011hw ~+13 d'),('SN2015U','57077.2',0.01379,0.05,'SN 2015U ~+9 d (MW only)')]
fig,ax=plt.subplots(len(objs),1,figsize=(11,3*len(objs)),sharex=True)
for a,(sn,m,z,e,lab) in zip(ax,objs):
    l,f,fn=obs(sn,m,z,e,wmin=4500,wmax=6800); g,fo=smooth(l,f); a.plot(g,norm(g,fo,5500,6000),color='#3a7',lw=1,label=lab)
    for nm,(ml,mf),col in mods:
        gm,fm=smooth(ml,mf); a.plot(gm,norm(gm,fm,5500,6000),color=col,lw=1,label=nm)
        for b1,b2 in [(3800,4500),(4500,5200),(6300,6900),(7000,8000)]:
            q=(g>b1)&(g<b2)&np.isfinite(fo)
            if q.sum()>20: print('%-22s %-28s %d-%d obs/model %.2f'%(lab,nm,b1,b2,np.nanmedian(norm(g,fo,5500,6000)[q]/np.interp(g[q],gm,norm(gm,fm,5500,6000)))))
    a.legend(fontsize=7,loc='upper right'); a.set_ylim(0,3.5)
    for w0,n0 in [(4471,'He I'),(5876,'He I'),(6678,'He I'),(7065,'He I'),(7774,'O I'),(8500,'Ca II'),(3934,'Ca II'),(4650,'C III'),(6355,'Si II')]:
        a.axvline(w0,color='0.85',lw=0.6,zorder=0); 
ax[0].set_xlim(3400,9500); ax[-1].set_xlabel('rest wavelength [A]'); fig.tight_layout(); fig.savefig('/home/user/obs/cmp/ibn_obs.png',dpi=95)
