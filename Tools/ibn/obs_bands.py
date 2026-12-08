# obscmp.py <spectrum> ... : obs/model band ratios (both normalized at 5500-6000 A), as Tools/obs/ibn_obs.py
import sys, numpy as np
sys.path.insert(0,'/home/user/superlite/Tools/obs'); from common import *
objs=[('SN2006jc','54024.0',0.005574,0.017,'06jc+3'),('SN2006jc','54038.6',0.005574,0.017,'06jc+17'),
      ('SN2011hw','55913.1',0.023,0.0995,'11hw+13')]
mods=[('CMFGEN',cmfgen_fl('/home/user/dl/zenodo_8069692/all/pwr2e42_he4p0_CDS_3e15.fl'))]+[(p[-28:],sl(p)) for p in sys.argv[1:]]
B=[(3800,4500),(4500,5200),(6300,6900),(7000,8000)]
print('%-9s %-30s'%('obs','model')+''.join('%11s'%('%d-%d'%b) for b in B))
for sn,m,z,e,lab in objs:
    l,f,fn=obs(sn,m,z,e,wmin=4500,wmax=6800); g,fo=smooth(l,f); no=norm(g,fo,5500,6000)
    for nm,(ml,mf) in mods:
        gm,fm=smooth(ml,mf); nm_=norm(gm,fm,5500,6000); r=[]
        for b1,b2 in B:
            q=(g>b1)&(g<b2)&np.isfinite(no)
            r.append(np.nanmedian(no[q]/np.interp(g[q],gm,nm_)) if q.sum()>20 else np.nan)
        print('%-9s %-30s'%(lab,nm)+''.join('%11.2f'%v for v in r))
