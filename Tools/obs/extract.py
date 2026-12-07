"""Extract Open Supernova Catalog spectra to text: obs/spec/<SN>_<MJD>_<inst>.txt (wavelength [A], flux, rest frame not applied)."""
import json,glob,os,re
for f in sorted(glob.glob('/home/user/obs/raw/*.json')):
    d=json.load(open(f)); k=list(d)[0]; e=d[k]
    for i,s in enumerate(e.get('spectra',[])):
        if not s.get('data'): continue
        t=s.get('time','na'); inst=re.sub(r'[^A-Za-z0-9]+','-',s.get('instrument','x'))[:20]
        fn=f'/home/user/obs/spec/{k}_{float(t):.1f}_{inst}_{i}.txt'
        with open(fn,'w') as o:
            o.write(f"# {k} MJD {t} {s.get('instrument','')} units {s.get('u_wavelengths','')} {s.get('u_fluxes','')} deredshifted={s.get('deredshifted',False)}\n")
            for r in s['data']: o.write(' '.join(r[:2])+'\n')
