# SN_HYDRO_DATA for CMFS3: grid (r, v, rho) of Runs/iin_day20/CMFS/SN_HYDRO_DATA; composition of D22SCoNi
# (input.str, cell values interpolated in v; Ti, Cr, Na dropped and renormalized); T from a SuperLite state.
# --ne-state (third argument): the electron density from the state as well. CMFGEN builds the populations of
# DC_METH R from the departure coefficients with this n_e; without it n_e is CMFS's, not the state's.
import re,sys,numpy as np
src='/home/user/superlite/Runs/iin_day20/CMFS/SN_HYDRO_DATA'; state=sys.argv[1]; out=sys.argv[2]
blocks={};order=[];cur=None
for l in open(src).read().split('\n'):
    if l.strip() and re.match(r'^\s*[A-Za-z]',l) and 'Number of' not in l and 'Time(days)' not in l:
        cur=l.strip(); blocks[cur]=[]; order.append(cur); continue
    if cur is None: continue
    blocks[cur]+=[float(x) for x in l.split()]
B={k:np.array(v) for k,v in blocks.items()}
v=B['Velocity (km/s)']; n=len(v)
import os
# SL_STR: the model's input.str (default D22SCoNi); with --rho-str the density is that of input.str
# (cell mass over volume, interpolated in log at the CMFS velocities) instead of CMFS's
a=np.loadtxt(os.environ.get('SL_STR','/home/user/superlite/Runs/iin_day20/D22SCoNi/input.str'),comments='#'); vc=0.5*(a[:,2]+a[:,3])/1e5
if '--rho-str' in sys.argv[3:]:
    rhoc=a[:,4]/(4/3*np.pi*(a[:,1]**3-a[:,0]**3))
    B['Density (gm/cm^3)']=np.exp(np.interp(v,vc,np.log(rhoc)))
cols=['he','c','n','o','ne','na','mg','si','s','ca','ti','cr','fe','co','ni']
X={c:np.interp(v,vc,a[:,8+i]) for i,c in enumerate(cols)}
name={'he':'HE','c':'CARB','n':'NIT','o':'OXY','ne':'NEON','mg':'MAG','si':'SIL','s':'SUL','ca':'CAL','fe':'IRON','co':'COB','ni':'NICK'}
tot=sum(X[c] for c in name); 
for c in name: X[c]=X[c]/tot
vals=' '.join(open(state).read().split('\n')[4:]).split(); nst=int(open(state).read().split('\n')[1].split()[4]); per=5+nst
T=np.array([float(vals[c*per+3]) for c in range(len(a))])
B['Temperature (10^4 K)']=np.clip(np.interp(v,vc,T),4000.,20000.)/1e4
if '--ne-state' in sys.argv[3:]:
    NE=np.array([float(vals[c*per+4]) for c in range(len(a))])
    B['Electron density (/cm^3)']=np.exp(np.interp(v,vc,np.log(NE)))
mu=1/sum(X[c]/m for c,m in zip(name,[4.0026,12.011,14.007,15.999,20.18,24.305,28.085,32.06,40.078,55.845,58.933,58.693]))
B['Atom density (/cm^3)']=B['Density (gm/cm^3)']/(mu*1.6605e-24)
with open(out,'w') as f:
    f.write('! Stratified he4p0 Ibn shell (D22SCoNi composition, N and Ni included), homologous; T from SuperLite %s\n'%state.split('/')[-2])
    f.write('  Number of data points: %d\n  Number of mass fractions: %d\n  Number of isotopes: 2\n'%(n,len(name)))
    f.write('  Time(days) since explosion: 173.601111\n\n')
    def vec(t,x):
        f.write(' %s\n'%t)
        for i in range(0,len(x),8): f.write(''.join('%16.8E'%y for y in x[i:i+8])+'\n')
        f.write('\n')
    for k in ['Radius grid (10^10 cm)','Velocity (km/s)','Sigma (dlnV/dlnR-1)','Temperature (10^4 K)','Density (gm/cm^3)','Kappa (cm^2/g)','Electron density (/cm^3)','Atom density (/cm^3)']: vec(k,B[k])
    for c in name: vec('%s mass fraction'%name[c],X[c])
    vec('IRON  56  mass fraction',X['fe']); vec('COB  56  mass fraction',X['co'])
print('n',n,'v %.0f-%.0f'%(v.min(),v.max()),'T %.0f-%.0f'%(B['Temperature (10^4 K)'].min()*1e4,B['Temperature (10^4 K)'].max()*1e4))
