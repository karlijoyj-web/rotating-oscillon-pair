"""Use interpolated rising zero crossings of the central field after passage."""
import csv,sys
from pathlib import Path
import numpy as np
here=Path(__file__).parent
out=csv.writer(sys.stdout,lineterminator='\n')
out.writerow(['trace','start','end','crossings','omega','mean_origin_over_parent'])
for name in ('base','fine','wide'):
    sig=here/('center.csv' if name=='wide' else name+'-center.csv')
    energy=here/('long-wide.csv' if name=='wide' else name+'-long.csv')
    a=np.genfromtxt(sig,names=True,delimiter=',')
    with energy.open() as f:
        info=dict(s.split('=') for s in next(f).lstrip('# ').split())
        e=np.genfromtxt(f,names=True,delimiter=',')
    for lo,hi in [(100,200),(300,500),(800,1200)]:
        if a['t'][-1]<hi:continue
        sel=(a['t']>=lo)&(a['t']<=hi)
        t,y=a['t'][sel],a['phi_at_center'][sel]
        j=np.where((y[:-1]<=0)&(y[1:]>0))[0]
        z=t[j]-y[j]*(t[j+1]-t[j])/(y[j+1]-y[j])
        fraction=e['E_origin'][(e['t']>=lo)&(e['t']<=hi)].mean()/float(info['E1_ref'])
        out.writerow([name,lo,hi,len(z),2*np.pi*(len(z)-1)/(z[-1]-z[0]),fraction])
