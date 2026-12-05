"""Track two outgoing parents and a localized third peak at the impact point."""
import csv
from pathlib import Path
import numpy as np

def score(path):
    with path.open() as f:
        meta=dict(item.split('=') for item in next(f).lstrip('# ').split())
        x=np.genfromtxt(f,names=True,delimiter=',')
    energy=float(meta['E1_ref'])
    threshold=.08*float(meta['pk1_ref'])
    t=x['t']
    ok=(t>=30)&(x['n_lumps']==3)&(x['E1']>=.4*energy)&(x['E2']>=.4*energy)
    ok&=(x['E3']>=.05*energy)&(x['E3']<=.35*energy)&(x['pk3']>=threshold)&(x['E4']<.05*energy)
    ok&=(np.hypot(x['x3'],x['y3'])<=3.5)&(x['x1']*x['x2']<0)
    groups=np.split(np.flatnonzero(ok),np.flatnonzero(np.diff(np.flatnonzero(ok))!=1)+1)
    best=max(groups,key=len)
    i=np.argmin(abs(t-100))
    late=(t>=300)&(t<=400)
    early=(t>=100)&(t<=200)
    return [path.stem,t[i],*(t[best[[0,-1]]] if len(best) else [None,None]),x['n_lumps'][i],
            *(x[key][i]/energy for key in ('E1','E2','E3')),x['x1'][i],x['x2'][i],x['x3'][i],
            np.mean(x['E_origin'][early])/energy,np.mean(x['E_origin'][late])/energy if late.any() else None]
if __name__=='__main__':
    import sys
    w=csv.writer(sys.stdout,lineterminator='\n')
    w.writerow(['case','sample','first','last','peaks','parent1','parent2','third','x1','x2','x3','center100_200','center300_400'])
    for name in ['base','wide','fine','fine-wide','opposite','miss']:
        w.writerow(score(Path(__file__).with_name(name+'.csv')))
