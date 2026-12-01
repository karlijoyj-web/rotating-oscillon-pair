"""Count affected cells and audit the two physical initial fields before evolution."""
from dataclasses import replace
import json
from pathlib import Path

import numpy as np
from launch import CASES, EXTRA_SPACINGS, HERE, collide, make_layers


def snapshot(grid, case):
    x,y,dx,dt,beta,relax,q,old=make_layers(grid,case)
    velocity=beta*((q[1:-1,1:-1]-old[1:-1,1:-1])/dt+.5*dt*collide.wave.acceleration(q,dx))
    stats,_=collide.measure(q,old,beta,x,y,dx,dt,round(.8/dx))
    return x,y,q[1:-1,1:-1],velocity,stats


def audit():
    times,r,field,velocity=collide.wave.throw.breath_table()
    result={}
    for grid in ('c','f','h',*EXTRA_SPACINGS):
        grid_values={}
        for label in ('baseline','translated','rotated','both'):
            case=next(s for s in CASES if s.name==label)
            x,y,q,p,stats=snapshot(grid,case)
            dx=x[1]-x[0]
            shift=(dx/2 if case.half_shift else 0)
            xx,yy=np.meshgrid(x-shift,y-shift)
            theta=np.deg2rad(case.angle)
            xx,yy=(np.cos(theta)*xx+np.sin(theta)*yy,-np.sin(theta)*xx+np.cos(theta)*yy)
            gamma=1/np.sqrt(1-case.speed**2)
            top=np.hypot(xx-11.89/2,gamma*(yy-20))
            bottom=np.hypot(xx+11.89/2,gamma*(yy+20))
            affected=(top<r[0])|(bottom<r[0])
            entry={'cells_below_first_radius':int(affected.sum()),'minimum_rest_radius':float(np.minimum(top,bottom).min()),
                   'original_E0':float(stats[0]),'original_J0':float(stats[5])}
            if label=='baseline':
                for method in ('constant','quadratic'):
                    _,_,other_q,other_p,other_stats=snapshot(grid,replace(case,center=method))
                    eq=float(abs(other_q-q)[~affected].max())
                    ep=float(abs(other_p-p)[~affected].max())
                    assert eq==0 and ep<1e-10
                    entry[method]={'energy_change':float(other_stats[0]-stats[0]),
                        'angular_momentum_change':float(other_stats[5]-stats[5]),
                        'outside_mask_max_field_change':eq,'outside_mask_max_velocity_change':ep,
                        'largest_restored_field':float(abs(other_q-q).max()),
                        'largest_restored_velocity':float(abs(other_p-p).max())}
            grid_values[label]=entry
        result[grid]=grid_values
    return result


if __name__=='__main__':
    (HERE/'seed-audit.json').write_text(json.dumps(audit(),indent=2,allow_nan=False)+'\n')
