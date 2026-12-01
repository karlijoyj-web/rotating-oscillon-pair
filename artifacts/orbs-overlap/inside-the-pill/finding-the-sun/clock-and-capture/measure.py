"""Score the compact launch recordings, incoming peaks, and oval releases."""
import argparse
import json
from pathlib import Path
import sys

import numpy as np
from scipy.ndimage import gaussian_filter, maximum_filter

from launch import CASES, ADDITIONAL, EXTRA_SPACINGS, Experiment, HERE, HORIZONS
from encounter import closest_pass, phases
sys.path.insert(0, str(HERE.parent/'edge-sun-and-flux'))
from score import orbit, peak_position, shape


def scalar(value):
    if isinstance(value, np.generic):
        return value.item()
    raise TypeError(type(value).__name__)


def peak_pair(image, spacing):
    ny,nx=image.shape
    x=(np.arange(nx)+.5-nx/2)*spacing
    y=(np.arange(ny)+.5-ny/2)*spacing
    energy=(image.astype(float)/65535)**2
    smooth=gaussian_filter(energy,1.2/spacing)
    peaks=np.argwhere((smooth==maximum_filter(smooth,size=7))&(smooth>=.1*smooth.max()))
    if len(peaks)<2:
        return None
    peaks=sorted(peaks,key=lambda pt:smooth[tuple(pt)],reverse=True)
    a=peaks[0]
    b=next((pt for pt in peaks[1:] if np.linalg.norm(pt-a)*spacing>8),None)
    if b is None:
        return None
    sep=float(np.linalg.norm(a-b)*spacing)
    radii, shares, centers = [],[],[]
    for row,col in (a,b):
        centers.append([x[col],y[row]])
        radii.append(np.hypot(x[col],y[row]))
        disk=(y[:,None]-y[row])**2+(x[None,:]-x[col])**2 < min(8,sep/2)**2
        shares.append(energy[disk].sum())
    return {'min_radius':min(radii),'separation':sep,'smaller_disk_energy':min(shares),
            'centers':centers,'radii':radii,'disk_energy_fractions':shares}


def outward_checks(frames, times, spacing):
    passes=[]
    prior,previous_t=None,0
    for image,t in zip(frames,times):
        read=peak_pair(image,spacing)
        if (prior and read and t>=150 and prior['min_radius']>=16
                and read['separation']>prior['separation']+2
                and min(prior['smaller_disk_energy'],read['smaller_disk_energy'])>.10):
            old=np.array(prior['centers'])
            new=np.array(read['centers'])
            if np.sum((new-old[::-1])**2)<np.sum((new-old)**2):
                old=old[::-1]
            growth=np.linalg.norm(new,axis=1)-np.linalg.norm(old,axis=1)
            if np.all(growth>1):
                passes.append({'t':int(t),**read,'radial_speed':list(growth/(t-previous_t))})
        prior,previous_t=read,t
    return {str(radius):next((item for item in passes if item['min_radius']>=radius),None)
            for radius in (24,32,40,48)}


def retained_core_peaks(image, spacing):
    """Count bright local maxima at each smoothing width; locate a resolved pair."""
    ny,nx=image.shape
    x=(np.arange(nx)+.5-nx/2)*spacing
    y=(np.arange(ny)+.5-ny/2)*spacing
    keep=x[None,:]**2+y[:,None]**2<=16**2
    energy=(image.astype(float)/65535)**2
    results={}
    for width in (.6,1.2,1.8):
        smooth=gaussian_filter(energy,width/spacing)
        peaks=np.argwhere(keep&(smooth==maximum_filter(smooth,size=5))&(smooth>.25*smooth.max()))
        stats={'bright_peak_count':len(peaks)}
        if len(peaks)==2:
            a,b=peaks
            stats['pixel_center_separation']=np.linalg.norm(a-b)*spacing
            try:
                locations=[peak_position(smooth,*pt,x,y) for pt in peaks]
            except (ArithmeticError,np.linalg.LinAlgError):
                locations=[]
            if locations:
                stats['subcell_separation']=abs(locations[0]-locations[1])
        results[str(width)]=stats
    return results


def read_launches(records):
    result={}
    for grid in ('c','f','h',*EXTRA_SPACINGS):
        result[grid]={}
        for case in CASES+ADDITIONAL:
            timeline=[]
            horizons={}
            for stop in HORIZONS:
                path=records/f'{grid}-{case.name}-{stop}.npz'
                if not path.exists(): break
                with np.load(path) as data:
                    segment=data['rows']
                    assert segment[-1,0]==stop and np.all(np.diff(segment[:,0])==10)
                    assert data['grid'].item()==grid and Experiment(**json.loads(data['case'].item()))==case
                    if timeline:
                        np.testing.assert_array_equal(timeline[-1][-1],segment[0])
                        segment=segment[1:]
                    else:
                        initial=float(data['launch'][0])
                        native=float(data['native_error'])
                    maps=data['maps']
                    assert data['map_t'][-1]==stop and len(maps)==len(data['map_t'])
                    spacing=float(data['map_dx'])
                    if not timeline:
                        outward=outward_checks(maps,data['map_t'],spacing)
                    core_peaks=(retained_core_peaks(maps[-1],spacing) if segment[-1,1]>=.9*initial else None)
                    timeline.append(segment)
                full=np.concatenate(timeline)
                t,e,j,re,im,inertia,field=full.T
                score=orbit(t,e,re+1j*im,initial)
                end=t>=stop-1000
                horizons[str(stop)]={'energy_fraction':score['end_energy'],
                                     'mean_last_1000_energy':np.mean(e[end])/initial,
                                     'turns_clockwise':-score['turns'],
                                     'half_energy_time':score['half_energy_gone'],
                                     'core_peaks':core_peaks,
                                     'survived':score['capture']}
            if horizons:
                result[grid][case.name]={'input_speed':case.speed,'launch_energy':initial,
                    'native_120_step_max':native, 'horizons':horizons,'outbound_lobes':outward}
    return result


def carrier_average(t, values, period):
    # Integrate the piecewise-linear sampled extensive moments exactly at both window edges.
    increments=np.diff(t)[:,None]*(values[1:]+values[:-1])/2
    prefix=np.vstack([np.zeros(values.shape[1]),np.cumsum(increments,axis=0)])
    def primitive(x):
        k=np.minimum(np.searchsorted(t,x,side='right')-1,len(t)-2)
        d=(x-t[k])[:,None]
        return prefix[k]+d*values[k]+.5*d*d*(values[k+1]-values[k])/np.diff(t)[k,None]
    keep=(t>=t[0]+period/2)&(t<=t[-1]-period/2)
    tc=t[keep]
    return tc,(primitive(tc+period/2)-primitive(tc-period/2))/period


def ovals(records):
    answer={}
    for grid in ('f','h'):
        paths={'full':HERE.parent/'boundary-and-oval'/f'oval-{grid}-standing.npz',
               'half':HERE.parent/'edge-sun-and-flux'/f'sun-{grid}-half.npz',
               'quarter':records/f'quarter-{grid}.npz',
               'round':HERE.parent/'edge-sun-and-flux'/f'sun-{grid}-round.npz',
               'rotating':HERE.parent/'boundary-and-oval'/f'oval-{grid}-rotating.npz'}
        values={}
        for label,path in paths.items():
            stats=shape(path,label in ('full','half','quarter'))
            with np.load(path) as data:
                rows=data['rows']
            tc,avg=carrier_average(rows[:,0],rows[:,3:6],2*np.pi/1.677)
            q=(avg[:,0]+1j*avg[:,1])/avg[:,2]
            late=tc>=5000
            stats['carrier_averaged_late_max_abs_Q_over_I']=max(abs(q[late]))
            stats['carrier_averaged_max_imag_Q_over_I']=max(abs(q.imag))
            if label in ('full','half','quarter'):
                idx=np.where(np.signbit(q.real[:-1])!=np.signbit(q.real[1:]))[0]
                crossings=tc[idx]-q.real[idx]*np.diff(tc)[idx]/np.diff(q.real)[idx]
                stats['carrier_averaged_switch_interval']=np.median(np.diff(crossings))
            values[label]=stats
        answer[grid]=values
    return answer


def independent(records):
    results={}
    for path in sorted(records.glob('independent-*.npz')):
        with np.load(path) as data:
            t,e,re,im=data['rows'].T
            initial=float(data['launch_energy'])
            item=orbit(t,e,re+1j*im,initial)
            results[path.stem]={'E16_fraction':item['end_energy'],'turns_clockwise':-item['turns'],
                 'half_energy_time':item['half_energy_gone'],'dx':float(data['dx']),'dt':float(data['dt']),
                 'nonlinear_time_refinement_errors':data['rk_errors'].tolist(),
                 'linear_mode_residual':float(data['neumann_mode_residual'])}
    return results


def check_controls(records, launches, shapes, allow_partial):
    checks={}
    for grid in ('f','h'):
        with np.load(records/f'{grid}-baseline-2400.npz') as base, np.load(records/f'{grid}-sign-inverse-2400.npz') as inverse:
            corrected=inverse['rows'].copy()
            corrected[:,-1]*=-1
            checks[grid+'_sign_inverse_max_difference']=float(abs(base['rows']-corrected).max())
            assert np.array_equal(base['maps'],inverse['maps']) and np.array_equal(base['rows'],corrected)
            with np.load(records/f'{grid}-clock-half-2400.npz') as shifted:
                entered=base['rows'][:,1]>base['launch'][0]/2
                u0=base['rows'][entered,-1]
                upi=shifted['rows'][entered,-1]
                checks[grid+'_half_period_center_relative_rms']=np.linalg.norm(upi+u0)/np.linalg.norm(u0)
        if not allow_partial:
            for case in CASES:
                history=launches[grid][case.name]['horizons']
                for endpoint in HORIZONS:
                    assert str(endpoint) in history, (grid,case.name,endpoint)
                    if not history[str(endpoint)]['survived']:
                        break
            for endpoint in HORIZONS[1:]:
                with np.load(records/f'{grid}-baseline-{endpoint}.npz') as base, np.load(records/f'{grid}-sign-inverse-{endpoint}.npz') as inverse:
                    corrected=inverse['rows'].copy()
                    corrected[:,-1]*=-1
                    np.testing.assert_array_equal(base['rows'],corrected)
                    np.testing.assert_array_equal(base['maps'],inverse['maps'])
    with np.load(records/'h-baseline-2400.npz') as sample, np.load(HERE.parent/'edge-sun-and-flux'/'edge-+000.npz') as original:
        np.testing.assert_array_equal(sample['rows'],original['rows'])
    checks['original_fine_baseline_rows_match']=True
    v=launches['h']
    checks['clock_call_fine']={name:v[name]['horizons']['2400']['energy_fraction']>=.97
                              for name in ('clock-plus','clock-minus','clock-quarter')}
    fast=v['fast-corrected']['horizons']['2400']
    checks['clock_call_fine']['fast-corrected']=bool(not fast['survived'] and 2<=fast['turns_clockwise']<=3)
    if not allow_partial:
        speeds=('slower','lower-quarter','midpoint','upper-quarter','baseline')
        def survived(grid,case,t):
            return launches[grid][case]['horizons'].get(str(t),{}).get('survived',False)
        checks['prospective_calls']={
            'midpoint_localized_through_5000_both':all(survived(g,'midpoint',5000) for g in ('f','h')),
            'different_20000_classification_between_grids':any(
                survived('f',case,20000)!=survived('h',case,20000) for case in speeds),
            'translated_agrees_at_2400_both':all(
                survived(g,'baseline',2400)==survived(g,'translated',2400) for g in ('f','h')),
            'quarter_interval_and_width_both':all(
                abs(s['quarter']['median_switch_spacing']-s['half']['median_switch_spacing'])<=2
                and s['quarter']['late_peak_width']<s['half']['late_peak_width'] for s in shapes.values()),
        }
        checks['followup_filled_008_baseline']=survived('x','smooth-baseline',2400)
    return checks


def central_cancellation():
    path=HERE.parents[4]/'figures/data/ring-and-core.npz'
    if not path.is_file():
        path=HERE.parents[2]/'figures/data/ring-and-core.npz'
    with np.load(path) as data:
        x,y,u,p=[data[k] for k in ('sharp_x','sharp_y','u','velocity')]
    xx,yy=np.meshgrid(x,y)
    uy,ux=np.gradient(u,y[1]-y[0],x[1]-x[0])
    j=-p*(xx*uy-yy*ux)
    r=np.hypot(xx,yy)
    inner,full=j[r<2],j[r<11.9]
    return {'t':80000,'signed_share':inner.sum()/full.sum(),
            'unsigned_share':abs(inner).sum()/abs(full).sum(),
            'inner_abs_net_over_unsigned':abs(inner.sum())/abs(inner).sum(),
            'full_abs_net_over_unsigned':abs(full.sum())/abs(full).sum()}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--records',type=Path,default=HERE/'records')
    parser.add_argument('--out',type=Path,default=HERE/'scores.json')
    parser.add_argument('--allow-partial',action='store_true',help='Score available horizons during an unfinished launch series')
    args=parser.parse_args()
    launches=read_launches(args.records)
    shapes=ovals(args.records)
    result={'launches':launches,'independent':independent(args.records),'ovals':shapes,
            'encounter':{path.stem:phases(path) for path in sorted(args.records.glob('encounter-*.npz'))},
            'closest_pass':{path.stem:closest_pass(path) for path in sorted(args.records.glob('pericentre-*.npz'))},
            'central_cancellation':central_cancellation(),'checks':check_controls(args.records,launches,shapes,args.allow_partial)}
    args.out.write_text(json.dumps(result,indent=2,default=scalar,allow_nan=False)+'\n')


if __name__=='__main__':
    main()
