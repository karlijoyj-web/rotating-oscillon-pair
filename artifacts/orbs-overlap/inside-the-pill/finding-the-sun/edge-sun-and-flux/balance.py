"""Synchronized continuum-stress and discrete-torque balances for ten turns."""
import json
from pathlib import Path

import numpy as np
from scipy.integrate import cumulative_trapezoid

HERE = Path(__file__).resolve().parent
PREVIOUS = HERE.parent / "capture-and-spin"


def ten_turn_end(t, angle, start):
    if not np.all(np.diff(angle)>0):
        raise ArithmeticError("Ambiguous rotation clock")
    target = np.interp(start,t,angle) + 20*np.pi
    if target>angle[-1]:
        raise ValueError("Missing rotation endpoint")
    return float(np.interp(target,angle,t))


def matched_change(t, value, a, b, window):
    def endpoint(u):
        if window == "legacy":
            # The old endpoint estimator linearly interpolated the running
            # mean of eleven samples spaced by 20 units.
            left = 20*np.floor(u/20)
            frac = (u-left)/20
            offsets = np.arange(-100,101,20)
            nodes = [left+offsets]
            weights = [(1-frac)*np.ones(11)/11]
            if frac>0:
                nodes.append(left+20+offsets)
                weights.append(frac*np.ones(11)/11)
            nodes,weights = np.concatenate(nodes),np.concatenate(weights)
        elif window == 0:
            nodes,weights = np.array([u]),np.array([1.])
        else:
            offsets = np.linspace(-window,window,round(2*window/(4/15))+1)
            nodes = u+offsets
            weights = np.ones(len(nodes))
            weights[[0,-1]] = .5
            weights /= weights.sum()
        if nodes.min()<t[0]-1e-8 or nodes.max()>t[-1]+1e-8:
            raise ValueError("Endpoint averaging falls outside the recording")
        return float(np.dot(weights,np.interp(nodes,t,value)))
    return endpoint(b)-endpoint(a)


def balance(label):
    with np.load(HERE/f"spin-{label}.npz") as z:
        stocks=dict(zip(z["stock_columns"].tolist(),z["stock"].T))
        rings=dict(zip(z["ring_columns"].tolist(),z["ring"].T))
        age=int(z["age"])
        native_error=float(z["native_error"])
    t,tr=stocks["t"],rings["t"]
    ang=-.5*np.unwrap(np.angle(stocks["Qreal"]+1j*stocks["Qimag"]))
    old=json.loads((PREVIOUS/"spin-history.json").read_text())["f"]["balance"]["latest_windows_interpolated_shell"][0]
    if label=="historical":
        a,b=old["start"]-age,old["end"]-age
    else:
        a=100.
        b=ten_turn_end(t,ang,a)
    def interval(a,b,window):
        def delta(key):
            return matched_change(t,stocks[key],a,b,window)
        def integrated(clock,series,stride=1):
            tt=clock[::stride]
            integ=cumulative_trapezoid(series[::stride],tt,initial=0)
            return matched_change(tt,integ,a,b,window)
        disks={}
        for radius in (16,40):
            r=str(radius)
            loss=-delta("K"+r)
            skew_loss=-delta("Kskew"+r)
            surface=integrated(tr,rings["F"+r+"_2048"])
            grid_flux=integrated(t,stocks["Fgrid"+r])
            torque=integrated(t,stocks["torque"+r])
            disks[r]=dict(physical_loss=loss,skew_loss=skew_loss,ring_flux=surface,
                          grid_out=grid_flux,grid_torque=torque,
                          ring_1024=integrated(tr,rings["F"+r+"_1024"]),
                          ring_512=integrated(tr,rings["F"+r+"_512"]),
                          ring_256=integrated(tr,rings["F"+r+"_256"]),
                          ring_half_cadence=integrated(tr,rings["F"+r+"_2048"],2),
                          torque_half_cadence=integrated(t,stocks["torque"+r],2),
                          boundary_primitive_integral=integrated(t,stocks["boundaryH"+r]),
                          skew_residual=skew_loss-grid_flux+torque)
        inner,outer=disks["16"],disks["40"]
        loss=inner["physical_loss"]
        stored=loss-outer["physical_loss"]
        residual=loss-stored-outer["ring_flux"]
        skew_loss=inner["skew_loss"]
        skew_shell=skew_loss-outer["skew_loss"]
        grid_res=skew_loss-skew_shell-outer["grid_out"]+outer["grid_torque"]
        return dict(start=age+a,end=age+b,clockwise_turns=(np.interp(b,t,ang)-np.interp(a,t,ang))/(2*np.pi),
                    disks=disks,core_loss=loss,shell_change=stored,outward_ring_flux=outer["ring_flux"],
                    stress_gap=residual,stress_gap_fraction=residual/loss,
                    skew_core_loss=skew_loss,skew_shell_change=skew_shell,
                    outward_grid_flux=outer["grid_out"],nonlinear_lattice_torque=outer["grid_torque"],
                    grid_flux_fraction=outer["grid_out"]/skew_loss,
                    lattice_torque_loss_fraction=-outer["grid_torque"]/skew_loss,
                    grid_residual=grid_res,grid_residual_fraction=grid_res/skew_loss)
    out=dict(age=age,native_120_step_max_error=native_error,ring_samples=len(tr),stock_samples=len(t),
             same_endpoint_legacy_weights=interval(a,b,"legacy") if label=="historical" else None,
             matched_mean=interval(a,b,96),shorter_mean=interval(a,b,48),
             raw_at_matched_times=interval(a,b,0),
             raw_first_ten_turns=interval(0,ten_turn_end(t,ang,0),0))
    if label=="historical":
        archive=np.load(PREVIOUS/"core-samples-f.npz")["t_J_Qreal_Qimag"]
        keep=archive[(archive[:,0]>=age)&(archive[:,0]<=age+t[-1])]
        out["archive_check"]=dict(samples=len(keep),
             max_abs_core_J_error=np.max(abs(keep[:,1]+np.interp(keep[:,0]-age,t,stocks["K16"]))),
             max_abs_quadrupole_error=max(np.max(abs(keep[:,i]-np.interp(keep[:,0]-age,t,stocks[key])))
                                         for i,key in ((2,"Qreal"),(3,"Qimag"))),
             original_core_loss=old["core_loss"],original_residual_fraction=old["fraction_of_loss"])
    return out
