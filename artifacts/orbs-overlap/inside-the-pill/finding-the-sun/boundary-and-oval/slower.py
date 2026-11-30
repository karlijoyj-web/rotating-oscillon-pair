"""Repeat the one slower launch with the same and doubled box dimensions."""
import argparse
from dataclasses import replace
from pathlib import Path
import tempfile

import numpy as np
from scipy.ndimage import gaussian_filter

from diagnostics import HERE, GPU, Diagnostics, atomic_npz, collide, native_check

COLUMNS = ("t Ebox E16 Eoutside24 Estrips x_left y_left E8_left "
           "x_right y_right E8_right").split()


def lobe(image, smooth, x, y, right):
    half = len(x)//2
    start, end = (half,len(x)) if right else (0,half)
    iy, ix = np.unravel_index(smooth[:,start:end].argmax(), (len(y),end-start))
    cx, cy = x[ix+start], y[iy]
    for _ in range(3):
        xs, ys = abs(x-cx)<=8, abs(y-cy)<=8
        xx, yy = x[xs][None,:], y[ys][:,None]
        mass = image[np.ix_(ys,xs)] * ((xx-cx)**2+(yy-cy)**2<=64)
        total = mass.sum()
        if total <= 0:
            raise ArithmeticError("Empty lobe aperture")
        cx, cy = (mass*xx).sum()/total, (mass*yy).sum()/total
    return cx, cy, total


def run(scale, destination):
    cfg = replace(collide.glancing_launch("g123-b11.89-h"), speed=.12177,
                  scale=scale, stop=5000)
    x,y,dx,dt,beta,relax,q,old = collide.initial_state(cfg)
    cells = round(collide.BLOCK/dx)
    bx, by = [a.reshape(-1,cells).mean(1) for a in (x,y)]
    reference, initial_map = collide.measure(q,old,beta,x,y,dx,dt,cells)
    frames_at = [300,620,720,1000,1300,1500,1600,1800,2200,5000]
    rows, frames = [], []
    with tempfile.TemporaryDirectory() as scratch:
        gpu = GPU(scratch,"h",q,old,relax,dx,dt,False)
        diag = Diagnostics(scratch,gpu)
        error = native_check(scratch,gpu,q,old,relax)
        del q,old,relax,beta
        for t in range(0,cfg.stop+1,10):
            totals, image = diag.box(cells)
            if t==0:
                np.testing.assert_allclose(totals[0], reference[0], rtol=2e-10)
                np.testing.assert_allclose(image, initial_map, rtol=2e-8, atol=2e-11)
            smooth = gaussian_filter(image, 1.2/collide.BLOCK)
            peaks = [lobe(image,smooth,bx,by,side) for side in (False,True)]
            rows.append((t,*totals,*peaks[0],*peaks[1]))
            if t in frames_at:
                frames.append(image.astype(np.float32))
            if t%500==0:
                print(f"scale {scale}, t {t}, E/E0 {totals[0]/reference[0]:.5f}, "
                      f"right peak ({peaks[1][0]:.1f},{peaks[1][1]:.1f})", flush=True)
            if t<cfg.stop:
                gpu.step(round(10/dt))
    rows = np.array(rows)
    if not np.isfinite(rows).all():
        raise ArithmeticError("Nonfinite trajectory")
    atomic_npz(destination/f"slower-x{scale}.npz", rows=rows,columns=COLUMNS,
               frames=np.asarray(frames), frame_t=frames_at, x=bx,y=by,dx=dx,dt=dt,
               speed=cfg.speed,impact=cfg.offset,phase=cfg.phase,height=cfg.height,
               scale=scale, strips=[64*scale-12,96*scale-16],
               launch_energy=reference[0],launch_spin=reference[5],native_error=error)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("scale",type=int,choices=[1,2])
    p.add_argument("--out",type=Path,default=HERE)
    args=p.parse_args()
    args.out.mkdir(parents=True,exist_ok=True)
    run(args.scale,args.out)
