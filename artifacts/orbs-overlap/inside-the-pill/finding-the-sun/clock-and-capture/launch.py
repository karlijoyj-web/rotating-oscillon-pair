"""Evolve the preregistered launches on the full plane with the original solver."""
import argparse
from dataclasses import asdict, dataclass, replace
import json
import os
from pathlib import Path
import sys
import tempfile

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'boundary-and-oval'))
from diagnostics import Core, Diagnostics, GPU, collide, native_check
from oval import geometry

HORIZONS = (2400, 5000, 10000, 20000)
EXTRA_SPACINGS = {'x':.08,'z':1/15,'0.05':.05}
COLUMNS = ('t', 'E16', 'J16', 'Qreal', 'Qimag', 'inertia', 'center_field')


@dataclass(frozen=True)
class Experiment:
    name: str
    speed: float = 0.123
    phase: float = 0.
    angle: float = 0.
    half_shift: bool = False
    invert: bool = False
    center: str = 'quadratic'

    @classmethod
    def from_record(cls, encoded):
        fields = json.loads(encoded)
        # The first recordings predate the centre option and used the original seed.
        fields.setdefault('center', 'original')
        return cls(**fields)


CASES = [
    Experiment('baseline', center='original'),
    Experiment('clock-plus', phase=15.6, center='original'),
    Experiment('clock-minus', phase=-15.6, center='original'),
    Experiment('fast-corrected', .123123, 15.6, center='original'),
    Experiment('clock-quarter', phase=90, center='original'),
    Experiment('clock-half', phase=180, center='original'),
    Experiment('midpoint', .1229385, center='original'),
    Experiment('lower-quarter', .12290775, center='original'),
    Experiment('upper-quarter', .12296925, center='original'),
    Experiment('slower', .122877, center='original'),
    Experiment('fast', .123123, center='original'),
    Experiment('rotated', angle=45, center='original'),
    Experiment('translated', half_shift=True, center='original'),
    Experiment('both', angle=45, half_shift=True, center='original'),
    Experiment('sign-inverse', invert=True, center='original'),
]

ADDITIONAL = [
    Experiment('fast-matched', .123123, 9.855, center='original'),
    Experiment('fast-pericentre', .123123, 17.25, center='original'),
    Experiment('smooth-baseline', center='quadratic'), Experiment('flat-baseline', center='constant'),
    Experiment('smooth-slower', .122877, center='quadratic'), Experiment('smooth-midpoint', .1229385, center='quadratic'),
    Experiment('smooth-fast', .123123, center='quadratic'),
    Experiment('smooth-rotated', angle=45, center='quadratic'),
    Experiment('smooth-translated', half_shift=True, center='quadratic'),
]


def fill_inner_radius(layers, case):
    """Restore only the contribution missing inside each seed's first radial cell."""
    x,y,dx,dt,beta,relax,now,old=layers
    tt,r,q,p=collide.wave.throw.breath_table()
    gamma=1/np.sqrt(1-case.speed**2)
    before=collide.wave.acceleration(now,dx)
    dq,dp=np.zeros_like(beta),np.zeros_like(beta)
    shift=dx/2 if case.half_shift else 0.
    xx,yy=np.meshgrid(x-shift,y-shift)
    theta=np.deg2rad(case.angle)
    across=np.cos(theta)*xx+np.sin(theta)*yy
    along_axis=-np.sin(theta)*xx+np.cos(theta)*yy
    for direction in (1,-1):
        longitudinal=gamma*(direction*along_axis-20)
        rho=np.hypot(across-direction*11.89/2,longitudinal)
        row,col=np.where(rho<r[0])
        if not len(row): continue
        along=longitudinal[row,col]
        time=collide.wave.throw.TMID+np.deg2rad(case.phase)/collide.wave.PITCH+case.speed*along
        field0=np.interp(time,tt,q[:,0])
        velocity0=np.interp(time,tt,p[:,0])
        qcoef=pcoef=0.
        if case.center=='quadratic':
            qcoef=(np.interp(time,tt,q[:,1])-field0)/(r[1]**2-r[0]**2)
            pcoef=(np.interp(time,tt,p[:,1])-velocity0)/(r[1]**2-r[0]**2)
        difference=rho[row,col]**2-r[0]**2
        dq[row,col]+=field0+qcoef*difference
        # On the tilted slice, p_lab = gamma (p_rest + v * d_along q).
        # For q = a + b*r^2, d_along q = 2*b*along, including at the origin.
        dp[row,col]+=gamma*(velocity0+pcoef*difference+2*case.speed*qcoef*along)
    now[1:-1,1:-1]+=dq
    after=collide.wave.acceleration(now,dx)
    # Changing q changes the initial acceleration of neighbouring cells.
    # Rebuild their staggered layer so their physical, centred velocity is preserved.
    old[1:-1,1:-1]+=dq-dt*dp/beta+.5*dt**2*(after-before)
    return layers


def make_layers(grid, case):
    if grid in EXTRA_SPACINGS:
        collide.DX[grid] = EXTRA_SPACINGS[grid]
    cfg = replace(collide.glancing_launch('g123-b11.89-h'), grid=grid, speed=case.speed)
    if not (case.phase or case.angle or case.half_shift):
        x, y, dx, dt, beta, relax, now, old = collide.initial_state(cfg)
    else:
        x, y, dx, dt, beta, relax = geometry(grid)
        shift = dx/2 if case.half_shift else 0.
        xx, yy = np.meshgrid(x-shift, y-shift)
        angle = np.deg2rad(case.angle)
        across = np.cos(angle)*xx + np.sin(angle)*yy
        along = -np.sin(angle)*xx + np.cos(angle)*yy
        field, velocity = collide.wave.shifted_breath(across-cfg.offset/2, along, cfg.height, cfg.speed, case.phase)
        other_field, other_velocity = collide.wave.shifted_breath(across+cfg.offset/2, -along, cfg.height, cfg.speed, case.phase)
        field += other_field
        velocity += other_velocity
        now = np.pad(field, 1, mode='edge')
        old = np.pad(field - dt*velocity/beta + .5*dt**2*collide.wave.acceleration(now, dx), 1, mode='edge')
    layers = (x, y, dx, dt, beta, relax, now, old)
    if case.center != 'original':
        fill_inner_radius(layers, case)
    if case.invert:
        return x, y, dx, dt, beta, relax, -now, -old
    return layers


def write_arrays(path, compressed=True, **arrays):
    with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as handle:
        (np.savez_compressed if compressed else np.savez)(handle, **arrays)
    os.replace(handle.name, path)


def run_case(grid, case, stop, out, restart):
    label = grid + '-' + case.name
    target = out / f'{label}-{stop}.npz'
    index = HORIZONS.index(stop)
    previous = HORIZONS[index-1] if index else 0
    if target.exists():
        with np.load(target) as saved:
            assert saved['rows'][-1,0] == stop and Experiment.from_record(saved['case'].item()) == case
        return
    if previous:
        prior = out / f'{label}-{previous}.npz'
        if not prior.exists():
            return
        with np.load(prior) as saved:
            assert Experiment.from_record(saved['case'].item()) == case
            if saved['rows'][-1,1] < .9*saved['launch'][0]:
                return
    x, y, dx, dt, beta, relax, now, old = make_layers(grid, case)
    total, _ = collide.measure(now, old, beta, x, y, dx, dt, round(collide.BLOCK/dx))
    rows, maps, stamps = [], [], []
    with tempfile.TemporaryDirectory() as scratch:
        gpu = GPU(scratch, grid, now, old, relax, dx, dt, False)
        meter = Diagnostics(scratch, gpu)
        components = np.ctypeslib.as_array(gpu.lib.wave_buffer(), shape=gpu.initial.shape)
        if previous:
            with np.load(restart / f'{label}-{previous}.npz') as loaded:
                assert loaded['time'] == previous and loaded['grid'] == grid
                components[...] = loaded['components']
            with np.load(prior) as saved:
                error = float(saved['native_error'])
                np.testing.assert_array_equal(meter.core(), saved['rows'][-1,1:])
        else:
            error = native_check(scratch, gpu, now, old, relax)
            np.testing.assert_allclose(meter.core(), Core(x,y,dx,dt).read(now,old), rtol=1e-9, atol=2e-8)
        del components, now, old
        for t in range(previous, stop+1, 10):
            moment = meter.core()
            rows.append((t,*moment))
            if (t <= 2400 and t % 50 == 0) or t in HORIZONS:
                _, image = meter.box(round(.8/dx))
                # The same square-root energy encoding used in the original collision film.
                maps.append(np.rint(65535*np.sqrt(image/total[0])).astype(np.uint16))
                stamps.append(t)
            if t < stop:
                gpu.step(round(10/dt))
        rows = np.asarray(rows)
        if not np.isfinite(rows).all():
            raise ArithmeticError(f'Nonfinite moment for {label}')
        if stop < HORIZONS[-1] and rows[-1,1] >= .9*total[0]:
            components = np.ctypeslib.as_array(gpu.lib.wave_buffer(), shape=gpu.initial.shape)
            write_arrays(restart/f'{label}-{stop}.npz', compressed=False,
                         components=components, time=stop, grid=grid)
    write_arrays(target, rows=rows, columns=COLUMNS, map_t=stamps, maps=maps,
                 map_dx=.8, launch=total, native_error=error, grid=grid, dx=dx, dt=dt,
                 case=json.dumps(asdict(case)))
    print(f'{label} through {stop}: E16/E0 = {rows[-1,1]/total[0]:.8f}', flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('grid', choices=['c','h','f',*EXTRA_SPACINGS])
    parser.add_argument('--out', type=Path, default=HERE/'records')
    parser.add_argument('--restart', type=Path, default=HERE/'restart')
    parser.add_argument('--cases', nargs='+', choices=[case.name for case in CASES+ADDITIONAL])
    parser.add_argument('--until', type=int, default=20000, choices=HORIZONS)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    args.restart.mkdir(parents=True, exist_ok=True)
    for end in HORIZONS:
        if end > args.until:
            break
        for experiment in (CASES if args.cases is None else CASES+ADDITIONAL):
            if args.cases is None or experiment.name in args.cases:
                run_case(args.grid, experiment, end, args.out, args.restart)
