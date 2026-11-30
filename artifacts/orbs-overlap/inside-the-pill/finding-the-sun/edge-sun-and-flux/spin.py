"""Record simultaneous disk stocks, circular stresses and discrete torques."""
import argparse
import ctypes
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "boundary-and-oval"))
from diagnostics import Core, GPU, atomic_npz, native_check
from oval import geometry
from replay import kernels, record

RADII = (16., 40.)
RING_COLS = ["t"] + [f"F{int(r)}_{n}" for r in RADII for n in (2048,1024,512,256)]
STOCK_COLS = ["t"] + [f"{name}{int(r)}" for r in RADII
    for name in ("K","Kskew","Fgrid","torque","boundaryH")] + ["Qreal","Qimag"]


def ring_weights(x, y, dx):
    theta = np.arange(1024) * (np.pi/1024)
    c, s = np.cos(theta), np.sin(theta)
    indices, radial, angular = [], [], []
    for radius in RADII:
        col, row = (radius*c-x[0])/dx, (radius*s-y[0])/dx
        ix, iy = np.floor(col).astype(int), np.floor(row).astype(int)
        wx, dwx = record.weights(col-ix)
        wy, dwy = record.weights(row-iy)
        xs = ix[:,None,None] + np.arange(-1,3)[None,None,:]
        ys = iy[:,None,None] + np.arange(-1,3)[None,:,None] - len(y)//2
        index = np.where(ys < 0, (-1-ys)*len(x)+len(x)-1-xs, ys*len(x)+xs)
        gx = wy[:,:,None]*dwx[:,None,:]/dx
        gy = dwy[:,:,None]*wx[:,None,:]/dx
        indices.append(index)
        radial.append(c[:,None,None]*gx+s[:,None,None]*gy)
        angular.append(radius*(-s[:,None,None]*gx+c[:,None,None]*gy))
    return (np.ascontiguousarray(indices, dtype=np.int32),
            np.ascontiguousarray(radial), np.ascontiguousarray(angular))


def run(label, out):
    seed = HERE / f"seed-{label}.npz"
    with np.load(seed) as d:
        parts, age = d["state"], int(d["t"])
        source_digest = str(d["source_sha256"])
    x, y, dx, dt, beta, relax = geometry("f")
    assert parts.shape == (len(y)//2, len(x), 4)
    half = parts[:,:,0].astype(float) + parts[:,:,2]
    jump = parts[:,:,1].astype(float) + parts[:,:,3]
    def layer(upper):
        return np.pad(np.concatenate((upper[::-1,::-1],upper)),1,mode="edge")
    now, old = layer(half), layer(half-jump)
    ring_rows, stock_rows = [], []
    stop = 2200 if label == "historical" else 2240
    ticks = round(stop/(4*dt))
    with tempfile.TemporaryDirectory() as scratch:
        libpath=Path(scratch)/"torque.dylib"
        subprocess.run(["cc","-O3","-std=c11","-dynamiclib",str(HERE/"torque.c"),
                        "-o",str(libpath)], check=True)
        meter=ctypes.CDLL(str(libpath))
        pointer=ctypes.POINTER(ctypes.c_float)
        double=np.ctypeslib.ndpointer(dtype=np.float64,flags="C_CONTIGUOUS")
        integer=np.ctypeslib.ndpointer(dtype=np.int32,flags="C_CONTIGUOUS")
        meter.rings.argtypes=[pointer,integer,double,double,ctypes.c_int,double]
        meter.stocks.argtypes=[pointer,ctypes.c_int,ctypes.c_double,ctypes.c_double,double,double]
        meter.rings.restype=meter.stocks.restype=None
        taps=ring_weights(x,y,dx)
        n=int(np.ceil(40/dx))
        work=np.empty((3,n+8,2*n+8))
        ring,stock=np.empty(8),np.empty(12)
        gpu=GPU(scratch,"f",now,old,relax,dx,dt,True)
        gpu.initial=parts
        gpu.reset()
        native_error=native_check(scratch,gpu,now,old,relax)
        record.RADII,record.N_ANGLE=np.array(RADII),256
        lib,_=kernels(scratch)
        mic=record.observer(lib,x,y,dx,dt)
        sampled=mic(now,old)
        reference=-2*np.pi*np.array(RADII)*(sampled[:,:,1]*sampled[:,:,3]).mean(1)
        core=Core(x,y,dx,dt).read(now,old)
        for tick in range(ticks+1):
            buf=gpu.lib.wave_buffer()
            t=tick*(4*dt)
            meter.rings(buf,*taps,1024,ring)
            ring_rows.append((t,*ring))
            meter.stocks(buf,len(x),dx,dt,work,stock)
            stock_rows.append((t,*stock))
            if tick==0:
                np.testing.assert_allclose(ring[[3,7]],reference,rtol=2e-9,atol=1e-13)
                np.testing.assert_allclose(stock[[0,10,11]],[-core[1],core[2],core[3]],
                                           rtol=2e-10,atol=2e-8)
            if tick%3000==0:
                print(label, f"elapsed {t:.0f}; K16 {stock[0]:.8f}",flush=True)
            if tick<ticks:
                gpu.step(4)
    if not np.isfinite(ring_rows).all() or not np.isfinite(stock_rows).all():
        raise ArithmeticError("Nonfinite spin record")
    atomic_npz(out/f"spin-{label}.npz",ring=ring_rows,stock=stock_rows,
               ring_columns=RING_COLS,stock_columns=STOCK_COLS,age=age,dx=dx,dt=dt,
               native_error=native_error,source_sha256=source_digest)


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("label",choices=["historical","forward"])
    cli.add_argument("--out",type=Path,default=HERE)
    args=cli.parse_args()
    args.out.mkdir(parents=True,exist_ok=True)
    run(args.label,args.out)
