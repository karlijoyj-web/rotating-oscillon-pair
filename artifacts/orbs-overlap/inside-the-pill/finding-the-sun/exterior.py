"""Continue the measured fourfold carrier from radius 24 into an open linear exterior.

An independent radial finite-difference Helmholtz solve has a gradual absorber
many wavelengths out. Compare its flux against the infinite outgoing solution.
"""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.linalg import solve_banded
from scipy.special import hankel2,kv


def exterior(omega,dt,amplitude,total_spin,dr):
    m=4
    inner=24.
    effective=2*np.sin(omega*dt/2)/dt
    k2=effective**2-1.8**2
    k=np.sqrt(abs(k2))
    if k==0: raise ValueError("At the exact threshold the decaying solution is r^-4 and its flux is zero.")
    width=2*np.pi/k
    sponge=inner+(m+8*2*np.pi)/k
    stop=sponge+8*width
    r=inner+dr*np.arange(round((stop-inner)/dr)+1)
    gamma=(2*k*k/omega)*np.clip((r-sponge)/(stop-sponge),0,1)**2
    band=np.zeros((3,len(r)),complex)
    band[0,2:]=1/dr**2+1/(2*dr*r[1:-1])
    band[2,:-2]=1/dr**2-1/(2*dr*r[1:-1])
    band[1,1:-1]=-2/dr**2+k2-m*m/r[1:-1]**2-1j*omega*gamma[1:-1]
    band[1,[0,-1]]=1.
    forcing=np.zeros(len(r),complex)
    forcing[0]=amplitude
    u=solve_banded((1,1),band,forcing)
    index=int(np.argmin(abs(r-(inner+2*width))))
    # The discrete radial flux is on the face halfway between adjacent cells.
    flux=4*np.pi*m*(r[index]+dr/2)*np.imag(u[index+1]*u[index].conjugate())/dr
    if k2>0:
        target=-8*m*amplitude**2/abs(hankel2(m,k*inner))**2
        model=hankel2(m,k*r[index])/hankel2(m,k*inner)
    else:
        target=0.
        model=kv(m,k*r[index])/kv(m,k*inner)
    return dict(omega=omega,temporal_effective_pitch=effective,open=bool(k2>0),wave_number=float(k),
        reference_radius=inner,reference_amplitude=amplitude,far_radius=float(r[index]),
        sponge_start=float(sponge),outer_radius=float(r[-1]),radial_spacing=dr,
        measured_boundary_driven_far_spin_flux=float(flux),outgoing_formula_spin_flux=float(target),
        fraction_of_original_total_spin_flux=float(flux/total_spin),
        relative_far_magnitude_error=float(abs(u[index]/(amplitude*model))-1),
        fraction_of_far_power_vs_reference=float(abs(u[index]/amplitude)**2))


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("record",type=Path,nargs="+")
    args=parser.parse_args()
    for path in args.record:
        d=json.loads(path.read_text())
        mode=d["modes"]["4"]
        tests=[exterior(mode["measured_at_24"],d["dt"],mode["amplitude_at_24"],
                        d["angular_flux_at_radii"][3],dr) for dr in (.5,.25)]
        output=path.with_name(path.name.replace("read-","exterior-"))
        output.write_text(json.dumps(tests,indent=2,allow_nan=False)+"\n")
        print(d["grid"],d["age"],tests[-1]["open"],tests[-1]["fraction_of_original_total_spin_flux"],flush=True)
