"""Continue the KDK FRSB saddle on the same energies as spectral-grid.csv.

A coarse hierarchy determines the physical branch. Higher Legendre degrees, a distinct
finite-step trace and the ground normalization test the selected continuation.
"""
import csv
from pathlib import Path
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
from numpy.polynomial import Legendre
from physics_continuum import continuum,polish
from physics_staircase import extrapolate
from physics_susy import landmarks,profile,solve as susy_solve,mp

ROOT=Path(__file__).resolve().parent
ET=1.5579424386796993087
P=1.687151134834022925


def small_shape(E):
    d=E-ET
    def pars(q): return np.array([q,5*q**3])
    def derivative(q): return continuum(E,pars(q+1e-15j),2,40).imag/1e-15
    q=brentq(derivative,d,3.5*d,xtol=1e-13)
    return np.pad(pars(q),(0,6))


def possible(z):
    t=np.linspace(0,1,97)
    L=Legendre(z[1:])
    v=2*t*t-1
    return 0<z[0]<.5 and (3*L(v)+4*t*t*L.deriv()(v)).min()>-2e-6 and L(1)<1


def anchored(E,small):
    z=np.array(small)
    for order in (1,3,5,7):
        if len(z)<order+1: z=np.pad(z,(0,order+1-len(z)))
        trial,n,state=polish(E,z,order+3,48,12)
        if possible(trial) and abs(trial[0]-z[0])<.04:
            z=trial
        if order==1: one=z[:2].copy()
        if order==5: mid=continuum(E,z,8,48)
    assert possible(z)
    return one,z,mid


def run():
    rows=list(csv.DictReader((ROOT/'spectral-grid.csv').open()))
    energies=np.array([float(v['E']) for v in rows])
    assert abs(energies[0]-ET)<1e-15 and abs(energies[-1]-P)<1e-15
    # Precisely at contact Q=0; x is not identifiable and the RS answer applies.
    # A tiny broken branch has the limiting seed Q~2.9*(E-Et).
    a_energy=[ET]; a_shapes=[np.zeros(8)]; a_middle=[float(rows[0]['U_all'])]
    one=np.array([.0028,1e-7])
    for ix in list(range(3,len(rows)-1,5))+[len(rows)-1]:
        E=energies[ix]
        d=E-ET
        if len(a_energy)==1:
            one=np.array([2.915*d,5*(2.915*d)**3])
        elif len(a_energy)>=3:
            one=one.copy()
            one[0]+=(E-a_energy[-1])*(a_shapes[-1][0]-a_shapes[-2][0])/(a_energy[-1]-a_energy[-2])
        else: one[0]=2.915*d
        if E<1.574:
            z=small_shape(E); o=z[:2]
            mid=continuum(E,z,3,40)
        else:
            o,z,mid=anchored(E,one)
        if z[0]<1e-7:
            raise ValueError(('collapsed',E,z))
        one=o
        a_energy.append(E);a_shapes.append(z);a_middle.append(float(mid))
    spline=CubicSpline(a_energy,a_shapes)
    mp.dps=50
    qm,_=landmarks()
    edge=float(profile(qm)[0])
    largest=0; max_refinement=0; max_grad=0; shape_max=0; worst_shape=0
    labels={}
    fpath=ROOT/'physics-grid.csv'
    with fpath.open('w',newline='') as file:
        out=csv.writer(file)
        out.writerow(['E','U','FRSB_action','U_minus_FRSB','Q','mu','sector','break_at_Q','verification_delta','projected_residual','shape_delta','precision_status'])
        for i,E in enumerate(energies):
            if i==0:
                out.writerow([rows[i]['E'],rows[i]['U_all'],rows[i]['U_all'],0,0,'','contact',0,0,0,0,'RS-contact'])
                continue
            z=small_shape(E) if E<1.574 else spline(E)
            if not possible(z) and E<1.565:
                z=np.r_[z[0],max(1e-18,5*z[0]**3),np.zeros(6)]
            if E<1.574:
                candidate=z
                state=continuum(E,z,2,40,state=True)
                q=z[0]+1e-15j
                res=abs(continuum(E,np.array([q,5*q**3]),2,40).imag)/1e-15
            else:
                candidate,res,state=polish(E,z,10,60,2)
                if res>2e-10:
                    _,direct,_=anchored(E,[z[0],max(z[1],5*z[0]**3)])
                    direct,rdirect,sdirect=polish(E,direct,10,60,3)
                    if possible(direct) and rdirect<res:
                        candidate,res,state=direct,rdirect,sdirect
            if possible(candidate):
                z=candidate
            else:
                # Close to contact tiny shape coefficients are unidentifiable in
                # double precision. Hold the monotone seed and correct just Q.
                assert E<1.575,(E,candidate)
                def qgrad(q):
                    probe=z.astype(complex)
                    probe[0]=q+1e-15j
                    return continuum(E,probe,10,60).imag/1e-15
                for _ in range(3):
                    h=min(1e-5,z[0]/20)
                    curvature=(qgrad(z[0]+h)-qgrad(z[0]-h))/(2*h)
                    z[0]-=qgrad(z[0])/curvature
                z,res,state=polish(E,z,10,60,0)
            assert possible(z) and 0<z[0]<.45,(E,z)
            val,mu,sector,lift=state
            sv,stepdiff=extrapolate(E,z,mu,lift)
            # Higher response degree and altered quadrature, same stationary shape.
            refined=continuum(E,z,12,80)
            diff=max(abs(sv-val),stepdiff,abs(refined-val))
            if E>=edge:
                qs,_,exact,mus,_,_=susy_solve(mp.mpf(rows[i]['E']),float(z[0]))
                other=float(exact)
                shdiff=abs(val-other)
                val=other
                assert mp.mpf('0.277')<qs<mp.mpf('.381') and float(mus)>=2*np.sqrt(10.4)-2e-11
                status='12d-SUSY-and-Galerkin' if shdiff<3e-13 else 'SUSY-direct-Galerkin-check'
            elif E<1.574:
                # Vary the entire shape amplitude. At contact it is numerically much
                # less identifiable than Q. This is a sensitivity measurement only.
                a=z.copy(); a[1]*=.4
                b=z.copy(); b[1]*=1.8
                shdiff=max(abs(continuum(E,y,2,48)-val) for y in (a,b))
                status='small-contact-shape-trial'
            else:
                # Fit an alternative shape independently. Drop all nonconstant shape
                # coefficients, free three, then five, then nine modes (and vary the
                # response order and quadrature as well). Fixed-shape trace checks
                # above are distinct from this stationarity check.
                alt=np.array([z[0],8*z[0]**3])
                for modes in (1,3,5,9):
                    alt=np.pad(alt,(0,modes+1-len(alt)))
                    sol,_,_=polish(E,alt,modes+2,54,7)
                    if possible(sol) and abs(sol[0]-z[0])<.022: alt=sol
                other=continuum(E,alt,11,54)
                shdiff=abs(other-val)
                status=('12d-refits' if max(diff,shdiff)<2.5e-13
                        and format(val,'.12f')==format(other,'.12f') else 'rounding-or-shape-unresolved')
                assert mu<2*np.sqrt(10.4)+1e-6
            if shdiff>shape_max: shape_max,worst_shape=shdiff,E
            labels[status]=labels.get(status,0)+1
            max_grad=max(max_grad,res)
            largest=max(largest,diff)
            max_refinement=max(max_refinement,abs(refined-val))
            assert diff<1e-10 and res<2e-8,(E,res,diff)
            u=float(rows[i]['U_all'])
            assert val<=u+4e-13
            assert val>-2e-10
            out.writerow([rows[i]['E'],rows[i]['U_all'],format(val,'.16f'),
                          format(u-val,'.16g'),format(z[0],'.12g'),format(mu,'.12g'),
                          sector+('-contact-trial' if E<1.574 else ''),
                          format(z[1:].sum(),'.12g'),format(diff,'.3g'),format(res,'.3g'),
                          format(shdiff,'.3g'),status])
    obs=np.array([continuum(e,z,10,60) if e!=ET else float(rows[0]['U_all'])
                  for e,z in zip(a_energy,a_shapes)])
    midmax=np.max(np.abs(obs-np.array(a_middle)))
    print(f'{len(rows)} common energies, {len(a_energy)} continuation anchors.')
    print(f'5-vs-7 shape modes (8-vs-10 response modes), largest anchor action difference {midmax:.3g}.')
    print(f'Maximum independent staircase/extrapolation difference indicator {largest:.3g}.')
    print(f'Maximum quadrature/response refinement difference {max_refinement:.3g}.')
    print(f'Largest projected stationarity residual {max_grad:.3g}.')
    print(f'Largest rowwise alternative-shape difference {shape_max:.3g} at E={worst_shape:.9f}.')
    print('Precision labels:',labels)
    print('Energy and index-density convention: negative energy in KDK, optimize all radial marks.')
    assert abs(obs[-1])<2e-12

if __name__=='__main__':
    run()

