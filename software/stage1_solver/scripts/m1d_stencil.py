"""Test the locked C++ DW::apply directly in an exact Fourier fibre on 24 layers."""
import ctypes
from itertools import product
from math import cos, sin, sqrt
from pathlib import Path
import subprocess
import tempfile

import numpy as np
from m1c_ext_controls import reduced, window
from m1d_wall import ROOT, write_csv


# At fixed parallel momentum, L=1 with four twists implements the Fourier
# fibre exactly. The production constructor and apply routine remain unmodified.
ADAPTER = """
#define main m1cext_program_main
#include "m1c_ext_solve.cpp"
#undef main
extern "C" void fibre(const double* p, const double* massin, double* result, int adj) {
    std::vector<Z> links(5*24,1.);
    for (int w=0; w<24; ++w)
        for (int mu=0; mu<4; ++mu) links[5*w+mu]=std::polar(1.,-p[mu]);
    DW op(1,24,links.data());
    std::copy(massin,massin+24,op.mass.begin());
    std::vector<Z> src(96), dst(96);
    for (int j=0; j<96; ++j) {
        src[j]=1.;
        op.apply(src.data(),dst.data(),adj);
        src[j]=0.;
        for (int i=0; i<96; ++i) {
            result[2*(96*i+j)]=dst[i].real();
            result[2*(96*i+j)+1]=dst[i].imag();
        }
    }
}
"""


def main():
    scratch=ROOT/"_scratch/s11c/model_m_stage1d"
    with tempfile.TemporaryDirectory(dir=scratch) as tmp:
        adapter=Path(tmp)/"adapter.cpp"
        adapter.write_text(ADAPTER)
        binary=Path(tmp)/"fibre.so"
        subprocess.run(["g++","-std=c++17","-O2","-shared","-fPIC","-I",Path(__file__).parent,
                        adapter,"-o",binary],check=True)
        lib=ctypes.CDLL(str(binary))
        vec=np.ctypeslib.ndpointer(dtype=np.float64,flags="C_CONTIGUOUS")
        lib.fibre.argtypes=[vec,vec,vec,ctypes.c_int]
        lib.fibre.restype=None
        def matrix(p,mass,adj):
            result=np.empty((96,96,2))
            lib.fibre(np.ascontiguousarray(p,dtype=float),mass,result,adj)
            return result.view(np.complex128).reshape(96,96)
        rows=[]
        for h,mo in product((4,6,8),(.3,1.87)):
            mass=mo-(mo+1.1)*window(h)
            def probe(p):
                d=matrix(p,mass,1)
                adj=matrix(p,mass,-1)
                shift=np.sum(1-np.cos(p))
                y=matrix([0]*4,mass+shift,1)
                ident=adj@d-y.conj().T@y-np.sum(np.sin(p)**2)*np.eye(96)
                singular=np.linalg.svd(d,compute_uv=False)
                reference=np.repeat(np.linalg.svd(reduced(p,mass,np.ones(24),np.ones(24)),compute_uv=False),2)
                errors=(np.max(abs(ident)),np.max(abs(adj-d.conj().T)),np.max(abs(singular-reference)))
                if max(errors)>7e-14:
                    raise RuntimeError(f"four-spin stencil {h,mo,p,errors}")
                return singular[-1]**2,np.linalg.svd(y,compute_uv=False)[-1]**2,errors
            for center in (0.,.08,.31):
                probes=[probe(np.array([center+offset,0,0,0])) for offset in (-.05,0,.05)]
                energy,lam,errs=zip(*probes)
                curvature=lambda z: ((z[0]+z[2])/2-z[1])/sin(.05)**2
                measured=curvature(energy)
                predicted=cos(2*center)+curvature(lam)
                if abs(measured-predicted)>2e-12:
                    raise RuntimeError("twisted curvature")
                oblique=probe(np.array([.13,-.32,.27,.54]))[2]
                rows.append(dict(H=h,m_out=mo,theta_star=center,v=sqrt(measured),
                    sine_contribution=cos(2*center),Y_curvature=curvature(lam),
                    curvature_error=abs(measured-predicted),
                    max_operator_error=max(e[0] for e in (*errs,oblique)),
                    max_adjoint_error=max(e[1] for e in (*errs,oblique)),
                    max_SVD_error=max(e[2] for e in (*errs,oblique))))
    write_csv("production_stencil.csv",rows)


if __name__=="__main__":
    main()
