"""Arbitrary-precision quadrature solution of the centered zero-pressure wall BVP."""
import csv
import mpmath as mp
from m1d_wall import EPS, OUT, write_csv


def main():
    with (OUT/"wall.csv").open() as f:
        collocation=list(csv.DictReader(f))
    results=[]
    for e,other in zip(EPS,collocation,strict=True):
        with mp.workdps(60):
            bias=mp.mpf(str(e))
            def speed(theta):
                return 2*mp.sqrt(mp.sin(theta/2)**2+bias*mp.sin(theta/4)**2)
            # Centering removes the translation constant. Both asymptotic
            # boundary conditions fix the conserved normal stress to zero.
            def width(angle):
                return 2*mp.quad(lambda t:1/speed(t),[angle,2*mp.pi])
            H=width(mp.pi)
            face=width(mp.pi/2)
            tension=2*mp.quad(speed,[0,mp.pi,2*mp.pi])
            kap=mp.sqrt(1+bias/4)
            amp=mp.sqrt(bias/(4+bias))
            nodes=[mp.pi*t/8 for t in (1,3,5,7,8,9,11,13,15)]
            residual=max(abs(width(th)/2-mp.asinh(mp.cot(th/4)/amp)/kap) for th in nodes)
            t_exact=8*mp.sqrt(4+bias)+4*bias*mp.asinh(2/mp.sqrt(bias))
            if residual>mp.mpf("1e-48") or abs(t_exact-tension)>mp.mpf("1e-48"):
                raise ArithmeticError("BVP path quadrature")
            results.append(dict(epsilon=e,mH0=mp.nstr(H,48),mH_pi_2=mp.nstr(face,48),
                           tension=mp.nstr(tension,48),profile_coordinate_max_error=mp.nstr(residual,8),
                           collocation_width_error=float(abs(H-mp.mpf(other["H0"])))))
    write_csv("wall_quadrature.csv",results)


if __name__=="__main__":
    main()
