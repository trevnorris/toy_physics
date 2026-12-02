(* Full PV radial density used by this engine's algebra and quadrature. *)
pvDensity[q_,m_,a_]:=q^4(4 a^4 q^10+36 a^3 m^2 q^6+8 a^3 q^8-48 a^2 m^4 q^2+16 a^2 m^2 q^4-3 a^2 q^6-20 a m^4+13 a m^2 q^2-2 a q^4+5 m^2)/(15(a q^4+q^2+m^2)^(7/2));
