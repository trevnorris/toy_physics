(* One evaluation so the final read of $MessageList covers this entire audit. *)
Module[{mass,len,time,charge,uu,hc,cc,vol,den,kk,zz,ss,ff,aa,dd,qq,
 units,need,grades,dx,tt,vv,ep,profile,angleDerivative,wall,ym,kap,amp,xb,
 pot,firstInt,flux,theta,vel,eq,stat,rr,nu,v,kp,vp,ph,rp,gr,pp,gg,ww,
 fl,rstar,am,tm,plane,mat,det,kt,om,up,lo,gg0,gg4,bags,claims,res,
 width,metric,cu,iv,ie,pressure,sp,cv,qt,inverseSlope,measurePath,messages},
 uu={mass,len,time,charge}; hc=mass len^2/time; cc=len/time; vol=len^4;
 den=hc/(time vol); dd=1/len; qq=charge;
 (* Infer coefficient and field grades from kinetic and constraint densities. *)
 kk=den/dd^2; zz=Sqrt[den/(hc cc dd^2)]; ff=Sqrt[den/(hc cc dd)];
 ss=den/(hc cc zz^2); aa=dd;
 units={kk dd^2 time vol,Sqrt[kk/den],Sqrt[kk den],Sqrt[kk den]/len,
 Sqrt[kk den]/len^2,hc cc/(kk len^3),kk dd^2/den,cc^2 den/kk,
 kk dd/cc,cc den,hc cc dd^2 zz^2 time vol,hc cc ss zz^2,zz^2/dd^3,
 hc cc ff^2 dd,hc cc/Sqrt[kk/den],qq ff^2 vol,qq cc ff^2,hc aa/qq,
 hc aa dd/qq,hc cc aa dd/qq,cc qq^2/hc,den/(hc cc dd^2 aa^2),kk dd^2 len};
 need={hc,len,mass/(len time^2),mass/(len^2 time^2),mass/(len^3 time^2),1,1,1/time^2,
 hc/vol,mass/(len time^3),hc,den,1,den,mass len^2/time^2,qq,qq/(len^3 time),
 mass len/(time qq),mass/(time qq),mass len/(time^2 qq),qq^2/(mass len),1/len,mass/(len time^2)};
 grades=MapThread[Function[{a,b},With[{p=PowerExpand[a/b]},
 {ToString[PowerExpand[a],InputForm],ToString[b,InputForm],Table[Exponent[p,j],{j,uu}]}]],{units,need}];
 pot=1-Cos[theta]+ep (1-Cos[theta/2]); wall=vel^2/2+pot;
 firstInt=Simplify[vel D[wall,vel]-wall];
 (* Integrate using the first integral, after the monotone change of coordinate. *)
 angleDerivative=4/(1+ym^2);
 eq=Factor[TrigExpand[pot/.theta->2 Pi+4 ArcTan[ym]]*2/angleDerivative^2];
 kap=Sqrt[Coefficient[Expand[eq],ym,2]]; amp=Simplify[Sqrt[eq/.ym->0]/kap,ep>0];
 inverseSlope=Integrate[1/Sqrt[eq],ym,Assumptions->ep>0&&ym>0];
 xb=FullSimplify[inverseSlope/.ym->Cot[tt/4],ep>0&&0<tt<Pi];
 profile=2 Pi+4 ArcTan[amp Sinh[kap dx]];
 (* Compute tension via cosine quarter-angle measure. *)
 flux=Integrate[8 Sqrt[ep+4 cu^2],{cu,-1,1},Assumptions->ep>0];
 (* Hessians in amplitude, phase velocities and phase gradients, including mixing. *)
 fl=kp (rp^2-gr^2+rr^2 ((nu+ph)^2-pp^2))/2-vp (rr^2-v^2)^2/4+
 gg kp ww ((nu+ph)^2-pp^2-nu^2)/2;
 stat={ph->0,pp->0,rp->0,gr->0}; rstar=up/.First[Solve[(Expand[D[fl,rr]/rr/.stat]/.rr^2->up)==0,up]];
 am=-D[fl,{rr,2}]/kp/.stat; tm=D[D[fl,rr],ph]/(kp rr)/.stat;
 mat={{om^2-kt^2-am,I om tm},{-I om tm,om^2-kt^2}};
 det=Factor[Det[mat]/.rr^2->rstar];
 sp=Simplify[-Coefficient[det,kt,2]/Coefficient[det,om,2]/.{kt->0,om->0}];
 (* Normal current restricted to the kernel of the positive-mass face operator. *)
 gg0=ArrayFlatten[{{0 IdentityMatrix[2],IdentityMatrix[2]},{IdentityMatrix[2],0 IdentityMatrix[2]}}];
 gg4=DiagonalMatrix[{I,I,-I,-I}];
 bags=Table[With[{basis=NullSpace[IdentityMatrix[4]+I side gg4]},
 {basis,Conjugate[basis].gg0.gg4.Transpose[basis]}],{side,{-1,1}}];
 width=1/Sqrt[2(pot+pressure)];
 (* At fixed x: 0=integral derivative + local reciprocal velocity times field derivative. *)
 metric=Simplify[(qt/.First[Solve[0==-iv+qt/vel,qt]])/(-2 ie)];
 claims=<|"first_integral"->firstInt,"y_prime_squared"->eq,"inverse_profile"->inverseSlope,
 "profile"->profile,"face_x"->xb,"tension"->flux,"control_pressure_mismatch"->(pot/.theta->2Pi),
 "width_integrand_pressure_derivative"->D[width,pressure],"fixed_x_dtheta_dH"->metric,
 "width_curvature"->(-1/(-2 ie)),"rho_nu_squared"->rstar,"radial_curvature"->Simplify[am/.rr^2->rstar],
 "dispersion_determinant"->det,"radial_pole_squared"->(-Coefficient[det/.kt->0,om,2]),
 "sound_speed_squared_over_c_squared"->sp,"bending_cone_kw_squared_over_kpar_squared"->Factor[1/sp-1],
 "static_portal_force"->(D[fl,ww]/.stat),"left_right_allowed_and_current"->bags|>;
 messages=$MessageList;
 res=<|"engine"->$Version,"balances"->grades,"quantities"->Map[ToString[#,InputForm]&,claims],
 "kernel_messages"->Map[ToString[#,InputForm]&,messages]|>;
 measurePath="research/pde_ledger_v3/_measurements/model_m_stage1_m1_data/wolfram.json";
 Export[measurePath,res,"RawJSON"]; Print["balances ",Length[grades]," messages ",Length[$MessageList]];
 If[Length[$MessageList]>0 || !AllTrue[grades,Last[#]=={0,0,0,0}&],Exit[1]];Exit[0]]
