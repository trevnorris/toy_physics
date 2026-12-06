(* Independent definite quadrature fixes the wall origin and checks both face locations. *)
Module[{e,th,y,t,d,v,metric,inv,centered,face,grid,res,dx,ke,a,h,nap,partner,rows,
 control,sides,vals,out,msg},
 v=(2 (1-Cos[th]+e (1-Cos[th/2]))) /. th->2 Pi+4 ArcTan[y];
 metric=Factor[TrigExpand[v]/D[2 Pi+4 ArcTan[y],y]^2];
 inv=Integrate[1/Sqrt[metric],y,Assumptions->e>0&&y>0];
 centered=FullSimplify[inv-(inv/.y->0),e>0&&y>0];
 face=FullSimplify[centered/.y->Cot[t/4],e>0&&0<t<Pi];
 grid=Tuples[{{1/10^6,1/10^4,1/100,1/10,1/2,7/2,39/10,9/2},{Pi/3,Pi/2,2Pi/3}}];
 rows=Table[With[{eps=p[[1]],angle=p[[2]]},
 ke=Sqrt[Coefficient[Expand[metric],y,2]/.e->eps];a=Sqrt[(metric/.{y->0,e->eps})]/ke;
 h=2*(face/.{e->eps,t->angle});
 {N[eps,16],N[angle/Pi,16],N[h,24],N[(2Pi+4ArcTan[a Sinh[ke h/2]])-(4Pi-angle),35]}],{p,grid}];
 ke=Sqrt[1+e/4];a=Sqrt[e/(4+e)];
 nap=D[2Pi+4ArcTan[a Sinh[ke dx]],dx];
 (* Check the SUSY partner directly from the logarithmic derivative as a rational identity in exp(k x). *)
 partner=(D[nap,dx]/nap)^2-D[D[nap,dx]/nap,dx];
 res=FullSimplify[Together[TrigToExp[partner-ke^2+2/(Cosh[ke dx]^2 (1+a^2 Sinh[ke dx]^2))]],e>0];
 control=1-Cos[th]+e(1-Cos[th/2]);sides=Simplify[{control/.th->0,control/.th->2Pi}];
 vals=FullSimplify[{0>t&&0<4Pi-t,2Pi>t&&2Pi<4Pi-t},0<t<Pi];
 msg=$MessageList;
 out=<|"centered_primitive"->ToString[centered,InputForm],"face_x"->ToString[face,InputForm],
 "widths"->rows,"partner_residual"->res,"single_leaflet_end_potentials"->Map[ToString[#,InputForm]&,sides],
 "single_leaflet_endpoints_inside_band"->vals,"kernel_messages"->Map[ToString[#,InputForm]&,msg]|>;
 Export["research/pde_ledger_v3/_measurements/model_m_stage1_m1_data/centered_faces.json",out,"RawJSON"];
 Print["faces ",Length[rows]," messages ",Length[$MessageList]," partner residual ",res];
 If[Length[$MessageList]>0||res=!=0||Max[Abs[rows[[All,4]]]]>10^-25,Exit[1]];Exit[0]]
