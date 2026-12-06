(* All checks in one top-level evaluation. Keep the kernel message list read-only. *)
Module[{ma,le,ti,qu,en,hb,cc,a,den,kt,unit,expect,dim,grade,grades,
 c,sites,measure,wall,bulk,z,n,inn,out,over,terms,corners,m,wil,signs,pv,kk,
 sin2,ww,u,ev,p,qq,dk,t,cs,ct,si,sj,xx,xj,xi,rest,gg,vs,vc,
 b,h,pp,qq2,sl,theta,prev,nxt,rat,st,kappa,tail,roots,yy,eps,
 vtheta,ang,gy,hh,ff,i,j,flag,height,weights,face,metricDim,ric,ghost,
 gauge,scalar,spinV,spinC,cliff,der,ve,tr,bb,bt,aa,v,ee,res,msg,path},
 en=ma le^2/ti^2; hb=en ti; cc=le/ti; a=le;
 den=hb cc/a^5; kt=den a^2;
 unit={den a^5/(hb cc),kt a^3/(hb cc),kt/a^2,hb cc/a^5,hb cc/a^4,den/kt,
 hb cc/a,a^2 den/kt,qu (en ti/(qu le)) a/hb,hb/qu,a^4 den/(hb cc),en/(a^3 a)};
 expect={1,1,ma/(le^2 ti^2),ma/(le^2 ti^2),ma/(le ti^2),le^-2,en,1,1,
 ma le^2/(ti qu),1/le,ma/(le^2 ti^2)};
 grades=MapThread[Function[{left,right},{ToString[left,InputForm],ToString[right,InputForm],
 Table[Exponent[Cancel[left/right],g],{g,{ma,le,ti,qu}}]}],{unit,expect}];
 measure=Factor[(Times@@Table[c wall[i],{i,3}])/(Times@@Table[c bulk[i],{i,3}])];
 terms[t_]:=Expand[t (2 n-2 over)/2-(-t over)];
 corners=Map[Function[bits, With[{p=Pi bits},{bits,ToString[Expand[m+wil Total[1-Cos[p]]],InputForm]}]],Tuples[{0,1},5]];
 (* The four-spinor determinant is the product of two conjugate pairs. *)
 ev=Expand[(m+ww+I kk)(m+ww-I kk)];
 gg=1/(rest+4-2Cos[xi]-2Cos[xj]); vs=D[1/gg,xj]; vc=D[vs,xj];
 spinV=D[I Sin[xj]+(1-Cos[xj]),xj]; spinC=D[spinV,xj];
 cliff={PauliMatrix[1],PauliMatrix[2]}; der=aa IdentityMatrix[2]+I(bb cliff[[1]]+bt cliff[[2]]);
 ve=v IdentityMatrix[2]+I ee cliff[[1]]; tr=Expand[Tr[MatrixPower[der.ve,2]]/2];
 weights={Exp[-h[height] pp-kappa[height] qq],Exp[-h[height] sl-kappa[height] qq2]};
 face=Expand[D[Total[weights],height]];
 (* Vary the graph action at one interior site, then substitute a geometric tail. *)
 st=((theta-prev)^2+(nxt-theta)^2)/(2 hh^2)+kk^2 theta^2/2;
 tail=Factor[D[st,theta]/.{theta->1,prev->1/rat,nxt->rat}];
 roots=Solve[Numerator[Together[tail]]==0,rat];
 ang=2Pi+4 ArcTan[yy];
 vtheta=1-Cos[ang]+eps(1-Cos[ang/2]);
 gy=Factor[TrigExpand[2 vtheta]/D[ang,yy]^2];
 scalar=ric/6;gauge=metricDim scalar-ric;ghost=-2scalar;
 res=<|"engine"->$Version,"si"->grades,"corner_masses"->corners,
 "log_measure_derivative"->ToString[Factor[c D[measure,c]/measure],InputForm],
 "B_offset_contrast"->ToString[Sum[terms[inn]-terms[out],{i,5}],InputForm],
 "Kout_minus_Kin"->ToString[Expand[(ev/.m->u)-(ev/.m->-u)],InputForm],
 "pressure_sign_condition"->ToString[FullSimplify[(ev/.m->-u)<(ev/.m->u),ww>0&&u>0&&Element[kk,Reals]],InputForm],
 "scalar_vertex_contact"->ToString[{vs,vc},InputForm],
 "scalar_transverse_beta_times_inverse_G4"->ToString[Factor[vs^2 D[gg,xi]^2/(2gg^4)],InputForm],
 "wilson_vertex_contact_components"->ToString[{spinV,spinC},InputForm],
 "wilson_trace_over_four"->ToString[tr,InputForm],"width_insertion_times_Z"->ToString[face,InputForm],
 "discrete_tail"->ToString[tail,InputForm],"tail_roots"->ToString[roots,InputForm],
 "continuum_y_prime_squared"->ToString[gy,InputForm],"continuum_poles_y"->ToString[Solve[Denominator[Together[D[ang,yy]]]==0,yy],InputForm],
 "vector_scalar_ratio"->ToString[Cancel[(gauge+ghost)/scalar],InputForm]|>;
 msg=$MessageList;AssociateTo[res,"kernel_messages"->Map[ToString[#,InputForm]&,msg]];
 path="research/pde_ledger_v3/_measurements/model_m_stage1b_pilot_data/wolfram.json";
 Export[path,res,"RawJSON"];Print["SI rows ",Length[grades]," corners ",Length[corners]," messages ",Length[$MessageList]];
 flag=Length[$MessageList]==0&&AllTrue[grades,Last[#]=={0,0,0,0}&];
 If[flag,Exit[0],Exit[1]]]
