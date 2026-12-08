(* Independent high-precision partner shooting and response kernels. *)
If[Environment["M1D_WOLFRAM_PART"]==="response",
ClearAll["Global`*"];
checks=<||>;
verify[id_,expr_,expected_,assumptions_:True]:=Module[{d=FullSimplify[expr-expected,assumptions]},
 If[d=!=0,Print[id," residual ",d];Exit[2]];
 AssociateTo[checks,id-><|"derived"->ToString[expr,InputForm],"reference"->ToString[expected,InputForm],"residual"->"0"|>]];
f0=2 Pi+4 ArcTan[y]; k2=1+ep/4; dy2=k2 y^2+ep/4;
verify["profile_Euler",D[f0,{y,2}]dy2+D[f0,y]k2 y,Sin[f0]+ep Sin[f0/2]/2];
verify["W_level",Sin[f0/4]^2,1/(1+y^2),Element[y,Reals]];
lsq=D[f0,y]^2 dy2;
logder=D[Log[lsq],y] Sqrt[dy2]/2;
verify["partner",logder^2-D[logder,y]Sqrt[dy2],
 k2-2/((1+(4+ep)y^2/ep)(1+y^2)),ep>0 && Element[y,Reals]];
verify["width_asymptote",Limit[2ArcSinh[Sqrt[(4+ep)/ep]]/Sqrt[k2]-Log[16/ep],ep->0,Direction->"FromAbove"],0];
verify["Cherenkov_equal_speed",((en-z)^2-(en vel-z)^2-(en^2-(en vel)^2)),2en z (vel-1)];
verify["branon_inertia",(-kp thick grad^2/2-g kp mu win speed grad)/.grad->-g mu win speed/thick,
 kp g^2 mu^2 win^2 speed^2/(2thick)];
verify["Schur_phase",Det[{{x-k-ms,2 I mu om},{-2 I mu om,(1+gam)(x-k)}}]/(x-k-ms)/.om^2->x,
 (1+gam)(x-k)-4mu^2 x/(x-k-ms)];
verify["SME_order",Coefficient[Expand[(g mu wp)^2 x],x],g^2 mu^2 wp^2];
verify["moving_tensor",D[r^-2,{r,2}]-D[r^-2,r]/r,8/r^4];
verify["hedgehog_gradient",Tr[(IdentityMatrix[3]-DiagonalMatrix[{0,0,1}])^2]/r^2,2/r^2];
verify["tube_tension",Sqrt[(ten+disp^2)(1+slope^2)]^2-(Sqrt[ten]+disp slope)^2,
 (Sqrt[ten] slope-disp)^2];
verify["endpoint_require",tau^2/(tt kt g2 q^2)/.tau->s/a^2,s^2/(tt kt a^4 g2 q^2)];
verify["BI_integral",Beta[1/4,1/4]/6,Gamma[1/4]^2/(6Sqrt[Pi])];
verify["core_curvature",D[j/r+bn r^n,{r,2}]-D[Sqrt[r^4+1]-r^2,r],
 2j/r^3+bn n(n-1)r^(n-2)+2r(1-r^2/Sqrt[r^4+1])];
verify["PPN_pair",((7+a1-a2)/2+(1+a2)/2)/2,2+a1/4];
verify["PV_truncation",SeriesCoefficient[-1/(1+2u),{u,0,2}]/(-2),2];
verify["elastic_Riemann",D[D[v1[x,y],x],{y,2}]+D[D[v2[x,y],y],{x,2}]
 -D[D[v1[x,y],y]+D[v2[x,y],x],x,y],0];
verify["mass_sensitivity",D[Log[Exp[-kap h]/ff[h]^eta],h],-kap-eta ff'[h]/ff[h],ff[h]>0];
verify["gravitational_Yukawa",((ma da)(mb db)/(4Pi th))/(grav ma mb),da db/(4Pi th grav)];
verify["brane_source_projector",Integrate[Cos[2Pi j w/l],{w,0,l}],0,Element[j,Integers] && j!=0 && l>0];
verify["L1_homotopy",(1-s)fld/.s->1,0];
verify["dual_volume_index",(5-2)+2,5];
verify["species_intercepts",Total[(Limit[#/p,p->0]-1)^2&/@{Sin[p],ArcSinh[Sin[p]],2Sin[p/2],2ArcSinh[Sin[p/2]]}],0];
(* Smooth partner is even. The physical radion is the partner ground state.
   Decaying boundary condition at x=X; two cutoffs compare the neglected tail. *)
root[ee_,edge_]:=Module[{kap=Sqrt[1+ee/4],amp=ee/(4+ee),mis,ev,f,z,ans},
 mis[en_?NumericQ]:=Module[{sol,trial=Rationalize[en,0]},
  sol=NDSolveValue[{f''[z]==(kap^2-trial-2/(Cosh[kap z]^2(1+amp Sinh[kap z]^2)))f[z],
     f[edge]==1,f'[edge]==-Sqrt[kap^2-trial]},f,{z,0,edge},
     WorkingPrecision->42,AccuracyGoal->27,PrecisionGoal->27,MaxSteps->Infinity];
  sol'[0]/sol[0]];
 ans=FindRoot[mis[ev]==0,{ev,N[ee/(2+ee/4),42],N[ee/(2+ee/3),42]},WorkingPrecision->40,AccuracyGoal->21,PrecisionGoal->21];
 ev/.ans];
refinements=Table[With[{s1=root[ee,32],s2=root[ee,40]},
 <|"epsilon"->N[ee],"eigenvalue"->ToString[N[s2,22],InputForm],
   "mass"->N[Sqrt[s2],16],"cutoff_difference"->N[Abs[s2-s1],10]|>],
 {ee,{1/10^6,1/10^5,1/10^4,1/10^3,1/100,1/10,1/2,1,2,7/2}}];
If[Length[$MessageList]>0,Exit[3]];
Export["research/pde_ledger_v3/_measurements/model_m_stage1d_data/response_wolfram.json",
 <|"identities"->checks,"partner_shooting"->refinements,"kernelMessages"->(ToString/@$MessageList)|>,"RawJSON"];
If[Length[$MessageList]>0,Exit[3]];Exit[0]];
(* Independent kernel checks. Units hbar=c=m=1 unless a scale is displayed. *)
ClearAll["Global`*"];
out = "research/pde_ledger_v3/_measurements/model_m_stage1d_data/wolfram.json";
res = <||>;
test[name_, lhs_, rhs_, assumptions_:True] := Module[{residual},
  residual = FullSimplify[lhs-rhs, assumptions];
  AssociateTo[res,name-><|"derived"->ToString[lhs,InputForm],"reference"->ToString[rhs,InputForm],
    "residual"->ToString[residual,InputForm]|>];
  If[residual =!= 0, Print[name," residual ",residual]; Exit[2]]
];
window = (1-Cos[th/2])/2;
lag = kp (rho^2+g window) ((mu+dt)^2-ds^2)/2 -
      vp (rho^2-v^2)^2/4 - kp g window nu^2/2;
rr = Sqrt[v^2+kp mu^2/vp];
test["radial_saddle",D[lag,rho]/.{rho->rr,dt->0,ds->0},0];
test["radial_mass",-D[lag,{rho,2}]/kp/.{rho->rr,dt->0,ds->0},2 vp v^2/kp+2 mu^2];
test["bias",-D[lag,th]/.{dt->0,ds->0},kp g (nu^2-mu^2) Sin[th/2]/8];
pot = 1-Cos[th]+eps(1-Cos[th/2]);
test["interior_curvature",D[pot,{th,2}]/.th->2 Pi,1-eps/4];
portal = lag-(lag/.g->0);
test["phase_vertex",D[portal,dt]/.dt->0,kp g mu window];
test["quadratic_vertex",D[portal,{dt,2}],kp g window];
test["kinetic_mixing",D[lag,th,dt]/.dt->0,kp g mu Sin[th/2]/4];
amp=aa/.First[Solve[{1+aa==bb,v^2(1-aa)==(v^2+g)bb},{aa,bb}]];
test["impedance",amp,-g/(2v^2+g)];
kern={{om^2-kk-mm^2,2 I mu om},{-2 I mu om,(1+gam)(om^2-kk)}};
det=Expand[Det[kern]]/.om^2->x/.om^4->x^2;
sound=cs/.First[Solve[Coefficient[Expand[det/.x->cs kk],kk]==0,cs]];
test["slab_sound",sound,mm^2/(mm^2+4mu^2/(1+gam))];
bulk=Simplify[sound/.{gam->0,mm^2->mzero+2mu^2}];
test["bulk_sound",bulk,(mzero+2mu^2)/(mzero+6mu^2)];
test["sound_half",bulk/.{mu->1/2,mzero->2},5/7];
test["sound_one",bulk/.{mu->1,mzero->2},1/2];
test["radial_pole",det/.kk->0/.x->mm^2+4mu^2/(1+gam),0];
test["static_phase",Limit[om^2 Inverse[kern][[2,2]],om->0],0];
test["static_density",Inverse[kern/.om->0][[1,1]],-1/(kk+mm^2)];
test["moving_green",D[1/r^2,{r,2}],6/r^4];
test["two_phonon_power",Integrate[(r^2+t^2)^-5,{t,-Infinity,Infinity},Assumptions->r>0],35 Pi/(128r^9)];
test["Cherenkov_angle",angle/.First[Solve[speed k angle==cs k,angle]],cs/speed];
test["phase_space_factor",(b^2-p^2-q^2)^2-4p^2 q^2,(b^2-(p+q)^2)(b^2-(p-q)^2)];
test["width_jacobian",Abs[Det[{{1,1},{1,-1}}]^-1],1/2];
test["width_coefficient",(1/(2 b^2)) (1/2) (1/(8 Pi)) (1/(2 Pi)^2)
    (b^4/4) (b^2/2) Integrate[Sqrt[1-t^2],{t,-1,1}]/b^4,1/(2048 Pi^2)];
test["width_flat_overlap",Integrate[(1-t^2)^(5/2),{t,-1,1}],5 Pi/16];
test["Gauss",4 Pi r^2 ten D[force/(4 Pi ten r),r],-force];
test["Neumann",Coefficient[ten dn dh-ten fixed dh,dh],ten(dn-fixed)];
test["scalar_exchange",ten h^2/2-force h/.h->force/ten,-force^2/(2ten)];
test["hedgehog",Integrate[4 Pi r^2 ten (2/r^2)/2,{r,0,rrad}],4 Pi ten rrad];
test["KK_eating",(gauge+shift-(dz+shift))^2,(gauge-dz)^2];
test["real_momentum",D[f[w]^2,w]/2,f[w] f'[w]];
test["phase_curl",D[phi[t,w],t,w]-D[phi[t,w],w,t],0];
test["circle_flux",Exp[I k ww1]-Exp[I k ww2]/.k->0,0];
test["face_kinetics",((com+rel/2)^2+(com-rel/2)^2)/2,com^2+rel^2/4];
test["Yukawa_force",-D[Exp[-mm r]/r,r],Exp[-mm r](1+mm r)/r^2];
test["BPS",tau^2/(ten ge^2 q^2)/.tau->Sqrt[ten] ge q,1];
test["KK_drift",D[r^-3,r]/r^-3,-3/r];
test["retardation_tensor",D[Sqrt[r^2+z^2],{z,2}]/.z->0,1/r,r>0];
sc=scharge Normal[Series[Sqrt[1-a^2 t^2]Sqrt[1-b^2 t^2](1+(vd-nv)t^2/2),{t,0,2}]]/.t->1;
inter=sc+vcharge(-1+(vd+nv)/2);
test["Darwin_static",-(inter/.{a->0,b->0,vd->0,nv->0}),vcharge-scharge];
test["Darwin_dot",2 Coefficient[inter,vd],vcharge+scharge];
test["Darwin_nn",2 Coefficient[inter,nv],vcharge-scharge];
test["Darwin_self",2 Coefficient[inter,a,2],-scharge];
test["magnetic_average",Coefficient[inter,vd]+Coefficient[inter,nv],vcharge];
test["S1_mismatch",vcharge/(vcharge-scharge)-1/.scharge->ratio vcharge,ratio/(1-ratio)];
test["BI_constitutive",D[Sqrt[1+disp^2]-1,disp],disp/Sqrt[1+disp^2]];
rad=Sqrt[r^4+b^4]-r^2;
test["BI_radial",r^2(Sqrt[1+(b/r)^4]-1),rad,r>0 && b>0];
test["BI_virial",3rad-D[r rad,r],2b^4/Sqrt[r^4+b^4]];
test["BI_convex",-D[rad,r],2r(1-r^2/Sqrt[r^4+b^4])];
Do[en=j/r+bg r^n;
   test["grow_"<>ToString[n],D[en,r]/.j->n bg r^(n+1),0];
   test["curvature_"<>ToString[n],D[en,{r,2}]/.j->n bg r^(n+1),n(n+1)bg r^(n-2)],
   {n,1,3}];
dyPot=8 y^2/(1+y^2)^2+2eps/(1+y^2);
test["DSG_first_integral",dyPot (1+y^2)^2/8,(1+eps/4)y^2+eps/4];
test["peak_condition",D[dyPot,y]/.y->Sqrt[(4-eps)/(4+eps)],0,0<eps<4];
primitive=4y Sqrt[4y^2+eps]+2eps ArcSinh[2y/Sqrt[eps]];
test["tension_integrand",D[primitive,y],8Sqrt[4y^2+eps],eps>0 && Element[y,Reals]];
test["tension",(primitive/.y->1)-(primitive/.y->-1),8 Sqrt[4+eps]+4eps ArcSinh[2/Sqrt[eps]],eps>0];
test["asymptotic_offset",2 Log[Cot[Pi/8]],2 Log[1+Sqrt[2]]];
test["zero_mode",D[f''[w]-Sin[f[w]]-eps Sin[f[w]/2]/2,w],
    f'''[w]-(Cos[f[w]]+eps Cos[f[w]/2]/4)f'[w]];
test["stiffness",D[1/Sqrt[2(uu+pp)],pp],-(2(uu+pp))^(-3/2)];
test["PN_gap",D[barrier(1-Cos[2Pi z/a])/2,{z,2}]/ten/.z->0,2Pi^2 barrier/(ten a^2)];
test["dielectric_force",-D[disp^2/(2 coeff[th]),th],disp^2 coeff'[th]/(2 coeff[th]^2)];
test["radion_strength",(da ma/Sqrt[ten])(db mb/Sqrt[ten])/(4 Pi grav ma mb),da db/(4 Pi grav ten)];
test["bag_ratio",cut^5/(2eps vo)/.vo->kt mm^2,cut^5/(2eps kt mm^2)];
test["Villain_map",Exp[-1/(2 bv)]/.bv->-1/(2Log[xx]),xx,0<xx<1];
ppn=First[Solve[{7+alpha1-alpha2==0,1+alpha2==0},{alpha1,alpha2}]];
test["PPN_V",alpha1/.ppn,-8];
test["PPN_W",alpha2/.ppn,-1];
test["PV_spatial",Coefficient[1+2u,u]/2,1];
test["PV_beta_exp",Coefficient[Normal[Series[-Exp[-2u],{u,0,2}]],u,2]/(-2),1];
test["embedding",Coefficient[1+t^2 grad^2,t],0];
strain=Outer[Times,{xx,yy,zz},{0,0,k}]+Outer[Times,{0,0,k},{xx,yy,zz}];
proj=DiagonalMatrix[{1,1,0}];
test["elastic_TT",Total[Flatten[(proj.strain.proj-proj Tr[proj.strain]/2)^2]],0];
test["local_alpha",SeriesCoefficient[(1+u)/(1+z u),{u,0,1}],1-z];
aaMat={{j11,j12},{j21,j22}};
zero=ConstantArray[0,{2,2}];
ymat=ArrayFlatten[{{aaMat,zero},{zero,Transpose[aaMat]}}];
kin=KroneckerProduct[{{0,1},{1,0}},IdentityMatrix[2]];
diff=Transpose[ymat-I p kin].(ymat+I p kin)-Transpose[ymat].ymat-p^2 IdentityMatrix[4];
test["Wilson_block",Total[Flatten[Expand[diff]^2]],0];
test["twist",TrigReduce[(Sin[t+p]^2+Sin[t-p]^2)/2-Sin[t]^2],Cos[2t] Sin[p]^2];
Do[test[item[[1]],Normal[Series[item[[2]],{p,0,4}]],p+item[[3]]p^3],
   {item,{{"singular",Sin[p],-1/6},{"fermi_transfer",ArcSinh[Sin[p]],-1/3},
          {"photon_H",2Sin[p/2],-1/24},{"photon_E",2ArcSinh[Sin[p/2]],-1/12}}}];
test["SO4_sine",SeriesCoefficient[2Sin[p/Sqrt[2]]^2-Sin[p]^2,{p,0,4}],1/6];
test["SO4_Wilson",SeriesCoefficient[2(1-Cos[p/Sqrt[2]])-(1-Cos[p]),{p,0,4}],1/48];
(* Independent high precision finite slab spectrum. Diagonalize a single chiral block. *)
step=RotateLeft[IdentityMatrix[24]];
slabs=Flatten[Table[
  shape=Table[If[j==12,0,1/(1+Sinh[ArcSinh[3] Tan[Pi j/24]/Tan[Pi hh/48]]^2/9)],{j,0,23}];
  mass=N[mo-(mo+11/10)shape,36];
  lam[pval_]:=Module[{ym=DiagonalMatrix[1+mass+1-Cos[pval]]-step},Min[Eigenvalues[Transpose[ym].ym]]];
  <|"H"->hh,"m_out"->N[mo],"velocity"->N[Sqrt[1+(lam[1/20]-lam[0])/Sin[1/20]^2],16]|>,
  {hh,{4,6,8}},{mo,{3/10,187/100}}],1];
messages=ToString[#,InputForm]&/@$MessageList;
Export[out,<|"identities"->res,"free"->slabs,"kernelMessages"->messages|>,"RawJSON"];
If[Length[$MessageList]>0,Exit[3]];
Print[Length[res]," exact checks and ",Length[slabs]," slabs"];Exit[0];

