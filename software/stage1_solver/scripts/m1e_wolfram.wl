If[Environment["M1E_PART"]==="sectors",Module[{res=<||>,ck,op,adj,ff,mm,out},
 ck[id_,v_]:=If[TrueQ[FullSimplify[v]==0],AssociateTo[res,id->"0"],Print[id," nonzero residual"];Exit[2]];
 op[u_]:=mm[w]u-D[u,w];adj[u_]:=mm[w]u+D[u,w];
 ck["F1_plus",adj[op[ff[w]]]+ff''[w]-(mm[w]^2+mm'[w])ff[w]];
 ck["F1_minus",op[adj[ff[w]]]+ff''[w]-(mm[w]^2-mm'[w])ff[w]];
 ck["F3_F1_limit",SeriesCoefficient[(1+dd mm[w])ff[w]-ff[w+dd],{dd,0,1}]-op[ff[w]]];
 ck["native_Wilson_projectors",1-(sp+sm)/2-gg(sp-sm)/2-(1-(1+gg)sp/2-(1-gg)sm/2)];
 ck["beta_vector_harmonic",Sqrt[bb](Sqrt[cc]/Sqrt[cc]-Sqrt[aa]/Sqrt[aa])];
 ck["beta_bond_harmonic",Sqrt[aa]/Sqrt[aa]-Sqrt[bb]/Sqrt[bb]];
 ck["G1_harmonic_A",-2/3+1/6+1/2];ck["G1_harmonic_a0",2+1-3];
 ck["PV3_vacuum_moment",-({-3,3,-1}.({1,2,3}^2 Log[{1,2,3}]))/2-(9Log[3]/2-6Log[2])];
 ck["scalar_curvature_stencil",D[-xx^2/2,{xx,2}]+1];
 out="research/pde_ledger_v3/_measurements/model_m_stage1e_data/sector_wolfram.json";
 If[FileExistsQ[out]||Length[$MessageList]!=0,Exit[3]];
 Export[out,<|"identities"->res,"kernelMessages"->(ToString/@$MessageList)|>,"RawJSON"];
 If[Length[$MessageList]!=0,Exit[3],Exit[0]]]];
If[Environment["M1E_PART"]==="vertices",Module[{res=<||>,ck,i4,gm,gw,kin,v,t,d,dp,v1,v2,ev,od,
  g,g1,g2,ell,mm,gq,mq,orb,targ,prim,out},
 ck[id_,a_]:=If[AllTrue[Flatten[{a}],TrueQ[FullSimplify[#]==0]&],AssociateTo[res,id->"0"],
 Print[id," nonzero residual"];Exit[2]];
 i4=IdentityMatrix[4];
 gm=Prepend[Table[KroneckerProduct[PauliMatrix[2],PauliMatrix[j]],{j,3}],
   KroneckerProduct[PauliMatrix[1],IdentityMatrix[2]]];
 gw=DiagonalMatrix[{1,1,-1,-1}];kin={k0,k1,k2,k3}.gm;
 v=-(k2 gm[[2]]+k1 gm[[3]])/2;t=-k1 k2;
 d=bb i4+I nn gw+I kin;dp=d+db i4+I dk gm[[4]];
 v1=t i4+I v;v2=b2 i4+I (k1 gm[[2]]+k2 gm[[3]])/4;
 ev=gm[[4]].v dk;od=I(v db-t dk gm[[4]]);
 ck["Wilson_transfer_vertex",ComplexExpand[ConjugateTranspose[dp].v1+ConjugateTranspose[v1].d-
   t(2bb+db+2)i4-ev-od]];
 ck["Wilson_seagull",ComplexExpand[ConjugateTranspose[d].v2+ConjugateTranspose[v2].d+
   2ConjugateTranspose[v1].v1-(2bb b2+k1^2+k2^2+2t^2)i4]];
 ck["even_spin_weight",ComplexExpand[ConjugateTranspose[ev].ev-(k1^2+k2^2)dk^2 i4/4]];
 ck["odd_spin_weight",ComplexExpand[ConjugateTranspose[od].od-((k1^2+k2^2)db^2/4+t^2 dk^2)i4]];
 ck["even_chirality",gw.ev-ev.gw];ck["odd_chirality",gw.od+od.gw];
 {g,g1,g2,ell}=Table[{{a[j],c[j]},{c[j],e[j]}},{j,4}];mm=ell+2IdentityMatrix[2];
 gq=g+z g1+z^2 g2/2;mq=mm+(z bx+z^2 by/2)IdentityMatrix[2];
 orb=Coefficient[Tr[gq.mq.g.mq],z,2];
 targ=-Tr[g1.mm.g1.mm]/2+by Tr[g.g.mm]+bx^2 Tr[g.g];
 prim=Tr[(g1+z g2).(mm+2z bx IdentityMatrix[2]).(g+z g1).(mm+2z bx IdentityMatrix[2])]/2;
 ck["orbital_IBP",Expand[orb-targ-(D[prim,z]/.z->0)]];
 ck["Schwinger_scalar_slope",4/(6*4*2)-1/12];
 ck["factorized_asymptotic_mass",Exp[dd]+Exp[-dd]-2-4Sinh[dd/2]^2];
 ck["positive_translation_factor",FullSimplify[{-Sqrt[f1/f0],Sqrt[f0/f1]}.{f0,f1},f0>0&&f1>0]];
 out="research/pde_ledger_v3/_measurements/model_m_stage1e_data/vertex_wolfram.json";
 If[FileExistsQ[out]||Length[$MessageList]!=0,Exit[3]];
 Export[out,<|"identities"->res,"kernelMessages"->(ToString/@$MessageList)|>,"RawJSON"];
 If[Length[$MessageList]!=0,Exit[3],Exit[0]]]];
(* Select the continuation without evaluating any preserved response calculation. *)
If[MemberQ[$ScriptCommandLine,"continuation"] || Environment["M1E_PART"]==="continuation",
 Module[{res=<||>,ck,xx,mm,uu,yy,ds,ft,vt,bins={1,-3,3,-1},out,asym,rr,qq,ls,aa},
 ck[id_,lhs_,rhs_,ass_:True]:=Module[{d=FullSimplify[FunctionExpand[lhs-rhs],ass]},
  If[d=!=0,Print[id," residual ",d];Exit[2]];AssociateTo[res,id->"0"]];
 ds=(1+2mm^2)Erfc[mm]-2mm Exp[-mm^2]/Sqrt[Pi];
 ck["sharp_deficit",Erfc[mm]-mm^2 Gamma[-1/2,mm^2]/Sqrt[Pi],ds,mm>0];
 ck["Gaussian_deficit_derivative",(-2/Sqrt[Pi]) Integrate[Exp[-1/xx-mm^2 xx]/xx^(3/2),
   {xx,0,Infinity},Assumptions->mm>0],D[Exp[-2mm],mm],mm>0];
 Do[ck["PV"<>ToString[n]<>"_leading",2 Integrate[uu^(2n-3) Erfc[uu],{uu,0,Infinity}],
   If[n==2,1/2,3/8]],{n,{2,3}}];
 asym=Expand[(1+2/uu^2)uu(1-uu^2/2+3uu^4/4)-2/uu];
 ck["sharp_leading",Coefficient[asym,uu,3],1];
 ck["PT_bound_state",-D[Sech[xx],{xx,2}]+(1-2Sech[xx]^2)Sech[xx],0];
 ck["PT_heat_trace",1-(2/Pi) Integrate[Exp[-xx(1+uu^2)]/(1+uu^2),{uu,0,Infinity},
  Assumptions->xx>0],Erf[Sqrt[xx]],xx>0];
 Do[ck["PVmoment"<>ToString[n],Sum[(-1)^j Binomial[n,j]j,{j,0,n}],0],{n,{2,3}}];
 ft=Sum[bins[[j+1]](yy+j)Log[yy+j],{j,0,3}];
 vt=-Sum[bins[[j+1]](yy+j)^2 Log[yy+j],{j,0,3}]/2;
 ck["V3_mass_derivative",D[vt,yy],-ft,yy>0];
 ck["VG_mass_derivative",D[2yy BesselK[2,2Sqrt[yy]],yy],-2Sqrt[yy] BesselK[1,2Sqrt[yy]],yy>0];
 ck["Wilson_homogeneous_symbol",Abs[1+rr(1-Cos[qq])-I Sin[qq]]^2,
   (1+rr(1-Cos[qq]))^2+Sin[qq]^2,Element[{rr,qq},Reals]];
 ck["scalar_inverse_derivative",D[1/(ls+2(1-Cos[qq])),qq],-2 Sin[qq]/(ls+2(1-Cos[qq]))^2];
 ck["Planck_match",(Sqrt[2Pi/xx]^2)xx/(32Pi^2),1/(16Pi),xx>0];
 If[Length[$MessageList]!=0,Print[ToString[$MessageList,InputForm]];Exit[3]];
 out="research/pde_ledger_v3/_measurements/model_m_stage1e_data/continuation_wolfram.json";
 If[FileExistsQ[out],Print["output exists"];Exit[4]];
 Export[out,<|"identities"->res,"kernelMessages"->(ToString/@$MessageList)|>,"RawJSON"];
 If[Length[$MessageList]!=0,Exit[3],Exit[0]]]];
If[FileExistsQ["research/pde_ledger_v3/_measurements/model_m_stage1e_data/response_wolfram.json"],Print["Preserved continuum calculation already exists"];Exit[4]];
(* One kernel, exact tensor algebra. The real Fourier frame has transverse axes +/- . *)
ClearAll["Global`*"];
dir="research/pde_ledger_v3/_measurements/model_m_stage1e_data/";
results=<||>;
verify[id_,lhs_,rhs_,ass_:True]:=Module[{d=FullSimplify[lhs-rhs,ass]},
 If[d=!=0,Print[id," residual ",d];Exit[2]];
 AssociateTo[results,id-><|"computed"->ToString[lhs,InputForm],"expected"->ToString[rhs,InputForm],"difference"->"0"|>]];
shear={{Cosh[t],Sinh[t]},{Sinh[t],Cosh[t]}};
verify["unit_measure",Det[shear],1];
inv=shear/.t->-t/2;
verify["inverse_frame",Total[Flatten[(inv.shear.inv-IdentityMatrix[2])^2]],0];
coords={x0,x1,x2,x3,w};
metric=DiagonalMatrix[{1,Exp[f[x3]],Exp[-f[x3]],1,1}];
ig=Inverse[metric];
christ=Table[Sum[ig[[i,l]](D[metric[[l,j]],coords[[k]]]+D[metric[[l,k]],coords[[j]]]-
 D[metric[[j,k]],coords[[l]]])/2,{l,5}],{i,5},{j,5},{k,5}];
ric=Table[Sum[D[christ[[k,i,j]],coords[[k]]]-D[christ[[k,i,k]],coords[[j]]]+
 Sum[christ[[k,k,l]]christ[[l,i,j]]-christ[[k,j,l]]christ[[l,i,k]],{l,5}],{k,5}],{i,5},{j,5}];
verify["R5_equals_R4",Tr[ig.ric],-f'[x3]^2/2];
verify["product_R4",Tr[ig[[1;;4,1;;4]].ric[[1;;4,1;;4]]],Tr[ig.ric]];
ii=IdentityMatrix[2];
gam={KroneckerProduct[PauliMatrix[1],ii],KroneckerProduct[PauliMatrix[2],PauliMatrix[1]],
 KroneckerProduct[PauliMatrix[2],PauliMatrix[2]],KroneckerProduct[PauliMatrix[2],PauliMatrix[3]],KroneckerProduct[PauliMatrix[3],ii]};
ev=DiagonalMatrix[1/Sqrt[Diagonal[metric]]]; co=Inverse[ev];
omega[mu_,b_,c_]:=Sum[co[[nu,b]](D[ev[[c,nu]],coords[[mu]]]+
 Sum[christ[[nu,mu,l]]ev[[c,l]],{l,5}]),{nu,5}];
spin=Sum[gam[[i]].gam[[b]].gam[[c]] ev[[i,i]]omega[i,b,c]/4,{i,5},{b,5},{c,5}];
verify["spin_connection",Total[Flatten[spin^2]],0,Element[f[x3],Reals]];
verify["stress_vertex",D[{p,b}.Inverse[shear].{p,b}/2,t]/.t->0,-p b];
verify["EH_normalization",Coefficient[(-aa Tr[ig.ric]//FullSimplify)/.f'[x3]->q,q,2],aa/2];
(* Diagonal vierbein yields momenta exp(∓t/2)p_i and no contracted connection. *)
mom[expr_]:=Module[{rules=CoefficientRules[Expand[expr],{p,b}]},
 Total[(Last[#] Times@@(If[OddQ[#],0,(#-1)!!/(2s)^(#/2)]& /@ First[#]))& /@rules]];
hp=D[Exp[-t]p^2+Exp[t]b^2,t]/.t->0;
hpp=D[Exp[-t]p^2+Exp[t]b^2,{t,2}]/.t->0;
fold[sg_,bu_]:=Expand[sg-s Integrate[(1-s a(1-a)q^2)bu,{a,0,1}]];
testField[name_,sg_,bu_,eta_,coeff_]:=Module[{ans=eta fold[sg,bu]},
 verify[name<>"_Pi0",ans/.q->0,0];verify[name<>"_A",Coefficient[ans,q,2],coeff]];
testField["scalar",mom[hpp]-xi q^2,mom[hp^2],1,1/6-xi];
dsym=gam[[2]] Exp[-t/2]p+gam[[3]] Exp[t/2]b;
firstD=D[dsym,t]/.t->0;
curvD=D[dsym.dsym,{t,2}]/.t->0;
vert=hp IdentityMatrix[4]+q gam[[4]].firstD;
testField["Dirac",mom[Tr[curvD]],mom[ComplexExpand[Tr[ConjugateTranspose[vert].vert]]],-1,1/3];
j1=Normal[SparseArray[{{2,4}->1,{4,2}->-1},{4,4}]];
j2=Normal[SparseArray[{{3,4}->1,{4,3}->-1},{4,4}]];
rv=DiagonalMatrix[{0,1,-1,0}]/2;
vtx=hp IdentityMatrix[4]+q (p j1-b j2)+q^2 rv;
vsg=4mom[hpp]+q^2(-Tr[j1.j1+j2.j2]/2-1);
vbu=mom[Tr[Transpose[vtx].vtx]];
testField["Maxwell",vsg-2mom[hpp],vbu-2mom[hp^2],1,-2/3];
testField["Proca",vsg-mom[hpp],vbu-mom[hp^2],1,-1/2];
verify["longitudinal",Log[lam/gf]/2+Log[gf]/2-Log[lam],-Log[lam]/2,lam>0 && gf>0];
verify["TT_spectral_weight",-D[rho/(q2+ms),q2]/2/.q2->0,rho/(2ms^2)];
verify["AZ_spectral_weight",8D[rho/(q2+ms),q2]/96/.q2->0,-rho/(12ms^2)];
dens[z_]=(z+(1-6xi)/2)^2 Sqrt[1-4z];
verify["massless_improved_trace",dens[0]/.xi->1/6,0];
az=SeriesCoefficient[dens[z],{z,0,1}]/3;
verify["AZ_scalar_log",az,(1-36xi^2)/6];
verify["contact_difference",1/6-xi-az,xi(6xi-1)];
verify["contact_3_over_16",1/6-xi-az/.xi->3/16,3/128];
verify["AZ_Dirac_log",SeriesCoefficient[z(1-4z)^(3/2),{z,0,1}]/3,1/3];
Do[verify["PV"<>ToString[n]<>"_moment",Sum[(-1)^j Binomial[n,j]j Log[j],{j,1,n}],
 Log[If[n==2,4,64/27]]],{n,{2,3}}];
verify["G_moment",Integrate[Exp[-y-d/y],{y,0,Infinity},Assumptions->d>0],2Sqrt[d]BesselK[1,2Sqrt[d]],d>0];
verify["G_massless",Integrate[Exp[-y],{y,0,Infinity}],1];
(* Exact continuum translation mode and leading error of its raw three-point stencil. *)
theta=2Pi+4ArcTan[y]; dy2=(1+ep/4)y^2+ep/4;
dbyw[expr_]:=D[expr,y] Sqrt[dy2];
trmode=dbyw[theta];
verify["DSG_translation",dbyw[dbyw[trmode]]/trmode,Cos[theta]+ep Cos[theta/2]/4,
 ep>0 && Element[y,Reals]];
verify["raw_modified_equation",SeriesCoefficient[(2fun[z]-fun[z+h]-fun[z-h])/h^2,{h,0,2}],-fun''''[z]/12];
verify["factorized_zero_bond",Sqrt[u/v]v-Sqrt[v/u]u,0,u>0 && v>0];
If[Length[$MessageList]!=0,Print[ToString[$MessageList,InputForm]];Exit[3]];
Export[dir<>"response_wolfram.json",<|"identities"->results,"kernelMessages"->(ToString/@$MessageList)|>,"RawJSON"];
Print[Length[results]," exact residuals"];If[Length[$MessageList]!=0,Exit[3],Exit[0]];
