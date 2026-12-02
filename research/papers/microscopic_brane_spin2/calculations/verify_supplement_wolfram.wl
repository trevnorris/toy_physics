ClearAll["Global`*"];
If[!StringQ[Environment["S11C_POOLED_GUARD_MANIFEST"]] || StringLength[Environment["S11C_POOLED_GUARD_MANIFEST"]]==0,Exit[2]];args=If[MemberQ[$ScriptCommandLine,"--input"],$ScriptCommandLine,$CommandLine];inp=args[[First@FirstPosition[args,"--input"]+1]];out=args[[First@FirstPosition[args,"--output"]+1]];root=DirectoryName[DirectoryName[inp]];checks={};
ck[id_,ex_,kind_:"algebraic",neg_:False]:=Module[{v=FullSimplify[ex]},AppendTo[checks,<|"id"->id,"value"->ToString[v,InputForm],"category"->kind,"negative_control"->neg,"ok"->TrueQ[If[neg,v!=0,v==0]]|>]];
parse[str_]:=ToExpression[StringReplace[str,{"**"->"^","_"->""}]];
data=Import[FileNameJoin[{root,"evidence/research/pde_ledger_v3/_measurements/paper4_stage1c_tensor.json"}],"RawJSON"];
targets=<|"C1"-><|"tensor_doublet"->KB(1+gammaB)k^2/rhoE+KRic k^4/(4 rhoE),"vector_doublet"->KB k^2/(2 rhoE),"scalar"->(lambdaE-1)/(rhoE(3 lambdaE-1))(KB(1-gammaB)k^2+(2 KR+3 KRic/4)k^4)|>,"C2"-><|"tensor_doublet"->c2^2 k^2(1+beta2 k^2/LambdaHL^2),"scalar"->c2^2(lambdaHL-1)/(3 lambdaHL-1)((2-alphaHL)k^2/alphaHL+(8 beta1+3 beta2)k^4/LambdaHL^2)|>|>;
Do[Do[kernel=parse[data["helicity"][cls<>"_modes"][name]["kernel"]];ck[cls<>"-saved-kernel-"<>name,kernel/.omega^2->targets[cls][name]],{name,Keys[targets[cls]]}];mat=Map[parse,data["parents_and_axis_hessians"][cls<>"_H"],{2}];vars=Variables[Flatten[mat]];rules=Join[{omega->5,k->2,lambdaE->1/5,lambdaHL->1/5,alphaHL->1/2},Thread[vars->3/2]];ck[cls<>"-full-rank",MatrixRank[mat/.rules]-If[cls=="C1",6,7],"structural"],{cls,{"C1","C2"}}];
$Assumptions=b>0&&m>0&&Lambda>0&&mu>0&&Element[n,Reals];
ck["C2-Bessel-deflection",D[BesselK[0,m b],b]+m BesselK[1,m b]];
rr=Sqrt[b^2+x^2];delay=Integrate[(1/2(1+x^2/rr^2)+n/2)/rr^4,{x,-Infinity,Infinity}];ck["D1-ray-four",-D[delay,b]-3 Pi(5+4 n)/(16 b^4)];index=(1/2(1+x^2/rr^2)+n/2)/rr;ck["D1-ray-one",Integrate[-D[index,b],{x,-Infinity,Infinity}]-(2+n)/b];
om=c kn(1+ep(Phi+Psi-h/2))-ep nk;cone=(om+ep nk)^2-(1+2 ep Phi)c^2 kn^2(1+2 ep Psi-ep h);ck["probe-common-cone",D[cone,ep]/.ep->0];
ck["sign-vector-elimination",(-kk aa^2/2+jj aa/.aa->jj/kk)-jj^2/(2 kk)];ck["sign-shift-elimination",(kk aa^2/2+jj aa/.aa->-jj/kk)+jj^2/(2 kk)];
xx=mu^2/Lambda^2;vals={(Lambda^4 Exp[-xx]-mu^2 Lambda^2 Exp[-xx]+mu^4 ExpIntegralE[1,xx])/2,Lambda^2 Exp[-xx]-mu^2 ExpIntegralE[1,xx],ExpIntegralE[1,xx]};Do[ck["E2-threshold-"<>ToString[i-1],D[vals[[i]],Lambda]-2 Lambda^(5-2 i)Exp[-xx]],{i,3}];
(* Euler--Maclaurin from sphere eigenvalues and degeneracies. *)
spectra=<||>;Do[{name,fun,norm,target}=row;integral=Integrate[fun,{ll,0,Infinity},Assumptions->ht>0,GenerateConditions->False];em=integral+(fun/.ll->0)/2-Sum[BernoulliB[2 j]/(2 j)! (D[fun,{ll,2 j-1}]/.ll->0),{j,1,3}];expansion=Expand[Normal[Series[norm em,{ht,0,2}]]];spectra[name]=expansion;ck["E2-spectrum-"<>name<>"-full",Normal[Series[norm em-Sum[target[[j+1]]ht^j,{j,0,2}],{ht,0,2}]]];Do[ck["E2-spectrum-"<>name<>"-"<>ToString[j],Coefficient[expansion,ht,j]-target[[j+1]]],{j,0,2}],{row,{{"S2",(2 ll+1)Exp[-ht ll(ll+1)],ht,{1,1/3,1/15}},{"S4",(ll+1)(ll+2)(2 ll+3)Exp[-ht ll(ll+3)]/6,6 ht^2,{1,2,29/15}}}}];
Do[{name,expr,target}=row;ex=Expand[Normal[Series[expr,{ht,0,2}]]];ck["E2-spectrum-"<>name<>"-full",Normal[Series[expr-Sum[target[[j+1]]ht^j,{j,0,2}],{ht,0,2}]]];Do[ck["E2-spectrum-"<>name<>"-"<>ToString[j],Coefficient[ex,ht,j]-target[[j+1]]],{j,0,2}],{row,{{"S2xR2",spectra["S2"],{1,1/3,1/15}},{"S2xS2",spectra["S2"]^2,{1,2/3,11/45}},{"S4xi",Exp[-12 xis ht]spectra["S4"],{1,2-12 xis,29/15-24 xis+72 xis^2}}}}];
Do[{nm,dd,ee}=row;leading=Expand[6 ht^2 Integrate[dd Exp[-ht ee],{ll,0,Infinity},Assumptions->ht>0,GenerateConditions->False]];Do[ck["control-S4-"<>nm<>"-"<>ToString[j],Coefficient[leading,ht,j]-{1,2}[[j+1]],"mutation",True];AssociateTo[checks[[-1]],"corruption"->"Double S4 "<>nm<>" before integrating the spectral density"],{j,0,1}],{row,{{"degeneracy",(ll+1)(ll+2)(2 ll+3)/3,ll(ll+3)},{"eigenvalue",(ll+1)(ll+2)(2 ll+3)/6,2 ll(ll+3)}}}];
(* Offset degeneracy controls: retain the entire fractional-power residual. *)
Do[
 {nm,dd,ee,norm,target}=row;
 shift=If[nm=="S4",3/2,1/2];
 shiftedDeg=Expand[dd/.ll->heatX-shift];
 shiftedEigen=Expand[ee/.ll->heatX-shift];
 constantEigen=shiftedEigen/.heatX->0;
 (* Exact Gaussian primitive and integration-by-parts recurrence, heatRoot > 0.
    This evaluates the shifted integrals without generic Integrate allocation. *)
 If[Expand[shiftedEigen-constantEigen-heatX^2]=!=0,Print["Non-Gaussian shifted eigenvalue"];Exit[2]];
 gaussianMoments={Sqrt[Pi] Erfc[shift heatRoot]/(2 heatRoot),Exp[-shift^2 heatRoot^2]/(2 heatRoot^2)};
 Do[AppendTo[gaussianMoments,(shift^(power-1) Exp[-shift^2 heatRoot^2]+(power-1)gaussianMoments[[power-1]])/(2 heatRoot^2)],{power,2,Exponent[shiftedDeg,heatX]}];
 integral=Exp[-heatRoot^2 constantEigen] Sum[Coefficient[shiftedDeg,heatX,power]gaussianMoments[[power+1]],{power,0,Exponent[shiftedDeg,heatX]}];
 fun=dd Exp[-ht ee];
 boundary=(fun/.ll->0)/2-Sum[BernoulliB[2 j]/(2 j)! (D[fun,{ll,2 j-1}]/.ll->0),{j,1,3}];
 residualRoot=Assuming[heatRoot>0,Expand[Normal[Series[
   (norm/.ht->heatRoot^2)(integral+(boundary/.ht->heatRoot^2))-(target/.ht->heatRoot^2),
   {heatRoot,0,5}]]]];
 residual=Expand[residualRoot/.heatRoot->Sqrt[ht]];
 ck["control-"<>nm<>"-half-integer",Coefficient[residualRoot,heatRoot,1]/Sqrt[Pi],"mutation",True];
 AssociateTo[checks[[-1]],{"corruption"->"Offset "<>nm<>" degeneracy linear factor by two","full_series_residual"->ToString[residual,InputForm],"witness"->"coefficient of heat_t^(1/2), divided by sqrt(pi)"}],
 {row,{{"S4",(ll+1)(ll+2)(2 ll+1)/6,ll(ll+3),6 ht^2,1+2 ht+29 ht^2/15},{"S2",2 ll+3,ll(ll+1),ht,1+ht/3+ht^2/15}}}];

dims=<|"rho"->{1,-3,0,0},"v"->{0,1,-1,0},"u"->{0,1,0,0},"grad"->{0,-1,0,0},"dt"->{0,0,-1,0},"elastic"->{1,-1,-2,0},"Irot"->{1,-1,0,0},"Krot"->{1,1,-2,0},"rhopsi"->{1,-1,0,0},"omega"->{0,0,-1,0},"muEM"->{1,1,0,-2},"epsEM"->{-1,-3,2,2},"W"->{0,-1,0,1},"c"->{0,1,-1,0},"A"->{1,1,-2,0},"B"->{1,3,-2,0},"R"->{0,-2,0,0},"phi"->{0,2,-1,0},"sigma"->{1,-3,-1,0},"kappaQ"->{0,4,-2,0},"rhoE"->{1,-1,0,0},"KB"->{1,1,-2,0},"KR"->{1,3,-2,0},"Me"->{1,-1,0,0},"Pi"->{1,0,-1,-1},"qvac"->{1,-3,0,0},"chi"->{-1,5,-2,0}|>;
terms={{"elastic-kinetic",{{"rho",1},{"v",2}}},{"elastic-strain",{{"elastic",1},{"grad",2},{"u",2}}},{"Cosserat-time",{{"Irot",1},{"dt",2}}},{"Cosserat-space",{{"Krot",1},{"grad",2}}},{"scalar-time",{{"rhopsi",1},{"dt",2}}},{"scalar-space",{{"rhopsi",1},{"c",2},{"grad",2}}},{"scalar-mass",{{"rhopsi",1},{"omega",2}}},{"W-time",{{"muEM",1},{"W",2},{"dt",2}}},{"W-space",{{"epsEM",-1},{"W",2},{"grad",2}}},{"C1-electric",{{"rhoE",1},{"dt",2}}},{"C1-magnetic",{{"KB",1},{"grad",2}}},{"C1-curvature",{{"KR",1},{"grad",4}}},{"C2-kinetic",{{"Me",1},{"dt",2}}},{"C2-gradient",{{"Me",1},{"c",2},{"grad",2}}},{"fluid-symplectic",{{"rho",1},{"phi",1},{"dt",1}}},{"fluid-source",{{"sigma",1},{"phi",1}}},{"quantum-pressure",{{"kappaQ",1},{"grad",2},{"rho",1}}},{"Hamilton-Pi",{{"Pi",2},{"muEM",-1}}},{"Hamilton-advection",{{"v",1},{"Pi",1},{"W",1},{"grad",1}}},{"EH",{{"A",1},{"R",1}}},{"Weyl",{{"B",1},{"R",2}}},{"q-susceptibility",{{"chi",1},{"qvac",2}}}};
corrupt=<|"rho"->{1,-2,0,0},"elastic"->{1,2,-2,0},"Irot"->dims["rho"],"Krot"->dims["elastic"],"rhopsi"->dims["rho"],"muEM"->dims["epsEM"],"epsEM"->dims["muEM"],"rhoE"->{1,-1,-2,0},"KB"->dims["rhoE"],"KR"->dims["KB"],"Me"->{1,0,-2,0},"sigma"->dims["rho"],"kappaQ"->{0,2,-2,0},"Pi"->{0,-3,0,1},"v"->{0,1,-2,0},"A"->dims["B"],"B"->dims["A"],"chi"->{1,-5,2,0}|>;
Do[got=Total[(#[[2]]dims[#[[1]]])&/@row[[2]]];target={1,-1,-2,0};ck["dim-parent-"<>row[[1]],Total[(got-target)^2],"dimensional"];
name=row[[2,1,1]];bad=corrupt[name];original=dims[name];dims[name]=bad;invalid=Total[(#[[2]]dims[#[[1]]])&/@row[[2]]];dims[name]=original;
ck["dim-parent-negative-"<>row[[1]],Total[(invalid-target)^2],"dimensional",True];AssociateTo[checks[[-1]],{"corrupted_input"->name,"original_dimensions"->original,"mutated_dimensions"->bad,"target_dimensions"->target}],{row,terms}];
Export[out,<|"engine"->"Wolfram","version"->$Version,"checks"->checks,"scope"->"Saved Hessian inputs, independently computed consequences; shared dimensional specification."|>,"RawJSON"];
Print[ExportString[<|"checks"->Length[checks],"failed"->(#["id"] & /@ Select[checks,!TrueQ[#["ok"]]&])|>,"RawJSON"]];If[!And@@Lookup[checks,"ok"],Exit[1]];
