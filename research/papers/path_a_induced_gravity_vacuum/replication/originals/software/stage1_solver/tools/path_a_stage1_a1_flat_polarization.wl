(* Independent Wolfram flat-space bubble/contact tensor construction. *)
ClearAll["Global`*"];
out = Last[$ScriptCommandLine]; objects = <||>;
enc[x_Association] := Association[KeyValueMap[#1 -> enc[#2] &, x]];
enc[x_List] := enc /@ x; enc[x_String] := x; enc[x_] := ToString[x, InputForm];
emit[key_, value_] := Module[{row = enc[value]}, AssociateTo[objects, {key -> row}]; Export[out, objects, "RawJSON"]; Print[ExportString[<|"key" -> key, "value" -> row|>, "RawJSON", "Compact" -> True]]];
pairs = Flatten[Table[{i,j},{i,4},{j,i,4}],1];
bases = Table[Table[Boole[{a,b}==pair || {b,a}==pair],{a,4},{b,4}],{pair,pairs}];
id4 = IdentityMatrix[4]; zero4 = ConstantArray[0,{4,4}];
ells = {l0,l1,l2,l3}; mom = {q,0,0,0};
ricci[h_] := (q^2 h + Outer[Times,mom,mom] Tr[h] - Outer[Times,mom,h.mom] - Outer[Times,h.mom,mom])/2;
ric = ricci /@ bases; curv = Tr /@ ric;
gamma[h_] := Table[I (mom[[b]] h[[a,c]]+mom[[c]] h[[a,b]]-mom[[a]] h[[b,c]])/2,{a,4},{b,4},{c,4}];
gam = gamma /@ bases;
curvPair[i_,j_] := Expand[Sum[-gam[[i,a,a,b]] gam[[j,b,mu,mu]]-gam[[j,a,a,b]] gam[[i,b,mu,mu]]+gam[[i,a,mu,b]] gam[[j,b,mu,a]]+gam[[j,a,mu,b]] gam[[i,b,mu,a]],{mu,4},{a,4},{b,4}]-Tr[bases[[i]].ric[[j]]]-Tr[bases[[j]].ric[[i]]]];
metricPair[i_,j_] := Module[{h=bases[[i]],jmat=bases[[j]],r,density,vol,value=0},
  r={{{0,0},0,1},{{1,0},1,-Tr[h]/4},{{0,1},-1,-Tr[jmat]/4},{{1,1},0,Tr[h.jmat]/4+Tr[h] Tr[jmat]/16}};
  vol=Tr[h] Tr[jmat]/4-Tr[h.jmat]/2;
  density={{{0,0},0,id4},{{1,0},1,Tr[h] id4/2-h},{{0,1},-1,Tr[jmat] id4/2-jmat},{{1,1},0,vol id4-Tr[h] jmat/2-Tr[jmat] h/2+h.jmat+jmat.h}};
  Do[If[left[[1]]+middle[[1]]+right[[1]]=={1,1},value+=left[[3]] right[[3]] (ells+(middle[[2]]+right[[2]]) mom).middle[[3]].(ells+right[[2]] mom)],{left,r},{middle,density},{right,r}];
  {Expand[value],vol}];
pauli={{{0,1},{1,0}},{{0,-I},{I,0}},{{1,0},{0,-1}}};
gammaD=Prepend[KroneckerProduct[pauli[[2]],#]& /@ pauli,KroneckerProduct[pauli[[1]],IdentityMatrix[2]]];
wv=Table[Table[I (mom[[b]] h[[mu,a]]-mom[[a]] h[[mu,b]])/2,{mu,4},{a,4},{b,4}],{h,bases}];
wd=Table[Table[Sum[wv[[j,mu,a,b]] gammaD[[a]].gammaD[[b]]/4,{a,4},{b,4}],{mu,4}],{j,10}];
cv=Table[Sum[-I (2 ells[[mu]]+mom[[mu]]) wv[[j,mu]],{mu,4}],{j,10}];
cd=Table[Sum[-I (2 ells[[mu]]+mom[[mu]]) wd[[j,mu]],{mu,4}],{j,10}];
vb=Expand[-ells.#.(ells+mom)-q^2 Tr[#]/4]& /@ bases;
emit["direct_vertices",<|"components_one_based"->pairs,"base"->vb,"curvature"->curv,"Dirac_connection"->cd,"vector_connection"->cv,"vector_endomorphism"->ric|>];
(* Exact moments of exp(-l.l), normalized by its zero moment. *)
gaussian[expr_] := Total[Function[term,If[AnyTrue[First[term],OddQ],0,Last[term] Times@@(If[#==0,1,Factorial2[#-1]/2^(#/2)]& /@ First[term])]] /@ CoefficientRules[Expand[expr],ells]];
fp=(1-(1+u/2) ff)/(2 u); fpp=Together[D[fp,u]+D[fp,ff] fp];
duhamel[expr_] := Module[{aver,rem,res},aver=gaussian[expr /. l0->l0-alpha q];rem=Expand[PolynomialRemainder[aver,alpha^2-alpha+tt,alpha]/.alpha->1/2];res=Expand[Coefficient[rem,tt,0] ff-Coefficient[rem,tt,1] fp+Coefficient[rem,tt,2] fpp];Factor[res/.q^4->u^2/.q^2->u]];
tScalar=ConstantArray[0,{10,10}];tDirac=tScalar;tMaxwell=tScalar;
rDensity=tScalar;cDensity=tScalar;r2Density=tScalar;
Do[
 Do[
  {contact,vol}=metricPair[i,j];contact=gaussian[contact];rcontact=curvPair[i,j];
  denR=Expand[rcontact+Tr[bases[[i]]] curv[[j]]/2+Tr[bases[[j]]] curv[[i]]/2];
  conD=Expand[2 Sum[Tr[wd[[i,mu]].wd[[j,mu]]],{mu,4}]];
  conV=Expand[2 Sum[Tr[wv[[i,mu]].wv[[j,mu]]],{mu,4}]];
  base=duhamel[vb[[i]] vb[[j]]]-(contact/.q^2->u);
  sc=base-xi (rcontact/.q^2->u)+duhamel[xi (vb[[i]] curv[[j]]+vb[[j]] curv[[i]])+xi^2 curv[[i]] curv[[j]]]-vol;
  dr=-(4 base-(rcontact/.q^2->u)-(conD/.q^2->u)+duhamel[vb[[i]] curv[[j]]+vb[[j]] curv[[i]]+curv[[i]] curv[[j]]/4-Tr[cd[[i]].cd[[j]]]])+4 vol;
  ve=2 base-(rcontact/.q^2->u)-(conV/.q^2->u)+duhamel[vb[[i]] curv[[j]]+vb[[j]] curv[[i]]+Tr[ric[[i]].ric[[j]]]-Tr[cv[[i]].cv[[j]]]]-2 vol;
  tScalar[[i,j]]=tScalar[[j,i]]=Factor[sc];tDirac[[i,j]]=tDirac[[j,i]]=Factor[dr];tMaxwell[[i,j]]=tMaxwell[[j,i]]=Factor[ve];
  rDensity[[i,j]]=rDensity[[j,i]]=denR/.q^2->u;
  cDensity[[i,j]]=cDensity[[j,i]]=Expand[4 Tr[ric[[i]].ric[[j]]]-4 curv[[i]] curv[[j]]/3]/.q^4->u^2;
  r2Density[[i,j]]=r2Density[[j,i]]=Expand[2 curv[[i]] curv[[j]]]/.q^4->u^2,
 {j,i,10}];
 emit["tensor_row_"<>ToString[i],<|"scalar"->tScalar[[i]],"Dirac"->tDirac[[i]],"Maxwell"->tMaxwell[[i]]|>],
{i,10}];
gauge=Table[mom[[pairs[[i,1]]]] Boole[pairs[[i,2]]==j]+mom[[pairs[[i,2]]]] Boole[pairs[[i,1]]==j],{i,10},{j,4}];
emit["full_tensors",<|"scalar"->tScalar,"Dirac"->tDirac,"Maxwell"->tMaxwell|>];
emit["Ward",<|"scalar"->Map[Factor,tScalar.gauge,{2}],"Dirac"->Map[Factor,tDirac.gauge,{2}],"Maxwell"->Map[Factor,tMaxwell.gauge,{2}]|>];
(* Projection after direct construction; transverse trace and TT are independent. *)
ttMode=Table[Boole[pair=={2,3}],{pair,pairs}];scalarMode=Table[Boole[pair[[1]]==pair[[2]] && pair[[1]]>1],{pair,pairs}];
emit["projections",Association[MapThread[#1-><|"TT_heat_pair"->Factor[ttMode.#2.ttMode],"scalar_heat_pair"->Factor[scalarMode.#2.scalarMode],"TT_norm"->2,"scalar_norm"->3|>&,{{"scalar","Dirac","Maxwell"},{tScalar,tDirac,tMaxwell}}]]];
messages=$MessageList;emit["kernel_messages",<|"count"->Length[messages],"messages"->messages|>];If[Length[messages]>0,Exit[2]];
