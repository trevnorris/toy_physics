root=DirectoryName[$InputFileName];
Get[FileNameJoin[{root,"material.wl"}]];
values=<||>;
emit[name_,expr_]:=AssociateTo[values,name->ToString[Factor[expr],InputForm]];
Do[emit["bv"<>ToString[i-1],angular[weights[[i]]]],{i,6}];
(* Substituting v²=y in the moment integral gives Beta(l+1/2,n+1).
   Obtain its ratio by iterating the beta-function integration-by-parts law. *)
ratio[l_] := Product[(j-1/2)/(j+n+1/2),{j,1,l}];
moment=Total[Table[Coefficient[Expand[weights[[2]]],v,2 l] ratio[l],{l,0,2}]];
minimum=x/.First[Solve[D[moment,x]==0,x]];
emit["moment_min",moment/.x->minimum];emit["moment_location",minimum];
kernels={z(a/2+z cc),z(-a+6z bb)};
residues=Limit[z/#,z->0]& /@ kernels;
{po,so}=a {{2,1},{1,-1}}.residues/3;
emit["phi_origin",po];emit["psi_origin",so];
(* Group the two proper-time weight coefficients in the split population. *)
window=wc(pop gs+gx)+(wg-wc)pop gs;
emit["window",Collect[Expand[window],{wg,wc}]];
Do[emit["window_small"<>ToString[nn],Limit[(1-Exp[-z])^nn/z^nn,z->0]],{nn,{2,3}}];
pvWeights={1,pv1,pv2,pv3};pvMasses={0,2,4,6};
pvRule=First[Solve[Table[Sum[pvWeights[[l]] If[d==0,1,pvMasses[[l]]^d],{l,4}]==0,{d,0,2}],Rest[pvWeights]]];
emit["pv_equivalence",Expand[(pvWeights/.pvRule).(zz^(# /2)& /@ pvMasses)-(1-zz)^3]];
emit["levinson",Integrate[-2/(Pi(1+v^2)),{v,0,Infinity}]];
emit["heat_lead",Sqrt[Pi] SeriesCoefficient[Exp[(j^2-n^2)t^2] Erf[j t],{t,0,1}]];
emit["well_log_derivative",D[Log[y^2-j^2]-2Log[y+j],y]];
pShift=reduced[g X];pPhase=reduced[beta phi];
emit["shift_P",pShift];emit["shift_K",D[2X D[pShift,X]-pShift,X]];
emit["shift_slope",D[2X D[pShift,X]-pShift,delta]];
emit["phase_force",D[pPhase,phi]/.phi->0];
emit["euler_lower",lowerForce[1]];
emit["acoustic",Det[symbolLong[1]]];
emit["time_det",Det[First[symbols[1]]]];
(* Static ds²=N²dt²-dx² gives a_x= -N'/N from the connection. *)
staticMetric=DiagonalMatrix[{lapse^2,-1}];
connection=Inverse[staticMetric][[1,1]] D[staticMetric[[1,1]],lapse] nl/2;
hydro=w grad+(1+w)rp connection;
emit["hydrostatic_power",-lapse/(nl rp) (grad/.First[Solve[hydro==0,grad]])];
fried=3 hh-li-3(rho+delta);
fixed=hh/.First[Solve[fried==0,hh]];
cal=li/.First[Solve[(fried/.{hh->initial,rho->ri})==0,li]];
emit["unimod_fixed",D[fixed,delta]];emit["unimod_Hi",D[fixed/.li->cal,delta]];
shifted=DiagonalMatrix[{en+delta,-pp-delta,-pp-delta,-pp-delta}];
emit["global_trace",D[shifted[[1,1]]-Tr[metric.shifted]/4,delta]];
(* Independent base units; the remaining side is the stress-density unit. *)
dims=dimensionTerms[];
Do[emit["dim"<>ToString[i-1],(dims[[i]]-energy).{unit0,unit1,unit2,unit3}],{i,6}];
(* This witness checks the actual squared-mass list recorded by the off-axis integration. *)
sheets=ImportString[#,"RawJSON"]& /@ Import[FileNameJoin[{root,"evidence","A3a","checks_clean_wolfram.jsonl"}],"Lines"];
masses=Association[Map[(#["value"]["case"]->#["value"]["massesSquared"])&,Select[sheets,#["object"]=="independent_spot"&]]];
Export[FileNameJoin[{root,"calculations","wolfram.json"}],<|"expressions"->values,"masses"->masses,"kernel_messages"->Length[$MessageList]|>,"RawJSON"];
Print[ExportString[<|"kernel_messages"->Length[$MessageList]|>,"RawJSON","Compact"->True]];
If[Length[$MessageList]>0,Exit[2]];
