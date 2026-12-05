(* Independent direct logarithmic finite sum and gamma-function infinite tail. *)
ClearAll["Global`*"];{input,gridPath,out}=Take[$ScriptCommandLine,-3];data=Import[input,"RawJSON"];grid=Import[gridPath,"RawJSON"];objects=<||>;
enc[x_Association]:=Association[KeyValueMap[#1->enc[#2]&,x]];enc[x_List]:=enc/@x;enc[x_String]:=x;enc[x_]:=ToString[x,InputForm];
emit[k_,v_]:=Module[{row=enc[v]},AssociateTo[objects,{k->row}];Export[out,objects,"RawJSON"];Print[ExportString[<|"key"->k,"value"->row|>,"RawJSON","Compact"->True]]];
number[t_String]:=If[StringContainsQ[t,"/"],ToExpression[t],Module[{p=StringSplit[ToLowerCase[t],"e"],m,e,d},m=First[p];e=If[Length[p]==2,ToExpression[p[[2]]],0];d=If[StringContainsQ[m,"."],StringLength[Last[StringSplit[m,".",All]]],0];ToExpression[StringReplace[m,"."->""]]10^(e-d)]];
mesh=data["mesh"];lam=N[number/@grid["Richardson_N"<>ToString[mesh]]["positive_lambda_over_kappa2"],200];nn=Length[lam];start=nn+1;eps=1/10;alpha=eps/(1+eps);length=N[2ArcSinh[1/Sqrt[alpha]],200];aa=(Pi/length)^2;bb=3aa+4alpha;cc=aa(7/2+2/(nn+1)+1/(2(nn+1)^2))-1+4alpha;
i1[x_?NumericQ]:=If[x==0,N[2Log[2],200],(x+2)Log[1+1/(x+1)]-x Log[1+1/x]];
trace[x_?NumericQ]:=Module[{delta=Sqrt[bb^2-4aa(cc+x)]},If[delta==0,PolyGamma[1,start+bb/(2aa)]/aa,(PolyGamma[0,start+(bb+delta)/(2aa)]-PolyGamma[0,start+(bb-delta)/(2aa)])/delta]];
logdet[x_?NumericQ]:=Module[{delta=Sqrt[bb^2-4aa(cc+x)]},LogGamma[start+(bb+delta)/(2aa)]+LogGamma[start+(bb-delta)/(2aa)]];
tailI=NIntegrate[Min[s,2-s]trace[s],{s,0,1,2},WorkingPrecision->120,AccuracyGoal->75,PrecisionGoal->75,Method->{"GlobalAdaptive","SymbolicProcessing"->0},MaxRecursion->30];einstein=(i1[N[0,200]]+Total[i1/@lam]+tailI)/6;
emit["parameters",<|"mesh"->mesh,"positive_modes"->nn,"quadratic_coefficients"->{aa,bb,cc},"tail_I1_gamma_resolvent_integral"->tailI,"A_independent"->einstein,"A_difference"->einstein-number[data["parameters"]["A"]],"independent_tail_route"->"Gamma/digamma resolvent; Python used a binomial/Hurwitz-Zeta expansion with explicit remainder."|>];
logmoment[x_?NumericQ,z_?NumericQ]:=If[x==0,-Log[-z]/5+46/75,Module[{beta=Sqrt[1-4x/z]},-(Log[x]+beta^5(Log[-z/x]+2Log[(1+beta)/2])-2(1/5+beta^2/3+beta^4))/5]];
index=0;Do[index++;z=N[number[row["z"]["real"]]+I number[row["z"]["imag"]],200];
 finite=Sum[{1,-2,1}[[j+1]](logmoment[N[j,200],z]+Total[logmoment[#+j,z]&/@lam]),{j,0,2}]/24;
 fun[b_?NumericQ]:=Module[{x=-z(1-b^2)/4},b^4(logdet[x]-2logdet[x+1]+logdet[x+2])/24];
 tail=NIntegrate[fun[b],{b,0,1/4,1/2,3/4,9/10,99/100,1},WorkingPrecision->120,AccuracyGoal->75,PrecisionGoal->75,Method->{"GlobalAdaptive","SymbolicProcessing"->0},MaxRecursion->30];value=z(einstein/2+z(finite+tail));saved=number[row["K2"]["real"]]+I number[row["K2"]["imag"]];
 emit["case"<>ToString[index]<>"_raw",<|"z"->z,"full_quadratic_reference_K"->value,"saved_Python_K"->saved,"absolute_difference"->Abs[value-saved],"relative_difference"->Abs[value-saved]/Abs[value],"finite_curvature"->finite,"infinite_tail_curvature"->tail,"saved_tail_envelope"->row["tail_envelope"],"scope"->"Reference-spectrum cross-check; no replacement of continuum spectral uncertainty by numerical agreement."|>];
 If[Length[$MessageList]>0,emit["kernel_messages",<|"count"->Length[$MessageList],"messages"->$MessageList|>];Exit[2]],{row,data["kernel_points"]}];
emit["kernel_messages",<|"count"->Length[$MessageList],"messages"->$MessageList|>];emit["coverage",<|"kernel_points"->index,"time_inversions_replayed"->0|>];If[Length[$MessageList]>0,Exit[2]];
