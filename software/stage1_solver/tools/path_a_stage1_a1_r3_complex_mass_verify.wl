(* Independent mass derivatives and triangular integrals at bracket endpoints. *)
ClearAll["Global`*"];{input,out}=Take[$ScriptCommandLine,-2];data=Import[input,"RawJSON"];objects=<||>;
enc[x_Association]:=Association[KeyValueMap[#1->enc[#2]&,x]];enc[x_List]:=enc/@x;enc[x_String]:=x;enc[x_]:=ToString[x,InputForm];
emit[k_,v_]:=Module[{row=enc[v]},AssociateTo[objects,{k->row}];Export[out,objects,"RawJSON"];Print[ExportString[<|"key"->k,"value"->row|>,"RawJSON","Compact"->True]]];
number[t_String]:=If[StringContainsQ[t,"/"],ToExpression[t],Module[{p=StringSplit[ToLowerCase[t],"e"],m,e,d},m=First[p];e=If[Length[p]==2,ToExpression[p[[2]]],0];d=If[StringContainsQ[m,"."],StringLength[Last[StringSplit[m,".",All]]],0];ToExpression[StringReplace[m,"."->""]]10^(e-d)]];
delta=4rr/qq;vv=1+delta;aa=Log[1+Sqrt[vv]]-Log[delta]/2;
h0=4/vv-4aa/vv^(3/2);hj0=4aa/Sqrt[vv];hj2=4(Sqrt[vv]aa-1);
micro=ell*qq/rr+sc*(2p0*h0+2p2*hj0+6p4*hj2);dm=D[micro,rr];
closed=-ell*qq/rr^2+sc/rr*(2p0*((2-4delta)/vv^2+6delta*aa/vv^(5/2))+2p2*(-2/vv-2delta*aa/vv^(3/2))+6p4*(2delta*aa/Sqrt[vv]-2));
emit["derivative_identity",<|"residual"->FullSimplify[dm-closed,rr>0&&Im[qq]<0],"scope"->"Exact local and nonlocal terms are differentiated together before taking an absolute value."|>];
Do[
 inputRow=data["case"<>ToString[index]<>"_input"];bounded=data["case"<>ToString[index]<>"_parts128_raw"];z=N[inputRow["z"][[1]]+I inputRow["z"][[2]],180];qval=-z;mass=number[inputRow["mass_squared"]];poly=number/@inputRow["positive_beta_polynomial"];aval=number[inputRow["positive_A1"]];scale=If[inputRow["channel"]=="FW",1,-6];local=If[scale==1,aval/2-2Total[poly],aval+12Total[poly]];
 expression=dm/.{qq->qval,ell->local,sc->scale,p0->poly[[1]],p2->poly[[2]],p4->poly[[3]]};
 Do[
  j=row["mode"];If[row["method"]=="positive distant-mode denominator bound",Continue[]];vals=N[number/@inputRow["mass_intervals"][[j]],180];locations={First[vals],Mean[vals],Last[vals]};saved=number[Last[row["derivative_bound"]]];
  Do[
   lam=locations[[position]];fun[s_?NumericQ]:=Min[s,2-s]*Abs[expression/.rr->lam+mass+s];peak=Re[z]/4-lam-mass;cuts=Sort[DeleteDuplicates[Join[{0,1,2},If[0<peak<2,{peak},{}]]]];
   val=NIntegrate[fun[s],Evaluate[Prepend[cuts,s]],WorkingPrecision->110,AccuracyGoal->60,PrecisionGoal->60,Method->{"GlobalAdaptive","SymbolicProcessing"->0},MaxRecursion->30];
   emit["case"<>ToString[index]<>"_mode"<>ToString[j]<>"_position"<>ToString[position]<>"_raw",<|"lambda"->lam,"independent_integral_abs_derivative"->val,"saved_uniform_derivative_upper"->saved,"margin"->saved-val,"scope"->"Numerical check at a mass-bracket endpoint or midpoint; full bracket coverage is supplied by the interval integral."|>];
   If[Length[$MessageList]>0,emit["kernel_messages",<|"count"->Length[$MessageList],"messages"->$MessageList|>];Exit[2]],{position,3}],
 {row,bounded["mode_bounds"]}],{index,0,4}];
emit["kernel_messages",<|"count"->Length[$MessageList],"messages"->$MessageList|>];emit["coverage",<|"complex_points"->5,"new_winding_counts"->0|>];If[Length[$MessageList]>0,Exit[2]];
