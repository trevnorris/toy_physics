(* Fresh P1 proper-time verification only. No PV or P2 integral is evaluated. *)
ClearAll["Global`*"];
{massText,out}=Take[$ScriptCommandLine,-2];bulkMass=ToExpression[massText];objects=<||>;
enc[x_Association]:=Association[KeyValueMap[#1->enc[#2]&,x]];
enc[x_List]:=enc/@x;enc[x_String]:=x;enc[x_]:=ToString[x,InputForm];
emit[key_,value_]:=Module[{row=enc[value]},AssociateTo[objects,{key->row}];Export[out,objects,"RawJSON"];Print[ExportString[<|"key"->key,"value"->row|>,"RawJSON","Compact"->True]]];
parameterIntegral=Integrate[(1-x) Exp[-v x],{x,0,1},Assumptions->v>0];
parameterSeries=Series[parameterIntegral,{v,0,8}];
emit["analytic_parameter_reduction",<|"parameter_integral"->parameterIntegral,"Taylor_series"->parameterSeries,"identity_residual"->FullSimplify[parameterIntegral-(v-1+Exp[-v])/v^2,v>0],"mass"->bulkMass,"parent"->"r^2/(4 Pi^(5/2)) integral_delta^infinity du u^(1/2) (1-2 u r^2/3) exp(-u r^2) H(u B), B=M^2+r^4; subtract the symmetry-proven alpha=0 term B=M^2."|>];
moment[nu_,aa_,delta_]:=Gamma[nu,delta aa]/aa^nu;
closed=(moment[1/2,aa,delta]-2 aa moment[3/2,aa,delta]/3)/bb-(moment[-1/2,aa,delta]-moment[-1/2,aa+bb,delta]-2 aa (moment[1/2,aa,delta]-moment[1/2,aa+bb,delta])/3)/bb^2;
deltaDerivative=FullSimplify[D[closed,delta]+Sqrt[delta] (1-2 delta aa/3) Exp[-delta aa] (delta bb-1+Exp[-delta bb])/(delta bb)^2,Assumptions->aa>0&&bb>0&&delta>0];
emit["closed_time_integral",<|"expression"->closed,"lower_endpoint_derivative_residual"->deltaDerivative,"zero_B_limit"->-delta^(3/2) Exp[-delta aa]/3,"series_coefficient_n"->(-bb)^n (-(2 n/3) moment[n+3/2,aa,delta]-2 delta^(n+3/2) Exp[-delta aa]/3)/(n! (n+1) (n+2)),"series_domain"->"B/A<1/16; 100 terms retained. Upper-gamma recurrence is evaluated at 110-digit precision."|>];
timeValue[aa_?NumericQ,bb_?NumericQ,delta_]:=Module[{ex=Exp[-delta aa],total,tn,power=1,factorial=1,term,nu},
 If[bb==0,Return[-delta^(3/2) ex/3]];
 If[bb/aa<1/16,
  total=-delta^(3/2) ex/3;tn=moment[3/2,aa,delta];
  Do[nu=j+1/2;tn=(nu tn+delta^nu ex)/aa;power*=-bb;factorial*=j;
   term=power (-(2 j/3) tn-2 delta^(j+3/2) ex/3)/(factorial (j+1) (j+2));total+=term,{j,1,100}];Return[total]];
 (moment[1/2,aa,delta]-2 aa moment[3/2,aa,delta]/3)/bb-(moment[-1/2,aa,delta]-moment[-1/2,aa+bb,delta]-2 aa (moment[1/2,aa,delta]-moment[1/2,aa+bb,delta])/3)/bb^2];
integrand[y_?NumericQ,delta_]:=If[y==0||y==1,0,Module[{rr=y/(1-y)},rr^2 (timeValue[rr^2,bulkMass^2+rr^4,delta]-timeValue[rr^2,bulkMass^2,delta])/(4 Pi^(5/2) (1-y)^2)]];
Do[
 value=NIntegrate[integrand[y,1/cutoff^2],{y,0,1/4,1/2,3/4,15/16,1},WorkingPrecision->110,AccuracyGoal->40,PrecisionGoal->30,MinRecursion->2,MaxRecursion->30,Method->{"GlobalAdaptive","SymbolicProcessing"->0}];
 emit["PT_"<>ToString[cutoff],<|"speed_coefficient"->value,"g_bound_one_loop"->Sqrt[10^-15/Abs[value]],"M_bulk_over_Lambda"->bulkMass,"cutoff_ratio"->cutoff,"working_precision"->110,"integration_domain"->"Finite y in [0,1], r=y/(1-y); no cutoff at finite r."|>];
 messages=$MessageList;emit["messages_after_PT_"<>ToString[cutoff],<|"count"->Length[messages],"messages"->messages|>];If[Length[messages]>0,Exit[2]],
{cutoff,{1,2,4,8}}];
messages=$MessageList;emit["kernel_messages",<|"count"->Length[messages],"messages"->messages|>];If[Length[messages]>0,Exit[2]];
