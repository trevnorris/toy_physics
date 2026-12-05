(* Independent sharp-kernel evaluation and logarithmic-derivative contours. *)
ClearAll["Global`*"];
out=Last[$ScriptCommandLine];objects=<||>;
enc[x_Association]:=Association[KeyValueMap[#1->enc[#2]&,x]];
enc[x_List]:=enc/@x;enc[x_String]:=x;enc[x_]:=ToString[x,InputForm];
emit[key_,value_]:=Module[{row=enc[value]},AssociateTo[objects,{key->row}];Export[out,objects,"RawJSON"];Print[ExportString[<|"key"->key,"value"->row|>,"RawJSON","Compact"->True]]];
ff[q_]:=Hypergeometric1F1[1,3/2,-q/4];
jone[q_]:=-EulerGamma-Log[q]+2+q HypergeometricPFQ[{1,1},{2,5/2},-q/4]/6;
jtwo[q_]:=2 (ff[q]+1/2-q jone[q]/4)/3;
jthree[q_]:=2 (ff[q]+1/4-q jtwo[q]/4)/5;
kernel[z_]:=(jthree[-z]-1/2)/2;
kprime[z_]:=-(1/4-jthree[-z]/2+z jtwo[-z]/4)/(-2 z);
emit["definition",<|"kernel_over_h"->kernel[z],"h"->"hbar*c/(32*pi^2)","branch"->"Principal Log(-z); physical sheet", "preparation"->"R1 Pop-S0 m=0 xi=0 spin 2"|>];
Do[
 seed=N[6 Log[8 Pi (index+1)]-4 Log[8 Sqrt[Pi]]+I (8 Pi index+7 Pi),80];
 root=z/.FindRoot[kernel[z]==0,{z,seed},WorkingPrecision->80,AccuracyGoal->55,PrecisionGoal->55,MaxIterations->100];
 emit["root_"<>ToString[index],<|"z"->root,"kernel"->kernel[root],"residue_times_h"->1/kprime[root],"omega_over_cLambda"->Sqrt[root],"seed"->seed|>],
{index,{0,5,50}}];
Do[
 vertices={-10+I,40+I,40+height I,-10+height I,-10+I};edges={};
 Do[start=vertices[[j]];finish=vertices[[j+1]];
  value=NIntegrate[(finish-start) kprime[start+t (finish-start)]/kernel[start+t (finish-start)],{t,0,1/4,1/2,3/4,1},WorkingPrecision->70,AccuracyGoal->35,PrecisionGoal->35,MaxRecursion->30,Method->"GlobalAdaptive"];
  AppendTo[edges,value];emit["contour_"<>ToString[height]<>"_edge_"<>ToString[j],<|"integral"->value|>],{j,4}];
 emit["contour_"<>ToString[height],<|"vertices"->vertices,"winding_integral"->Total[edges]/(2 Pi I),"scope"->"Finite physical-sheet rectangle; no global completeness inference"|>],
{height,{40,80,160}}];
messages=$MessageList;emit["kernel_messages",<|"count"->Length[messages],"messages"->messages|>];If[Length[messages]>0,Exit[2]];
