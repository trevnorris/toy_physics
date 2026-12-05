(* Direct beta integral of the full E1 form factor at new complex points. *)
ClearAll["Global`*"];
{input,out}=Take[$ScriptCommandLine,-2];data=Import[input,"RawJSON"];objects=<||>;
enc[x_Association]:=Association[KeyValueMap[#1->enc[#2]&,x]];
enc[x_List]:=enc/@x;enc[x_String]:=x;enc[x_]:=ToString[x,InputForm];
emit[k_,v_]:=Module[{row=enc[v]},AssociateTo[objects,{k->row}];Export[out,objects,"RawJSON"];Print[ExportString[<|"key"->k,"value"->row|>,"RawJSON","Compact"->True]]];
number[t_String]:=If[StringContainsQ[t,"/"],ToExpression[t],Module[{p=StringSplit[ToLowerCase[t],"e"],m,e,d},m=First[p];e=If[Length[p]==2,ToExpression[p[[2]]],0];d=If[StringContainsQ[m,"."],StringLength[Last[StringSplit[m,".",All]]],0];ToExpression[StringReplace[m,"."->""]]10^(e-d)]];
ein[x_?NumericQ]:=If[x==0,0,If[Abs[x]<1/4,Sum[(-1)^(j+1)x^j/(j j!),{j,1,100}],ExpIntegralE[1,x]+EulerGamma+Log[x]]];
emit["derivation",<|"Schwinger_recurrence_residual"->FullSimplify[D[Exp[-aa ss]ss^(-nu),ss]+aa Exp[-aa ss]ss^(-nu)+nu Exp[-aa ss]ss^(-nu-1)],"binomial_coefficient_residual"->FullSimplify[(-1)^nn Pochhammer[1/2,nn]/Factorial[nn]-Binomial[-1/2,nn],Assumptions->Element[nn,Integers]&&nn>=0],"scope"->"Independent direct full-kernel E1 beta integrals; finite-expansion intervals retain all remainders."|>];
caseKeys=Select[Keys[data],StringMatchQ[#,RegularExpression["case[0-9]+"]]&];
Do[
 row=data[key];z=N[row["z"][[1]]+I row["z"][[2]],180];r=N[number[row["mass_squared"]],180];p=number/@row["beta_polynomial"];a1=number[row["A1"]];scale=row["scale"];sheet=row["sheet"];beta=Sqrt[1-4r/z];
 logs=If[r==0,Table[(Log[-z]-2Sum[1/(2j+1),{j,0,l}])/(2l+1),{l,0,2}],Table[(Log[r]+beta^(2l+1)(Log[-z/r]+2Log[(1+beta)/2])-2Sum[beta^(2j)/(2(l-j)+1),{j,0,l}])/(2l+1),{l,0,2}]];
 polynomial[x_?NumericQ]:=p.{1,x^2,x^4};
 integral=NIntegrate[polynomial[b]ein[r-z(1-b^2)/4],{b,0,1/4,1/2,3/4,9/10,99/100,999/1000,1},WorkingPrecision->110,AccuracyGoal->65,PrecisionGoal->65,Method->{"GlobalAdaptive","SymbolicProcessing"->0},MaxRecursion->30];
 curvature=-EulerGamma Sum[p[[l+1]]/(2l+1),{l,0,2}]-p.logs+integral+sheet 2Pi I Sum[p[[l+1]]beta^(2l+1)/(2l+1),{l,0,2}];
 i1=If[r==0,1,Exp[-r]-r ExpIntegralE[1,r]];value=If[row["channel"]=="FW",a1/2,-a1]i1 z+scale z^2 curvature;
 ref=row["reference"];center=(Mean[number/@ref["real"]]+I Mean[number/@ref["imag"]]);rad=number[row["full_kernel_error_upper"]];
 emit[key<>"_raw",<|"direct_kernel"->value,"reference_center"->center,"absolute_difference"->Abs[value-center],"saved_error_upper"->rad,"margin"->rad-Abs[value-center],"direct_quadrature"->integral|>];
 If[Length[$MessageList]>0,emit["kernel_messages",<|"count"->Length[$MessageList],"messages"->$MessageList|>];Exit[2]],
 {key,caseKeys}];
emit["kernel_messages",<|"count"->Length[$MessageList],"messages"->$MessageList|>];
emit["coverage",<|"new_full_kernel_points"->Length[caseKeys],"pole_census"->False|>];
If[Length[$MessageList]>0,Exit[2]];
