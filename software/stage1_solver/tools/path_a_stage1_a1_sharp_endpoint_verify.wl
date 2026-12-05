(* Independent special-function evaluation of the endpoint-bound diagnostics. *)
ClearAll["Global`*"];{input,out}=Take[$ScriptCommandLine,-2];data=Import[input,"RawJSON"];objects=<||>;
enc[x_Association]:=Association[KeyValueMap[#1->enc[#2]&,x]];enc[x_List]:=enc/@x;enc[x_String]:=x;enc[x_]:=ToString[x,InputForm];
emit[k_,v_]:=Module[{row=enc[v]},AssociateTo[objects,{k->row}];Export[out,objects,"RawJSON"];Print[ExportString[<|"key"->k,"value"->row|>,"RawJSON","Compact"->True]]];
number[t_String]:=Module[{p=StringSplit[ToLowerCase[t],"e"],m,e,d},m=First[p];e=If[Length[p]==2,ToExpression[p[[2]]],0];d=If[StringContainsQ[m,"."],StringLength[Last[StringSplit[m,".",All]]],0];ToExpression[StringReplace[m,"."->""]] 10^(e-d)];
keys=Select[Keys[data],StringEndsQ[#,"_raw"]&];
Do[row=data[key];z=N[number[row["z"]["real"]]+I number[row["z"]["imag"]],160];mass=number[row["mass_squared"]];n=row["n"];v=z/4-mass;vv=Abs[v];aa=Re[v];jj=Sqrt[Pi]Exp[-v]Erfi[Sqrt[v]]/Sqrt[v];nn=n+1;poly=Sum[Pochhammer[1/2,j]/v^(j+1),{j,0,nn-1}];cn=Pochhammer[1/2,nn]2^(nn+1/2);tail=Sum[Binomial[2j,j]/4^j Sum[j!/(k!2^k vv^(j-k+1)),{k,0,j}],{j,0,nn-1}];bound=cn/vv^(nn+1)+2Sqrt[3/2]Exp[-Min[vv/2,aa]]+Exp[-vv/2]tail;actual=Abs[jj-poly];half=Abs[ExpIntegralE[n+1/2,-v]+Exp[v]/v]/Abs[Exp[v]/v];hb=vv^(n+1)/Pochhammer[1/2,n](bound+Sqrt[Pi]Exp[-aa]/Sqrt[vv]);
 emit[key,<|"J"->jj,"J_remainder_actual"->actual,"J_remainder_bound"->bound,"E_half_actual"->half,"E_half_bound"->hb,"raw_margins"->{bound-actual,hb-half},"python_difference"->{actual-number[row["J_remainder_actual"]],half-number[row["E_half_integer_actual_relative_remainder"]]}|>];
 If[Length[$MessageList]>0,emit["kernel_messages",<|"count"->Length[$MessageList],"messages"->$MessageList|>];Exit[2]],{key,keys}];
emit["kernel_messages",<|"count"->Length[$MessageList],"messages"->$MessageList|>];emit["coverage",<|"points"->Length[keys]|>];If[Length[$MessageList]>0,Exit[2]];
