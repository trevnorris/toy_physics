(* Independent point values for every finite-axis comparison center. *)
ClearAll["Global`*"];{input,out}=Take[$ScriptCommandLine,-2];data=Import[input,"RawJSON"];objects=<||>;
enc[x_Association]:=Association[KeyValueMap[#1->enc[#2]&,x]];enc[x_List]:=enc/@x;enc[x_String]:=x;enc[x_]:=ToString[x,InputForm];
emit[k_,v_]:=Module[{row=enc[v]},AssociateTo[objects,{k->row}];Export[out,objects,"RawJSON"];Print[ExportString[<|"key"->k,"value"->row|>,"RawJSON","Compact"->True]]];
number[t_String]:=If[StringContainsQ[t,"/"],ToExpression[t],Module[{p=StringSplit[ToLowerCase[t],"e"],m,e,d},m=First[p];e=If[Length[p]==2,ToExpression[p[[2]]],0];d=If[StringContainsQ[m,"."],StringLength[Last[StringSplit[m,".",All]]],0];ToExpression[StringReplace[m,"."->""]]10^(e-d)]];
i1[x_]:=If[x==0,2Log[2],(x+2)Log[x+2]-2(x+1)Log[x+1]+x Log[x]];
moment[l_,j_]:=Factorial[j]/(2^j Product[2l+1+2k,{k,0,j}]);poly={0,1/4,-1/6};norm=1/20;
logmoment[x_,qq_]:=Module[{beta,lr},If[x==0,Return[Sum[-poly[[l+1]](Log[qq]-2Sum[1/(2j+1),{j,0,l}])/(2l+1),{l,0,2}]]];beta=Sqrt[1+4x/qq];lr=Log[qq/x]+2Log[(1+beta)/2];-Sum[poly[[l+1]](Log[x]+beta^(2l+1)lr-2Sum[beta^(2j)/(2(l-j)+1),{j,0,l}])/(2l+1),{l,0,2}]];
eps=number[data["scope"]["epsilon"]];length=N[2ArcSinh[Sqrt[(1+eps)/eps]],180];aa=(Pi/length)^2;
Do[
 base=StringDrop[operandKey,-StringLength["_operands"]];op=data[operandKey];r=number[op["base_mass_squared"]];nn=op["N_positive_reference_modes"];jj=op["tail_start"];order=op["order"];
 refs=Table[If[n<=80,Mean[number/@op["reference_positive_lambda"][[n]]],aa(n+1)^2],{n,1,nn}];refs=N[refs,180];
 sq=If[r==0,Table[(2^(j+2)-2)/((j+1)(j+2)),{j,0,order}],Table[Sum[Binomial[j,k]r^(j-k)(2^(k+2)-2)/((k+1)(k+2)),{k,0,j}],{j,0,order}]];
 weights=Table[Sum[poly[[l+1]]moment[l,k],{l,0,2}],{k,0,order}];
 tailI=N[Sum[(-1)^j sq[[j+1]] Zeta[N[2j+2,220],N[jj,220]]/aa^(j+1),{j,0,order}],160];
 tailC=Table[N[Sum[(-1)^j(j+1)Binomial[j,ell]sq[[j-ell+1]]weights[[ell+1]]Zeta[N[2j+4,220],N[jj,220]]/aa^(j+2),{j,ell,order}],160],{ell,0,order}];
 totalI=i1[N[r,180]]+2(Total[i1/@(refs+r)]+tailI);
 emit[base<>"_coefficient_raw",<|"tail_I1_independent"->tailI,"tail_C_coefficients_independent"->tailC,"Python_tail_I1"->op["free_tail_I1"],"Python_tail_C_coefficients"->op["free_tail_C_coefficients"],"power_sum_method"->"Independent Hurwitz Zeta values; Python used Euler-Maclaurin with a retained remainder."|>];
 keys=Select[Keys[data],StringStartsQ[#,base<>"_interval"]&&StringEndsQ[#,"_raw"]&];
 Do[row=data[key];qq=N[number[row["center_q"]],180];curv=Sum[({1,-2,1}[[shift+1]])(logmoment[N[r+shift,180],qq]+2Total[logmoment[#+r+shift,qq]&/@refs]),{shift,0,2}]+2Sum[tailC[[ell+1]]qq^ell,{ell,0,order}];value=qq totalI/6-qq^2 curv;bounds=number/@row["center"]["reference_real"];
 emit[key,<|"independent_reference_value"->value,"Python_reference_interval"->row["center"]["reference_real"],"lower_margin"->value-bounds[[1]],"upper_margin"->bounds[[2]]-value|>];
 If[Length[$MessageList]>0,emit["kernel_messages",<|"count"->Length[$MessageList],"messages"->$MessageList|>];Exit[2]],{key,keys}],
 {operandKey,Select[Keys[data],StringEndsQ[#,"_operands"]&]}];
emit["kernel_messages",<|"count"->Length[$MessageList],"messages"->$MessageList|>];
emit["coverage",<|"comparison_centers"->Length[Select[Keys[data],StringContainsQ[#,"_interval"]&&StringEndsQ[#,"_raw"]&]],"scope"->"Independent reference values and infinite free-tail coefficients; actual-spectrum uncertainty and interval derivative majorants remain explicit in the Python certificates."|>];
If[Length[$MessageList]>0,Exit[2]];
