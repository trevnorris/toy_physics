(* Independent derivative majorants and selected leading fixed-point boxes. *)
ClearAll["Global`*"];{input,out}=Take[$ScriptCommandLine,-2];data=Import[input,"RawJSON"];objects=<||>;
enc[x_Association]:=Association[KeyValueMap[#1->enc[#2]&,x]];enc[x_List]:=enc/@x;enc[x_String]:=x;enc[x_]:=ToString[x,InputForm];
emit[k_,v_]:=Module[{row=enc[v]},AssociateTo[objects,{k->row}];Export[out,objects,"RawJSON"];Print[ExportString[<|"key"->k,"value"->row|>,"RawJSON","Compact"->True]]];
number[t_String]:=Module[{p=StringSplit[ToLowerCase[t],"e"],m,e,d},m=First[p];e=If[Length[p]==2,ToExpression[p[[2]]],0];d=If[StringContainsQ[m,"."],StringLength[Last[StringSplit[m,".",All]]],0];ToExpression[StringReplace[m,"."->""]] 10^(e-d)];
mid[p_List]:=Mean[number/@p];upper[p_List]:=Last[number/@p]+10^-82(1+Max[Abs[number/@p]]);
outside[z_,box_Association]:=Max[0,number[box["real"][[1]]]-Re[z],Re[z]-number[box["real"][[2]]],number[box["imag"][[1]]]-Im[z],Im[z]-number[box["imag"][[2]]]];
ll=dd z^degree+ee Exp[z/4]z^exponent;
emit["derivatives",<|"first"->D[ll,z],"second"->D[ll,{z,2}],"leading_zero_residual"->FullSimplify[(D[ll,z]/.ee->-dd z^(degree-exponent)Exp[-z/4])/(dd z^degree)-((degree-exponent)/z-1/4)]|>];
keys=Select[Keys[data],StringEndsQ[#,"_residue_family"]&];
Do[base=StringDrop[key,-StringLength["_residue_family"]];op=data[base<>"_operands"];row=data[key];degree=op["d"];exponent=ToExpression[op["e"]];q=degree-exponent;y=row["Y_min"];r=N[op["R_scaled"]/y,150];av=N[upper[op["Abar"]],150];bv=N[upper[op["Bbar"]],150];cf=N[upper[op["Clog"]],150];ef=Exp[1/4](1-1/y)^(-Abs[exponent]);l2=degree(degree-1)/y^2(1-1/y)^(-Abs[degree-2])+ef((1/4+Abs[exponent]/(y-1))^2+Abs[exponent]/(y-1)^2);rem=(av(1+1/y)^degree+bv ef)/(y-1);err=l2 r+rem/(1-r)^2;center=1/4-Abs[q]/y;sector=(y-1)/10-(4Abs[q]Log[Sqrt[101/100]y]+4cf+1);
 emit[base<>"_bounds",<|"normalized_second_derivative"->l2,"normalized_remainder"->rem,"derivative_error"->err,"center_modulus_lower"->center,"simple_pole_margin"->center-err,"unit_disk_sector_margin"->sector,"saved_error_interval"->row["derivative_disk_radius"]|>];
 dd=N[mid[op["D_real"]]+I mid[op["D_imag"]],160];ee=N[mid[op["E"]],160];
 Do[n=point["n"];yn=N[8Pi n,160];zapprox=I yn+4q Log[I yn]+4Log[-dd/ee];z0=Nest[4q Log[#]+4Log[-dd/ee]+I yn&,zapprox,80];prime=dd z0^degree(q/z0-1/4);residue=1/prime;
  emit[base<>"_n"<>ToString[n],<|"leading_fixed_point"->z0,"fixed_point_residual"->z0-4q Log[z0]-4Log[-dd/ee]-I yn,"leading_prime"->prime,"leading_residue"->residue,"distance_outside_saved_leading_box"->outside[z0,point["leading_root_rectangle"]],"distance_outside_saved_derivative_box"->outside[prime,point["kernel_derivative_rectangle"]],"distance_outside_saved_residue_box"->outside[residue,point["residue_rectangle"]],"role"->"Midpoint-coefficient leading function check, not a replay or substitution for the full nonlinear pole."|>],{point,data[base<>"_frequency_examples"]}];
 If[Length[$MessageList]>0,emit["kernel_messages",<|"count"->Length[$MessageList],"messages"->$MessageList|>];Exit[2]],{key,keys}];
emit["kernel_messages",<|"count"->Length[$MessageList],"messages"->$MessageList|>];emit["coverage",<|"families"->Length[keys],"full_finite_catalog_complete"->False|>];If[Length[$MessageList]>0,Exit[2]];
