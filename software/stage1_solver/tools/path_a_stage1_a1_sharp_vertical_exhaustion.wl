(* Independent arithmetic for the converse sharp-family coverage bounds. *)
ClearAll["Global`*"];{input,out}=Take[$ScriptCommandLine,-2];data=Import[input,"RawJSON"];objects=<||>;
enc[x_Association]:=Association[KeyValueMap[#1->enc[#2]&,x]];enc[x_List]:=enc/@x;enc[x_String]:=x;enc[x_]:=ToString[x,InputForm];
emit[k_,v_]:=Module[{row=enc[v]},AssociateTo[objects,{k->row}];Export[out,objects,"RawJSON"];Print[ExportString[<|"key"->k,"value"->row|>,"RawJSON","Compact"->True]]];
number[t_String]:=Module[{p=StringSplit[ToLowerCase[t],"e"],m,e,d},m=First[p];e=If[Length[p]==2,ToExpression[p[[2]]],0];d=If[StringContainsQ[m,"."],StringLength[Last[StringSplit[m,".",All]]],0];ToExpression[StringReplace[m,"."->""]] 10^(e-d)];
ival[p_List]:=Module[{v=number/@p,pad},pad=If[v=={0,0},0,10^-84(1+Max[Abs[v]])];N[Interval[{v[[1]]-pad,v[[2]]+pad}],100]];
low[x_Interval]:=x[[1,1]];high[x_Interval]:=x[[1,2]];
emit["algebra",<|"zero_disk_bound"->FullSimplify[(a+b)/(1-b)-a-b (1+(a+b)/(1-b))],"contraction_radius"->FullSimplify[4 c/(y-b-c)+ell v/y-v/y/.v->4 c/((1-(b+c)/y)(1-ell))],"uniform_distance_conversion"->Expand[(v/y)(y+v/y)-v(1+v/y^2)]|>];
keys=Select[Keys[data],StringEndsQ[#,"_sector_coverage"]&];
Do[base=StringDrop[key,-StringLength["_sector_coverage"]];op=data[base<>"_operands"];y=data[key]["Y_min"];degree=op["d"];exponent=ToExpression[op["e"]];pp=exponent+3/2;qq=Abs[degree-exponent];dd=ival/@op["D_moduli"];dl=low[dd[[degree+1]]];sl=low[ival[op["S_leading_modulus"]]];sa=ival/@op["S_absolute"];se=ival/@op["S_exp_remainder"];alg=ival/@op["algebraic_remainder_coefficients"];jump=ival[op["additional_degree5_bound"]];mass=ToExpression[op["mass_squared"]];
 third=alg[[3]]+jump/(1-4 mass/y);av=(Sum[dd[[j+1]]y^(1+j-degree),{j,0,degree-1}]+y^(1-degree)(alg[[1]]/y+alg[[2]]/y^2+third/y^3))/dl;
 bv=(se[[pp+1]]+Sum[sa[[p+1]]/y^(pp-p-1)+se[[p+1]]/y^(pp-p),{p,0,pp-1}])/sl;aa=high[av];bb=high[bv];cc=aa+bb;ll=N[4 qq/(y-1),100];vv=4 cc/((1-(bb+cc)/y)(1-ll));distance=vv(1+vv/y^2);label=N[(y-4 qq Pi-4 Pi-4 cc/(y-bb-cc))/(8 Pi),100];
 emit[base,<|"Y_min"->y,"Abar"->av,"Bbar"->bv,"V"->vv,"scaled_distance"->distance,"R_scaled"->op["R_scaled"],"integer_label_lower"->label,"n_min"->op["family_n_min"],"raw_conditions"->{y-bb-cc,1-ll,1-vv/y,op["R_scaled"]-distance,label-op["family_n_min"],y-vv/y-4 qq}|>];
 If[Length[$MessageList]>0,emit["kernel_messages",<|"count"->Length[$MessageList],"messages"->$MessageList|>];Exit[2]],{key,keys}];
emit["kernel_messages",<|"count"->Length[$MessageList],"messages"->$MessageList|>];emit["coverage",<|"independent_cases"->Length[keys],"global_exterior_complete"->False|>];If[Length[$MessageList]>0,Exit[2]];
