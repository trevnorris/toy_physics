(* Independent spectral spacing and complex transfer arithmetic. *)
ClearAll["Global`*"];{input,priorPath,out}=Take[$ScriptCommandLine,-3];data=Import[input,"RawJSON"];prior=Import[priorPath,"RawJSON"];objects=<||>;
enc[x_Association]:=Association[KeyValueMap[#1->enc[#2]&,x]];enc[x_List]:=enc/@x;enc[x_String]:=x;enc[x_]:=ToString[x,InputForm];
emit[k_,v_]:=Module[{row=enc[v]},AssociateTo[objects,{k->row}];Export[out,objects,"RawJSON"];Print[ExportString[<|"key"->k,"value"->row|>,"RawJSON","Compact"->True]]];
number[t_String]:=If[StringContainsQ[t,"/"],ToExpression[t],Module[{p=StringSplit[ToLowerCase[t],"e"],m,e,d},m=First[p];e=If[Length[p]==2,ToExpression[p[[2]]],0];d=If[StringContainsQ[m,"."],StringLength[Last[StringSplit[m,".",All]]],0];ToExpression[StringReplace[m,"."->""]]10^(e-d)]];
padded[pair_]:=Module[{v=number/@pair,p},p=(1+Max[Abs[v]])/10^84;Interval[{v[[1]]-p,v[[2]]+p}]];
upper[x_]:=If[Head[x]===Interval,Max[x[[1]]],x];
Do[
 row=data[key];tag=StringDrop[key,-StringLength["_spacing_certificate"]];eps=number[row["epsilon"]];nn=row["N0"];
 length=N[2ArcSinh[Sqrt[(1+eps)/eps]],180];aa=(Pi/length)^2;alpha=eps/(1+eps);cc=4alpha length;bet=4cc/length;k2=aa(nn/(nn-1))^2+8alpha/nn+2/nn^2;d0=2+2cc/length+bet Log[Sqrt[k2]length nn/2];
 margins={aa nn/4-d0,aa nn/4-2,d0-bet,aa nn^2/2-2};distance=N[(3/14)padded[prior[tag<>"_m0_operands"]["Cdelta"]],150];
 emit[tag<>"_spacing_raw",<|"N0"->nn,"independent_margins"->margins,"actual_log_distance"->distance,"U_threshold"->row["U_threshold"],"threshold_margins"->{row["U_threshold"]-40aa nn^2,row["U_threshold"]-32(aa nn^2+d0+9/4),row["U_threshold"]-72}|>];
 Do[
  xx=N[xint,180];eta=Log[xx]/(2length);uu=xx^2+eta^2;bb=2xx eta;dmax=d0+bet Log[Sqrt[2uu/aa]/nn];spacing=4Sqrt[aa uu/40];ts=<||>;
  Do[cp=2(1+1/(pp-1));near=16dmax/uu*uu^pp*(2/bb^pp+cp/spacing*bb^(1-pp));tot=(4/3)^pp distance+near;AssociateTo[ts,{ToString[pp,InputForm]->tot}];saved=data[tag<>"_X"<>ToString[xint]<>"_p"<>ToString[pp,InputForm]]["far_plus_near_bound"];
   emit[tag<>"_X"<>ToString[xint]<>"_p"<>ToString[pp,InputForm],<|"independent_near"->near,"independent_total"->tot,"Python_upper_margin"->number[Last[saved]]-upper[tot]|>],{pp,{3/2,5/2}}];
  popkeys=Select[Keys[data],StringStartsQ[#,tag<>"_Pop-"]&&StringEndsQ[#,"_X"<>ToString[xint]]&];
  Do[pr=data[pk];pol=number/@pr["positive_polynomial"];sc=If[StringContainsQ[pk,"_FW_"],1,6];err=sc(512Abs[pol[[1]]]ts["5/2"]+(160Abs[pol[[2]]]+480Abs[pol[[3]]])ts["3/2"]);
   emit[pk,<|"independent_full_nonlocal_error"->err,"Python_upper_margin"->number[Last[pr["full_nonlocal_spectral_error_bound"]]]-upper[err],"retained_local_coefficient"->pr["actual_local_q_coefficient"]|>],{pk,popkeys}],
 {xint,{10^3,10^4,10^6,10^8,10^12,10^24}}],
 {key,Select[Keys[data],StringEndsQ[#,"_spacing_certificate"]&]}];
emit["kernel_messages",<|"count"->Length[$MessageList],"messages"->$MessageList|>];
emit["coverage",<|"pole_certificates"->0,"free_theta_asymptotics_complete"->False|>];If[Length[$MessageList]>0,Exit[2]];
