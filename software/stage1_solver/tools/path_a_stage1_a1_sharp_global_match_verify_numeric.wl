(* Independent leading fixed points and finite/family geometric joins. *)
ClearAll["Global`*"];{input,catalog,priorpath,out}=Take[$ScriptCommandLine,-4];prior=Import[priorpath,"RawJSON"];data=Import[input,"RawJSON"];cat=Import[catalog,"RawJSON"];objects=<||>;journal=OpenWrite[out<>".raw.jsonl"];
number[t_String]:=If[StringContainsQ[t,"/"],ToExpression[t],Module[{p=StringSplit[ToLowerCase[t],"e"],m,e,d},m=First[p];e=If[Length[p]==2,ToExpression[p[[2]]],0];d=If[StringContainsQ[m,"."],StringLength[Last[StringSplit[m,".",All]]],0];ToExpression[StringReplace[m,"."->""]]10^(e-d)]];
enc[x_Association]:=Association[KeyValueMap[#1->enc[#2]&,x]];enc[x_List]:=enc/@x;enc[x_String]:=x;enc[x_]:=ToString[x,InputForm];
emit[k_,v_]:=Module[{r=enc[v]},AssociateTo[objects,{k->r}];WriteString[journal,ExportString[<|"key"->k,"value"->r|>,"RawJSON","Compact"->True]<>"\n"];Print[ExportString[<|"key"->k,"value"->r|>,"RawJSON","Compact"->True]]];
mid[p_]:=Mean[number/@p];zmid[b_]:=N[mid[b["real"]]+I mid[b["imag"]],180];
emit["scope",<|"source"->input,"method"->"Independent fixed-point iteration at180 digits, direct rectangle-distance bounds and analytic tail inequality; no full-kernel root searches."|>];count=0;
Do[tag=StringDrop[key,-StringLength["_operands"]];op=data[key];q=number[op["q"]];dd=zmid[op["D"]];ee=N[mid[op["E"]],180];lg=zmid[op["log_minus_D_over_E"]];radius=op["finite_circle_radius"];scaled=op["R_scaled"];nt=op["tail_index"];yy=op["family_Y_min"];
 tail=N[8Pi nt-(2Pi Abs[q]+4Pi+1)-scaled/yy-radius,240];
 emit[tag<>"_tail_raw",<|"independent_margin"->N[tail,140],"saved_interval"->op["tail_imaginary_margin"],"lower_margin"->N[tail-N[number[op["tail_imaginary_margin"][[1]]],240],140],"upper_margin"->N[N[number[op["tail_imaginary_margin"][[2]]],240]-tail,140]|>];
 keys=Select[Keys[data],StringStartsQ[#,tag<>"_n"]&&StringEndsQ[#,"_raw"]&];
 Do[If[KeyExistsQ[prior,rk],emit[rk,Append[prior[rk],"reused_from"->priorpath]];count++;Continue[]];row=data[rk];n=row["n"];z=N[8Pi I n+4q Log[8Pi I n]+4lg,180];Do[z=8Pi I n+4q Log[z]+4lg,{80}];bounds=row["leading_rectangle"];dist={Max[0,number[bounds["real"][[1]]]-Re[z],Re[z]-number[bounds["real"][[2]]]],Max[0,number[bounds["imag"][[1]]]-Im[z],Im[z]-number[bounds["imag"][[2]]]]};checks={};
 Do[b=cat["catalog"][[match["catalog_index"]+1]]["root_rectangle"];dx=Max[Abs[number[b["real"][[1]]]-Re[z]],Abs[number[b["real"][[2]]]-Re[z]]];dy=Max[Abs[number[b["imag"][[1]]]-Im[z]],Abs[number[b["imag"][[2]]]-Im[z]]];mar=scaled/Im[z]-Sqrt[dx^2+dy^2];AppendTo[checks,<|"catalog_index"->match["catalog_index"],"independent_containment_margin"->mar,"saved_containment_interval"->match["containment_margin"]|>],{match,row["matches"]}];
 emit[rk,<|"n"->n,"independent_leading_root"->z,"fixed_point_equation_residual"->z-4q Log[z]-4lg-8Pi I n,"distance_outside_saved_leading_box"->dist,"matches"->checks|>];count++;If[Mod[count,50]==0,Export[out,objects,"RawJSON"]];
 If[Length[$MessageList]>0,emit["kernel_messages",<|"count"->Length[$MessageList],"messages"->$MessageList|>];Export[out,objects,"RawJSON"];Close[journal];Exit[2]],{rk,keys}],
 {key,Select[Keys[data],StringEndsQ[#,"_operands"]&]}];
emit["kernel_messages",<|"count"->Length[$MessageList],"messages"->$MessageList|>];emit["coverage",<|"independent_fixed_points"->count,"full_kernel_root_searches"->0|>];Export[out,objects,"RawJSON"];Close[journal];If[Length[$MessageList]>0,Exit[2]];
