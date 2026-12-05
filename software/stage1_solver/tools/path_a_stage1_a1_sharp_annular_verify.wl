(* Full E1 beta integrals at the 24 new comparison centers; no root search. *)
ClearAll["Global`*"];{input,out}=Take[$ScriptCommandLine,-2];data=Import[input,"RawJSON"];objects=<||>;
enc[x_Association]:=Association[KeyValueMap[#1->enc[#2]&,x]];enc[x_List]:=enc/@x;enc[x_String]:=x;enc[x_]:=ToString[x,InputForm];
emit[k_,v_]:=Module[{row=enc[v]},AssociateTo[objects,{k->row}];Export[out,objects,"RawJSON"];Print[ExportString[<|"key"->k,"value"->row|>,"RawJSON","Compact"->True]]];
number[t_String]:=If[StringContainsQ[t,"/"],ToExpression[t],Module[{p=StringSplit[ToLowerCase[t],"e"],m,e,d},m=First[p];e=If[Length[p]==2,ToExpression[p[[2]]],0];d=If[StringContainsQ[m,"."],StringLength[Last[StringSplit[m,".",All]]],0];ToExpression[StringReplace[m,"."->""]]10^(e-d)]];
ein[x_?NumericQ]:=If[x==0,0,If[Abs[x]<1/4,Sum[(-1)^(j+1)x^j/(j j!),{j,1,120}],ExpIntegralE[1,x]+EulerGamma+Log[x]]];
outside[value_,rect_]:=MapThread[Max[0,number[First[#2]]-#1,#1-number[Last[#2]]]&,{{Re[value],Im[value]},{rect["real"],rect["imag"]}}];
index=0;
Do[
 index++;z=N[number[row["comparison_center"]["real"]]+I number[row["comparison_center"]["imag"]],200];r=N[1/10000,200];sheet=row["signed_sheet"];scale=If[row["channel"]=="FW",1,6];pol=If[scale==1,{0,0,1/24},{1/32,-1/16,5/288}];a1=1/6;beta=Sqrt[1-4r/z];certificate=data[row["certificate_key"]];
 emit["case"<>ToString[index]<>"_input",<|"z"->z,"mass_squared"->r,"beta_polynomial"->pol,"signed_sheet"->sheet,"channel"->row["channel"]|>];
 logs=Table[(Log[r]+beta^(2l+1)(Log[-z/r]+2Log[(1+beta)/2])-2Sum[beta^(2j)/(2(l-j)+1),{j,0,l}])/(2l+1),{l,0,2}];polynomial[x_?NumericQ]:=pol.{1,x^2,x^4};
 integral=NIntegrate[polynomial[b]ein[r-z(1-b^2)/4],{b,0,1/4,1/2,3/4,9/10,99/100,999/1000,1},WorkingPrecision->130,AccuracyGoal->80,PrecisionGoal->80,Method->{"GlobalAdaptive","SymbolicProcessing"->0},MaxRecursion->35];
 curvature=-EulerGamma Sum[pol[[l+1]]/(2l+1),{l,0,2}]-pol.logs+integral+sheet 2Pi I Sum[pol[[l+1]]beta^(2l+1)/(2l+1),{l,0,2}];
 derivative=NIntegrate[polynomial[b](1-b^2)Exp[-r+z(1-b^2)/4]/(4(r-z(1-b^2)/4)),{b,0,1/4,1/2,3/4,9/10,99/100,999/1000,1},WorkingPrecision->130,AccuracyGoal->80,PrecisionGoal->80,Method->{"GlobalAdaptive","SymbolicProcessing"->0},MaxRecursion->35]+sheet 4Pi I r/z^2 Sum[pol[[l+1]]beta^(2l-1),{l,0,2}];
 i1=Exp[-r]-r ExpIntegralE[1,r];linear=If[scale==1,a1/2,-a1]i1;value=linear z+scale z^2 curvature;prime=linear+scale(2z curvature+z^2 derivative);res=1/prime;rad=number[certificate["radius"]];
 emit["case"<>ToString[index]<>"_raw",<|"full_kernel"->value,"full_derivative"->prime,"inverse_derivative_at_comparison_center"->res,"Newton_displacement"->-value/prime,"saved_disk_radius"->rad,"disk_radius_minus_displacement"->rad-Abs[value/prime],"derivative_distance_outside_saved_box"->outside[prime,certificate["full_derivative_rectangle"]],"inverse_derivative_distance_outside_saved_residue_box"->outside[res,row["residue_rectangle"]],"role"->"Independent point check against a full-kernel Rouche enclosure; no Newton solve or replacement of its certified disk."|>];
 If[Length[$MessageList]>0,emit["kernel_messages",<|"count"->Length[$MessageList],"messages"->$MessageList|>];Exit[2]],
 {row,data["catalog"]}];
emit["kernel_messages",<|"count"->Length[$MessageList],"messages"->$MessageList|>];emit["coverage",<|"new_centers"->index,"root_searches_replayed"->0|>];If[Length[$MessageList]>0,Exit[2]];
