(* Independent local-Log phases for the new sharp outer contours. *)
ClearAll["Global`*"];{input,out}=Take[$ScriptCommandLine,-2];data=Import[input,"RawJSON"];objects=<||>;
enc[x_Association]:=Association[KeyValueMap[#1->enc[#2]&,x]];enc[x_List]:=enc/@x;enc[x_String]:=x;enc[x_]:=ToString[x,InputForm];
emit[k_,v_]:=Module[{row=enc[v]},AssociateTo[objects,{k->row}];Export[out,objects,"RawJSON"];Print[ExportString[<|"key"->k,"value"->row|>,"RawJSON","Compact"->True]]];
number[t_String]:=Module[{p=StringSplit[ToLowerCase[t],"e"],m,e,d},m=First[p];e=If[Length[p]==2,ToExpression[p[[2]]],0];d=If[StringContainsQ[m,"."],StringLength[Last[StringSplit[m,".",All]]],0];ToExpression[StringReplace[m,"."->""]] 10^(e-d)];
mid[p_List]:=Mean[number/@p];half[p_List]:=(number[p[[2]]]-number[p[[1]]])/2;
keys=Select[Keys[data],StringEndsQ[#,"_raw_winding"]&];angle=N[ArcTan[10],160];
emit["scope",<|"source"->input,"role"->"Independent high-precision local Log evaluation of each certified comparison arc. The original outward homotopy bounds remain the proof that these phases enclose the full kernel winding.","precision"->160|>];
Do[tag=StringDrop[key,-StringLength["_raw_winding"]];op=data[tag<>"_input_majorants"];row=data[key];radius=op["radius"];degree=op["d"];exponent=ToExpression[op["e"]];dd=N[mid[op["D"]["real"]]+I mid[op["D"]["imag"]],160];ee=N[mid[op["E"]],160];phase=N[2(radius Sin[angle]/4+exponent angle)+2degree angle,160];
 leading[theta_]:=Module[{z=radius Exp[I theta]},dd z^degree+ee Exp[z/4]z^exponent];
 Do[start=If[arc==0,angle,Pi+angle];end=If[arc==0,Pi-angle,2Pi-angle];segments=Select[Keys[data],StringStartsQ[#,tag<>"_arc"<>ToString[arc]<>"_segment"]&];sum=0;
  Do[s=data[seg];left=ToExpression[s["left_parameter"]];right=ToExpression[s["right_parameter"]];change=Arg[leading[start+right(end-start)]/leading[start+left(end-start)]];sum+=change;emit[seg,<|"phase"->change,"saved_phase_interval"->s["phase_increment"],"difference_from_saved_midpoint"->change-N[mid[s["phase_increment"]],160]|>],{seg,segments}];phase+=sum;emit[tag<>"_arc"<>ToString[arc]<>"_sum",<|"phase"->sum,"segments"->Length[segments]|>],{arc,{0,1}}];
 reference=phase-2Pi;old=mid[row["old_outer_H_phase"]];bridge=mid[row["bank_extension_phase"]];error=number[row["endpoint_phase_error"][[2]]]+half[row["old_outer_H_phase"]]+half[row["bank_extension_phase"]];center=N[(reference-old+bridge)/(2Pi),120];radiusError=N[error/(2Pi)+10^-90,120];saved=data[tag<>"_assessment"];
 emit[tag<>"_operands",<|"reference_outer_H_phase"->reference,"annular_center"->center,"annular_half_width"->radiusError,"annular_interval"->{center-radiusError,center+radiusError},"saved_interval"->row["additional_zero_count_interval"],"saved_integer"->saved["unique_annular_integer"]|>];
 lo=Ceiling[center-radiusError];hi=Floor[center+radiusError];emit[tag<>"_comparison",<|"unique_integer"->If[lo==hi,lo,Null],"matches_saved_count"->(lo==hi&&lo==saved["unique_annular_integer"]),"new_coordinates_complete"->False|>];
 If[Length[$MessageList]>0,emit["kernel_messages",<|"count"->Length[$MessageList],"messages"->$MessageList|>];Exit[2]],{key,keys}];
emit["kernel_messages",<|"count"->Length[$MessageList],"messages"->$MessageList|>];emit["coverage",<|"contours"->Length[keys],"complete_root_catalog"->False|>];If[Length[$MessageList]>0,Exit[2]];
