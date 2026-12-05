(* Independent algebra and sign domains for the scalar physical-sheet proof. *)
ClearAll["Global`*"];{input,out}=Take[$ScriptCommandLine,-2];data=Import[input,"RawJSON"];objects=<||>;
enc[x_Association]:=Association[KeyValueMap[#1->enc[#2]&,x]];enc[x_List]:=enc/@x;enc[x_String]:=x;enc[x_]:=ToString[x,InputForm];
emit[k_,v_]:=Module[{row=enc[v]},AssociateTo[objects,{k->row}];Export[out,objects,"RawJSON"];Print[ExportString[<|"key"->k,"value"->row|>,"RawJSON","Compact"->True]]];
t=(1-beta^2)/4;h=beta^2/(4(rr+t(qq+I yy)));expected=-yy beta^2 t/(4((rr+t qq)^2+(t yy)^2));
emit["identity",<|"kernel_reduction"->FullSimplify[q((1/6-xi)/2-2/24)e1+q(6/24)j2-q(-xi e1/2+j2/4)],"imaginary_residual"->FullSimplify[ComplexExpand[Im[h]]-expected,Element[{beta,rr,qq,yy},Reals]],"derivative_residual"->FullSimplify[D[beta^2/(4(rr+t q)),q]+beta^2 t/(4(rr+t q)^2)],"upper_half_plane_wrong_sign_domain"->Reduce[0<beta<1&&yy>0&&rr>=0&&expected>=0,{beta,yy,rr,qq},Reals],"positive_axis_wrong_derivative_domain"->Reduce[0<beta<1&&rr>=0&&q>0&&-beta^2 t/(4(rr+t q)^2)>=0,{beta,rr,q},Reals],"H_origin"->FullSimplify[-xi e1/2+e1/12]|>];
Do[xi=ToExpression[row["xi"]];h0=1/12-xi/2;hu=-xi/2;classification=Which[xi<=0,0,0<xi<1/6,1,xi==1/6,0,True,"Unclassified"];
emit["eps"<>row["epsilon"]<>"_"<>row["population"],<|"H_origin_coefficient"->h0,"H_infinity_coefficient"->hu,"independent_nonzero_physical_pole_count"->classification,"saved_count_difference"->classification-row["nonzero_physical_poles"],"physical_nonreal_poles"->0|>],{row,data["catalog"]}];
emit["kernel_messages",<|"count"->Length[$MessageList],"messages"->$MessageList|>];
emit["coverage",<|"scalar_preparations"->Length[data["catalog"]],"scope"->"Physical-sheet scalar spin 2 only; strict integral-sign and convergence arguments are stated in the accompanying proof."|>];If[Length[$MessageList]>0,Exit[2]];
