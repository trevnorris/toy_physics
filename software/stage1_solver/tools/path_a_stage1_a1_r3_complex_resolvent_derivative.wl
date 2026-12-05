(* Independent exact complex micro-resolvent derivative identities. *)
ClearAll["Global`*"];out=Last[$ScriptCommandLine];objects=<||>;
enc[x_Association]:=Association[KeyValueMap[#1->enc[#2]&,x]];enc[x_List]:=enc/@x;enc[x_String]:=x;enc[x_]:=ToString[x,InputForm];
emit[k_,v_]:=Module[{row=enc[v]},AssociateTo[objects,{k->row}];Export[out,objects,"RawJSON"];Print[ExportString[<|"key"->k,"value"->row|>,"RawJSON","Compact"->True]]];
v=1+del;aa=ArcTanh[1/Sqrt[v]];hs={4/v-4aa/v^(3/2),4aa/Sqrt[v],4Sqrt[v]aa-4};fs={(2-4del)/v^2+6del aa/v^(5/2),-2/v-2del aa/v^(3/2),2del aa/Sqrt[v]-2};
emit["derivatives",<|"residuals"->Table[FullSimplify[del D[hs[[j]],del]-fs[[j]],del>0],{j,1,3}],"log_derivative_residual"->FullSimplify[D[aa-Log[1+Sqrt[v]]+Log[del]/2,del],del>0],"anchor_ratio_residual"->FullSimplify[(Sqrt[2]+1)/(Sqrt[2]-1)-(1+Sqrt[2])^2]|>];
emit["majorants",<|"small_margins"->{256,80,80}-{16+72Sqrt[2],4+12Sqrt[2],2+6Sqrt[2]},"middle_margins"->{256,80,80}-{210,66,66},"large_margins"->{256,80,80}-{4,2,6},"small_margins_positive"->FullSimplify[And@@Thread[{256,80,80}-{16+72Sqrt[2],4+12Sqrt[2],2+6Sqrt[2]}>0]]|>];
Do[integral=Integrate[(bb^2+xx^2)^(-pp/2),{xx,0,Infinity},Assumptions->bb>0];expected=Sqrt[Pi]Gamma[(pp-1)/2]/(2Gamma[pp/2]bb^(pp-1));cp=Sqrt[Pi]Gamma[(pp-1)/2]/Gamma[pp/2];near=16(1+Log[xx])/xx^2*xx^(2pp)*(2/(2xx Log[xx])^pp+cp/(spacing xx)*(2xx Log[xx])^(1-pp));den=If[pp==3/2,Log[xx],xx];
emit["p"<>ToString[pp,InputForm],<|"integral_residual"->FullSimplify[integral-expected,bb>0],"conditional_normalized_limit"->Limit[(constant+near)/den,xx->Infinity,Assumptions->spacing>0&&constant>0]|>],{pp,{3/2,5/2}}];
emit["coverage",<|"population_exterior_certificate"->False,"new_pole_families"->0|>];
emit["kernel_messages",<|"count"->Length[$MessageList],"messages"->$MessageList|>];If[Length[$MessageList]>0,Exit[2]];
