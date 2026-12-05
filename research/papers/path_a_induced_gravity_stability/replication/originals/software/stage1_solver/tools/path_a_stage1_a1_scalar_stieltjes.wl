ClearAll["Global`*"];out=Last[$ScriptCommandLine];objects=<||>;
enc[x_Association]:=Association[KeyValueMap[#1->enc[#2]&,x]];enc[x_List]:=enc/@x;enc[x_String]:=x;enc[x_]:=ToString[x,InputForm];
emit[key_,value_]:=Module[{row=enc[value]},AssociateTo[objects,{key->row}];Export[out,objects,"RawJSON"];Print[ExportString[<|"key"->key,"value"->row|>,"RawJSON","Compact"->True]]];
fw=(6 f+u-6)/(12 u^2);emit["proper_time_integrand",<|"BV_FW"->fw,"minimal"->Simplify[u/12-u^2 fw],"general_xi"->Simplify[u/12-u^2 fw-xi u/2]|>];
transform=Integrate[v^2 Exp[-s v]/2,{v,0,1},Assumptions->s>0]+Integrate[(1-(2-v)^2/2)Exp[-s v],{v,1,2},Assumptions->s>0]+Integrate[Exp[-s v],{v,2,Infinity},Assumptions->s>0];emit["positive_density",<|"Laplace"->FullSimplify[transform,s>0],"difference"->FullSimplify[transform-(1-Exp[-s])^2/s^3,s>0]|>];
value=Integrate[Exp[-a s](1-Exp[-t q s]),{s,0,Infinity},Assumptions->a>0&&t>0&&q>0];emit["Stieltjes",<|"integral"->value,"difference"->FullSimplify[value/q-1/(a(q+a/t)),a>0&&t>0&&q>0],"imaginary"->ComplexExpand[Im[1/(x+I y+b)]],"axis_derivative"->D[1/(q+a/t),q]|>];
messages=$MessageList;emit["kernel_messages",<|"count"->Length[messages],"messages"->messages|>];If[Length[messages]>0,Exit[2]];
