ClearAll["Global`*"];out=Last[$ScriptCommandLine];objects=<||>;
enc[x_Association]:=Association[KeyValueMap[#1->enc[#2]&,x]];enc[x_String]:=x;enc[x_]:=ToString[x,InputForm];
emit[key_,value_]:=Module[{row=enc[value]},AssociateTo[objects,{key->row}];Export[out,objects,"RawJSON"];Print[ExportString[<|"key"->key,"value"->row|>,"RawJSON","Compact"->True]]];
rr=2-aa;integrand=Exp[-tt (rr+aa xx+(aa+2)yy+(aa+4)zz)];
integral=Integrate[integrand,{xx,0,1},{yy,0,1-xx},{zz,0,1-xx-yy},Assumptions->aa>0&&tt>0];
weights={1,-(rr-4)(rr-6)/8,(rr-2)(rr-6)/4,-(rr-2)(rr-4)/8};window=weights.Exp[-tt {rr,2,4,6}];rebuilt=aa(aa+2)(aa+4)tt^3 integral;
emit["raw",<|"domain"->"aa=2-r>0, tt>0; physical r in [0,1/4]","integrand"->integrand,"simplex_integral"->integral,"window"->window,"reconstructed_window"->rebuilt,"difference"->FullSimplify[window-rebuilt,aa>0&&tt>0]|>];
messages=$MessageList;emit["kernel_messages",<|"count"->Length[messages],"messages"->messages|>];If[Length[messages]>0,Exit[2]];
