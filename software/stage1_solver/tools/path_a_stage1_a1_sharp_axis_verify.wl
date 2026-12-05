(* Independent calculus identities behind the sharp-axis exhaustion bound. *)
ClearAll["Global`*"];out=Last[$ScriptCommandLine];objects=<||>;
enc[x_Association]:=Association[KeyValueMap[#1->enc[#2]&,x]];enc[x_List]:=enc/@x;enc[x_String]:=x;enc[x_]:=ToString[x,InputForm];
emit[key_,value_]:=Module[{row=enc[value]},AssociateTo[objects,{key->row}];Export[out,objects,"RawJSON"];Print[ExportString[<|"key"->key,"value"->row|>,"RawJSON","Compact"->True]]];
ratio=Exp[m^2 u(1/q1-1/q2)];derivative=FullSimplify[D[Log[ratio],u],Assumptions->{u>0,m>=0,q2>q1>0}];emit["weight_ratio",<|"derivative"->derivative,"difference"->FullSimplify[derivative-m^2(q2-q1)/(q1 q2)],"negative_derivative_counterexamples"->Reduce[m^2(q2-q1)/(q1 q2)<0&&m>=0&&q2>q1>0,{m,q1,q2},Reals]|>];
(* An arbitrary antiderivative J of g/u^3 represents the tail as J(infinity)-J(q). *)
tailprime=D[jInfinity-j[q],q]/.Derivative[1][j][q]->g[q]/q^3;emit["massless_tail",<|"derivative"->tailprime,"difference"->Simplify[tailprime+g[q]/q^3],"boundary"->"The original integrands grow at most linearly at infinity, so the tail integral tends to zero. Rolle's theorem and the independently counted g zeros bound the kernel zeros."|>];
messages=$MessageList;emit["kernel_messages",<|"count"->Length[messages],"messages"->messages|>];If[Length[messages]>0,Exit[2]];
