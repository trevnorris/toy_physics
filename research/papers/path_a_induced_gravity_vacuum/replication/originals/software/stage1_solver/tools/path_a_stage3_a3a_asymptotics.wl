ClearAll["Global`*"];dst=Last[$ScriptCommandLine];If[FileExistsQ[dst],Exit[4]];st=OpenWrite[dst];
emit[tag_,v_]:=Module[{obj=<||>,ln},AssociateTo[obj,{"object"->tag,"value"->v}];ln=ExportString[obj,"RawJSON","Compact"->True];WriteString[st,ln,"\n"];Print[ln]];
cont=-2j ka/Pi Exp[-a nu^2 ka^2] Integrate[Exp[-a w^2]/(w^2+j^2 ka^2),{w,0,Infinity},Assumptions->a>0&&ka>0&&j>0];
bound=Exp[-a(nu^2-j^2)ka^2];emit["heat_trace",<|"continuum"->ToString[cont,InputForm],"residual"->ToString[FullSimplify[bound+cont-bound Erf[j ka Sqrt[a]],a>0&&j>0&&ka>0],InputForm]|>];
moment=4Integrate[(Exp[-a]-Exp[-2a])/Sqrt[a],{a,0,Infinity}];emit["UV",<|"integral"->ToString[moment,InputForm],"A_over_h_a1_leading"->ToString[FullSimplify[nu(nu+1)ka lam moment/Sqrt[Pi]],InputForm],"curvaturePower"->"-1/2","EinsteinPower"->"-3/2"|>];
messages=$MessageList;emit["kernel_messages",<|"count"->Length[messages],"messages"->ToString[messages,InputForm]|>];Close[st];If[Length[messages]>0,Exit[2]];
