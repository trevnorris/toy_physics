ClearAll["Global`*"];dst=Last[$ScriptCommandLine];If[FileExistsQ[dst],Exit[4]];st=OpenWrite[dst];
emit[tag_,props_]:=Module[{o=<||>,line},AssociateTo[o,{"object"->tag,"value"->props}];line=ExportString[o,"RawJSON","Compact"->True];WriteString[st,line,"\n"];Print[line]];
source=Import["research/pde_ledger_v3/_measurements/path_a_stage1_a1_data/euclidean_monotonicity.json","RawJSON"];
keys={"Pop-S0_m0_FW","Pop-S0_m0_FR","Pop-Mix2_FW","Pop-Mix2_FR","Pop-PathB_FR","Pop-Mix1_FR"};
emit["heat_decomposition",<|"difference"->Expand[a ns gs+b gx-(b(ns gs+gx)+(a-b)ns gs)],"model_signs"->AssociationThread[keys,(source[#<>"_monotonicity"]["g_signs_zero_positive"][[1]]& /@ keys)]|>];
Do[emit["window_derivative",<|"n"->n,"positive"->ToString[FullSimplify[D[(1-Exp[-r^2 t])^n,r]>0,r>0&&t>0],InputForm]|>],{n,{2,3}}];
emit["Newton_limits",<|"Phi"->Simplify[a(2(2/a)-1/a)/3],"Psi"->Simplify[a(2/a+1/a)/3]|>];
msgs=$MessageList;emit["kernel_messages",<|"count"->Length[msgs],"messages"->ToString[msgs,InputForm]|>];Close[st];If[Length[msgs]>0,Exit[2]];
