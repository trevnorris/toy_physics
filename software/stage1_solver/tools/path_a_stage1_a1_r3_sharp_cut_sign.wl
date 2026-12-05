(* Independent primitive integration after the authorized KK multiplicities. *)
ClearAll["Global`*"];out=Last[$ScriptCommandLine];objects=<||>;
enc[x_Association]:=Association[KeyValueMap[#1->enc[#2]&,x]];enc[x_List]:=enc/@x;enc[x_String]:=x;enc[x_]:=ToString[x,InputForm];emit[k_,v_]:=Module[{r=enc[v]},AssociateTo[objects,{k->r}];Export[out,objects,"RawJSON"];Print[ExportString[<|"key"->k,"value"->r|>,"RawJSON","Compact"->True]]];
polys=<|"scalar"->{b^4/24,(xi-1/4)^2/2+(xi/4-1/16)b^2+5b^4/288},"Dirac"->{b^2/4-b^4/6,b^2/24-5b^4/72},"Maxwell"->{1/4-b^2/2+b^4/12,-1/48+b^2/24+5b^4/144}|>;primitives=Map[Integrate[#,{b,0,b}]&,polys,{2}];
Do[Do[p=polys[spin][[ch]];tt=primitives[spin][[ch]];emit[spin<>If[ch==1,"_FW","_FR"],<|"primitive"->Factor[tt],"derivative_residual"->Simplify[D[tt,b]-p],"massless_value"->Factor[tt/.b->1]|>],{ch,1,2}],{spin,Keys[polys]}];
proca=Factor/@(primitives["Maxwell"]+(primitives["scalar"]/.xi->0));
Do[px=Cancel[proca[[ch]]/b]/.{b^4->x^2,b^2->x};degree=Exponent[px,x];bern=Table[Sum[Coefficient[px,x,k]Binomial[j,k]/Binomial[degree,k],{k,0,j}],{j,0,degree}];emit["Proca"<>If[ch==1,"_FW","_FR"],<|"primitive"->proca[[ch]],"Bernstein_coefficients"->bern,"strictly_positive"->And@@Thread[bern>0]|>],{ch,1,2}];
emit["identities",<|"scalar_FR_square_residual"->Factor[primitives["scalar"][[2]]-b(b^2+12xi-3)^2/288],"Dirac_FR_factor_residual"->Factor[primitives["Dirac"][[2]]-b^3(1-b^2)/72],"Proca_FR_positive_square_residual"->Factor[proca[[2]]-b(3(b^2-1/3)^2+8/3)/288],"Maxwell_FR_massless_cut"->Factor[primitives["Maxwell"][[2]]/.b->1]|>];
emit["kernel_messages",<|"count"->Length[$MessageList],"messages"->$MessageList|>];If[Length[$MessageList]>0,Exit[2]];
