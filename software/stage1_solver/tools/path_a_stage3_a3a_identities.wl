ClearAll["Global`*"];
out=Last[$ScriptCommandLine];If[FileExistsQ[out],Exit[4]];st=OpenWrite[out];
emit[tag_,props_]:=Module[{obj=<||>,line},AssociateTo[obj,{"object"->tag,"value"->props}];line=ExportString[obj,"RawJSON","Compact"->True];WriteString[st,line,"\n"];Print[line]];
str[v_]:=ToString[v,InputForm];
mom={ff,2(1-ff)/u,2(1-6(1-ff)/u)/u};
polys={{{0,0,1/24},{(xi-1/4)^2/2,xi/4-1/16,5/288}},{{0,1/4,-1/6},{0,1/24,-5/72}},{{1/4,-1/2,1/12},{-1/48,1/24,5/144}}};
Do[emit["BV",<|"spin"->{"scalar","Dirac","Maxwell"}[[i]],"FW"->str[Factor[polys[[i,1]].mom]],"FR"->str[Factor[polys[[i,2]].mom]]|>],{i,3}];
Do[heat=Sum[Exp[-t^2(n^2-i^2)ka^2]Erf[i ka t],{i,n}];cnt=n+Sum[Integrate[-2 i ka/(Pi(p^2+i^2 ka^2)),{p,0,Infinity},Assumptions->ka>0],{i,n}];emit["reflectionless",<|"nu"->n,"bound"->Table[n^2-(n-i)^2,{i,0,n-1}],"levinson"->str[cnt],"series"->str[Series[heat,{t,0,3}]]|>],{n,3}];
ld=Log[(y-j)/(y+j)];emit["continuum",<|"heatIntegral"->str[Integrate[Exp[-a p^2]/(p^2+j^2),{p,0,Infinity},Assumptions->a>0&&j>0]],"primitiveCheck"->str[FullSimplify[D[(y^2-j^2)ld-2j y,y]/(2y)-ld]],"linearCutoffCoefficient"->str[2(2-Sqrt[2])Sqrt[Pi]],"curvatureUVPower"->"-1/2","einsteinUVPower"->"-3/2"|>];
emit["window",<|"rescale"->str[Expand[(1-Exp[-2a])^3]-Sum[(-1)^i Binomial[3,i]Exp[-2i a],{i,0,3}]//Simplify]|>];
hh={1,3,-2,0};zz={0,-2,0,0};aa=hh+zz;emit["dimensions",<|"A"->aa,"B_C"->hh,"K"->hh+2zz,"EH_minus_curvature"->aa+zz-(hh+2zz),"s_z"->-zz+zz,"density_dk"->-zz/2+zz/2|>];
(* Integrate the phase-shift logarithm over transverse momentum analytically using its Poisson integral; then use a separate beta quadrature. *)
Do[n=pair[[1]];lam=pair[[2]];Do[parts=Table[NIntegrate[Evaluate[-Sum[(-1)^i Binomial[2,i] Sum[If[j==n&&i==0,Log[-(2+3I)(1+v)/4],Log[n^2-j^2+i lam^2-(2+3I)(1-v^2)/4]]-If[exc,2Log[j+Sqrt[n^2+i lam^2-(2+3I)(1-v^2)/4]],0],{j,n}],{i,0,2}] (polys[[1,ch]]/.xi->0).{1,v^2,v^4}],{v,0,1},WorkingPrecision->65,AccuracyGoal->43,PrecisionGoal->43,Method->{"GlobalAdaptive","SymbolicProcessing"->0}]+(polys[[1,ch]]/.xi->0).Table[HarmonicNumber[2l+1]/(2l+1),{l,0,2}],{ch,2}];emit["complex_PT",<|"nu"->n,"L"->lam,"excess"->exc,"C_B"->Map[{str[Re[#]],str[Im[#]]}&,parts]|>],{exc,{False,True}}],{pair,{{1,1},{2,2},{3,5}}}];
messages=$MessageList;emit["kernel_messages",<|"count"->Length[messages],"messages"->str[messages]|>];Close[st];If[Length[messages]>0,Exit[2]];
