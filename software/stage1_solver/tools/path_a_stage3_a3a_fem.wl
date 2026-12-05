ClearAll["Global`*"];dst=Last[$ScriptCommandLine];If[FileExistsQ[dst],Exit[4]];stream=OpenWrite[dst];
emit[tag_,data_]:=Module[{obj=<||>,ln},AssociateTo[obj,{"object"->tag,"value"->data}];ln=ExportString[obj,"RawJSON","Compact"->True];WriteString[stream,ln,"\n"];Print[ln]];
raw=Import["research/pde_ledger_v3/_measurements/path_a_stage1_a1_data/r3_spectrum.json","Text"];tail=Last[StringSplit[raw,"\"eps_0.1_FEM_1024\"",2]];block=First[StringSplit[Last[StringSplit[tail,"\"lambda_over_kappa2\": [",2]],"]",2]];
parts=StringSplit[StringTrim[StringSplit[block,","][[2]]],"."];lev=FromDigits[parts[[1]]]+FromDigits[parts[[2]]]/10^StringLength[parts[[2]]];
(* Spectral primitives via the integrated beta moments, using the physical log bank. *)
p={1/32,-1/16,5/288};
js[0,z_]:=Table[(Log[-z]-2Sum[1/(2i+1),{i,0,l}])/(2l+1),{l,0,2}];
js[d_,z_]:=Module[{b=Sqrt[1-4d/z],v},v=Log[-z/d]+2Log[(1+b)/2];Table[(Log[d]+b^(2l+1)v-2Sum[b^(2i)/(2(l-i)+1),{i,0,l}])/(2l+1),{l,0,2}]];
xlog[d_]:=If[d==0,0,d Log[d]];eh=Sum[(-1)^j Binomial[2,j](xlog[j]+xlog[j+lev])/6,{j,0,2}];
hh[z_]:=-eh-6z Sum[(-1)^j Binomial[2,j]p.(js[j,z]+js[j+lev,z]),{j,0,2}];
z0=N[851/100+84I/100,110];delta=10^-28;Do[z0=z0-2delta hh[z0]/(hh[z0+delta]-hh[z0-delta]),{4}];
dec[x_]:=ToString[N[x,42],InputForm];emit["finite_FEM_root",<|"N"->2,"eps"->"0.1","xi"->0,"n"->2,"channel"->"spin0","lambda1"->ToString[lev,InputForm],"z"->{dec[Re[z0]],dec[Im[z0]]},"residual"->dec[Abs[hh[z0]]]|>];
msgs=$MessageList;emit["kernel_messages",<|"count"->Length[msgs],"messages"->ToString[msgs,InputForm]|>];Close[stream];If[Length[msgs]>0,Exit[2]];
