ClearAll["Global`*"];dst=Last[$ScriptCommandLine];If[FileExistsQ[dst],Exit[4]];st=OpenWrite[dst];
emit[tag_,props_]:=Module[{v=<||>,line},AssociateTo[v,{"object"->tag,"value"->props}];line=ExportString[v,"RawJSON","Compact"->True];WriteString[st,line,"\n"];Print[line]];
dec[v_]:=ToString[N[v,43],InputForm];pair[v_]:={dec[Re[v]],dec[Im[v]]};
pw={{0,0,1/24},{0,1/4,-1/6},{1/4,-1/2,1/12}};pr={{1/32,-1/16,5/288},{0,1/24,-5/72},{-1/48,1/24,5/144}};aa={1/6,1/3,-2/3};
(* Pass log(-z) explicitly, selecting the upper lip for positive timelike input. *)
jm[0,z_,lg_]:=Table[(lg-2Sum[1/(2i+1),{i,0,l}])/(2l+1),{l,0,2}];
jm[d_,z_,lg_]:=Module[{b=Sqrt[1-4d/z],lr},lr=lg-Log[d]+2Log[(1+b)/2];Table[(Log[d]+b^(2l+1)lr-2Sum[b^(2i)/(2(l-i)+1),{i,0,l}])/(2l+1),{l,0,2}]];
kern[pop_,n_,rr_,zz_,bank_]:=Module[{z=N[zz,150],lg,ein=0,cs={0,0},d,w,js},lg=If[bank,Log[z]-I Pi,Log[-z]];Do[d=j If[i==1,1,rr^2];w=pop[[i]] (-1)^j Binomial[n,j];If[d!=0,ein+=w aa[[i]] d Log[N[d,150]]];js=jm[d,z,lg];cs-=w {pw[[i]].js,pr[[i]].js},{i,3},{j,0,n}];{ein/2+z cs[[1]],-ein+6z cs[[2]]}];
(* Stehfest inversion samples the Laplace transform exclusively on the positive real axis. *)
steh[n_,j_]:=steh[n,j]=(-1)^(j+n/2)Sum[k^(n/2)(2k)!/((n/2-k)! k! (k-1)! (j-k)! (2k-j)!),{k,Ceiling[j/2],Min[j,n/2]}];
Do[lab=entry[[1]];pop=entry[[2]];emit["mixed_spot",<|"population"->lab,"n"->3,"r"->"1/20","H"->(pair /@ kern[pop,3,1/20,2+3I,False])|>];
Do[hs=kern[pop,win,1/20,2,True];emit["spectral_spot",<|"population"->lab,"n"->win,"s"->2,"density"->(dec /@ (Im[#]/(2Pi Abs[#]^2)& /@ hs))|>];
Do[obs=Table[Total[Table[lp=N[j Log[2],150];zz=-lp^2-1/100;steh[ord,j]/(zz kern[pop,win,1/20,zz,False][[ch]]),{j,ord}]] Log[2],{ch,2}];emit["retarded_spot",<|"population"->lab,"n"->win,"k"->"1/10","t"->1,"order"->ord,"value"->(dec /@ obs)|>],{ord,{32,48}}],{win,{2,3}}],{entry,{{"PathB",{5,0,1}},{"Mix1",{4,1,1}},{"Mix2",{10,1,1}}}}];
(* Finite, endpoint-regular double-exponential quadrature above the continuum threshold. *)
Do[nn=ex[[1]];ll=ex[[2]];zc=40+8 I;
fn[vv_]:=Sum[-(-1)^a Binomial[2,a] Sum[If[j==nn&&a==0,Log[-zc(1+vv)/4],Log[nn^2-j^2+a ll^2-zc(1-vv^2)/4]]-2Log[j+Sqrt[nn^2+a ll^2-zc(1-vv^2)/4]],{j,nn}],{a,0,2}];
Do[mm=Total[Table[xx=N[b/dd,85];yy=Pi Sinh[xx]/2;vv=(1+Tanh[yy])/2;wt=Pi Cosh[xx]/(4 Cosh[yy]^2 dd);wt fn[vv] {1,vv^2,vv^4},{b,-4dd,4dd}]]+Table[HarmonicNumber[2i+1]/(2i+1),{i,0,2}];emit["excess_above_threshold",<|"nu"->nn,"L"->ll,"z"->{"40","8"},"inverseStep"->dd,"C_B"->(pair /@ {pw[[1]].mm,pr[[1]].mm})|>],{dd,{64,128}}],{ex,{{1,1},{2,2},{3,5}}}];
messages=$MessageList;emit["kernel_messages",<|"count"->Length[messages],"messages"->ToString[messages,InputForm]|>];Close[st];If[Length[messages]>0,Exit[2]];
