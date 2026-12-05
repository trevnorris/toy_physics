ClearAll["Global`*"];dst=Last[$ScriptCommandLine];If[FileExistsQ[dst],Exit[4]];st=OpenWrite[dst];
emit[n_,val_]:=Module[{line=ExportString[<|"object"->n,"value"->val|>,"RawJSON","Compact"->True]},WriteString[st,line,"\n"];Print[line]];str[v_]:=ToString[Factor[v],InputForm];
rad=Sqrt[1+2Sqrt[rr]t];dust=(3Sqrt[mm]t/2)^(2/3);lower=mm Sin[3Sqrt[dd]t/2]^2/dd;
kernel[p_,dd_]:=Sqrt[Pi] Gamma[p+1/2]/(Gamma[p+1] dd^(p+1/2));
(* u=sqrt(d) tan(theta) reduces the integral to its Euler beta form. *)
emit["barrier",<|"radiation"->FullSimplify[rad D[rad,t]-Sqrt[rr],rr>0&&t>0],"dust"->FullSimplify[Sqrt[dust]D[dust,t]-Sqrt[mm],mm>0&&t>0],
 "betaIntegral"->FullSimplify[FunctionExpand[Beta[1/2,p+1/2]]/dd^(p+1/2)-kernel[p,dd],p>0&&dd>0],
 "dustLower"->FullSimplify[D[lower,t]^2-9lower(mm-dd lower),mm>0&&dd>0],
 "HlowerEnthalpy"->str[4rr+3mm+n pp-3(rr+mm+pp)],"HupperEnthalpy"->str[4(rr+mm+pp)-(4rr+3mm+n pp)],
 "comparisonMoments"->Table[Integrate[(1+t^pow)Exp[-t],{t,0,Infinity}],{pow,{2,3}}]|>];
certs=ImportString[#,"RawJSON"]& /@ Import["research/pde_ledger_v3/_measurements/path_a_stage3_a3b_data/path_a_stage3_a3b_signs.jsonl","Lines"];
realToken[s_]:=ToExpression[StringReplace[s,"e"->"*^"]];
Do[rr=10^24;mm=10^20;d=1/2;ref=If[n==4,rr,mm];rf=rr If[n==4,1+ff,1];mf=mm If[n==3,1+ff,1];
 flag=Which[ff==0,False,eta>=10000,
  N[d/ref 2^(n-1)(3(1+2Sqrt[rf]/eta)^(n/2)+7(3Sqrt[mf]/(2eta))^(2n/3))-ff,40]<0,
 eta<1,small=d Exp[-4eta];up=2d eta/(3ref)((20rf)^(n/4)kernel[n/4,small]+(20mf/19)^(n/3)kernel[n/3,small]);
 lo=d eta Exp[-4eta]/(2ref)mm^(n/3)(kernel[n/3,d]-2/((1+2n/3)10^(1+2n/3)));
 Which[N[up-ff,40]<0,True,N[lo-ff,40]>0,False,True,"unresolved"],
 n==4,If[N[d(1-13/20)Exp[-1](mm/d Sin[3Sqrt[d](13/20)/2]^2)^(4/3)/rr-ff,40]>0,False,"unresolved"],
 True,witness=SelectFirst[certs,#["n"]==3&&#["eta"]==1&&Abs[#["f"]-ff]<10^-10&];
 tok=StringCases[witness["loss_lower"],RegularExpression["[0-9]+(?:\\.[0-9]+)?(?:e[+-]?[0-9]+)?"]];
 If[realToken[tok[[1]]]-realToken[tok[[2]]]>ff,False,"unresolved"]];
 emit["fixed_sign",<|"n"->n,"eta"->str[eta],"f"->str[ff],"nonnegative"->flag|>],
 {n,{3,4}},{eta,{1/10000,1,10000,10^8}},{ff,{0,1/100,1/20,1/10,1/2,5}}];
Do[bb=cc+kap Sqrt[3];quad=1+kap^2/2;ki=bb+6quad xx;star=If[bb<0&&ki>0,-bb/(2quad),0];
 emit["shift_limit",<|"c1"->cc,"kappa"->str[kap],"Xi"->str[xx],"delta"->str[del],"attractor"->ToString[N[star,40],InputForm],
 "energy"->ToString[N[FullSimplify[del+bb star+3quad star^2],40],InputForm],"gradientSign"->Sign[bb+2quad xx],"kineticSign"->Sign[ki]|>],
 {cc,{0,1}},{kap,{-1,-1/10,1/10,1}},{xx,{0,1/100,1}},{del,{0,-1/2,1/10,1,10}}];
msgs=$MessageList;emit["kernel_messages",<|"count"->Length[msgs],"messages"->ToString[msgs,InputForm]|>];Close[st];If[Length[msgs]>0,Exit[2]];
