(* Independent finite Mellin-integral reduction for the five-dimensional tower. *)
ClearAll["Global`*"];out=Last[$ScriptCommandLine];objects=<||>;
enc[x_Association]:=Association[KeyValueMap[#1->enc[#2]&,x]];enc[x_List]:=enc/@x;enc[x_String]:=x;enc[x_]:=ToString[x,InputForm];
emit[key_,value_]:=Module[{row=enc[value]},AssociateTo[objects,{key->row}];Export[out,objects,"RawJSON"];Print[ExportString[<|"key"->key,"value"->row|>,"RawJSON","Compact"->True]]];
fw=<|"scalar"->(6 f+u-6)/(12 u^2),"Dirac"->-(3 f u+12 f-u-12)/(6 u^2),"Maxwell"->(3 f u^2+12 f u+12 f-10 u-12)/(12 u^2)|>;
fr=<|"scalar"->(144 f u^2 xi^2-72 f u^2 xi+9 f u^2-144 f u xi+36 f u+60 f+144 u xi-26 u-60)/(288 u^2),"Dirac"->-(3 f u+30 f+2 u-30)/(36 u^2),"Maxwell"->-(3 f u^2+12 f u-60 f-22 u+60)/(144 u^2)|>;
aa=<|"scalar"->1/6-xi,"Dirac"->1/3,"Maxwell"->-2/3|>;
jj=Sqrt[Pi] Integrate[1/Sqrt[a(1-a)],{a,0,1}];ii=-2 Sqrt[Pi] Integrate[Sqrt[a(1-a)],{a,0,1}];emit["finite_integrals",<|"J"->jj,"I"->ii|>];
derive[g_]:=Module[{pol,a0,a1,a2,bb,ell,rewrite,mellin},pol=Coefficient[g,f];{a0,a1,a2}=Table[Coefficient[pol,u,j],{j,0,2}];bb=g/.f->0;ell=Factor[2 a2+Coefficient[bb,u,1]];rewrite=-4 a2 u^2 fp+(a1-2 a2)u f+a0(f-1);mellin=Factor[2 a2 jj+(a1-2 a2)jj+a0 ii];<|"g"->g,"linear_u_coefficient"->ell,"constant_reconstruction_residual"->Factor[Coefficient[bb,u,0]+a0],"ODE_integration_by_parts_residual"->Factor[g-ell u-rewrite/.fp->(2-(u+2)f)/(4 u)],"Mellin_integral"->mellin,"sqrt_q_coefficient_over_transverse_length"->Factor[mellin/(2 Sqrt[Pi])]|>];
forms=Association[Table[spin->{Expand[aa[spin]u/2-u^2 fw[spin]],Expand[aa[spin]u+6 u^2 fr[spin]]},{spin,Keys[fw]}]];
Do[emit[spin<>"_"<>ch,derive[forms[spin][[index]]]],{spin,Keys[forms]},{pair,{{1,"FW"},{2,"FR"}}},{index,{pair[[1]]}},{ch,{pair[[2]]}}];
preparations=Join[Table[{"Sxi"<>ToString[x,InputForm],{{"scalar",x,1}}},{x,{0,-1/2,1/12,1/6}}],{{"D",{{"Dirac",0,1}}},{"M",{{"Maxwell",0,1}}},{"PathB",{{"scalar",0,5},{"Maxwell",0,1}}},{"Mix1",{{"scalar",0,4},{"Dirac",0,1},{"Maxwell",0,1}}},{"Mix2",{{"scalar",0,10},{"Dirac",0,1},{"Maxwell",0,1}}}}];
Do[g={0,0};Do[spin=sp[[1]];x=sp[[2]];n=sp[[3]];multi=n If[positive&&spin=="Dirac",2,1];g+=multi(forms[spin]/.xi->x);If[positive&&spin=="Maxwell",g+=n(forms["scalar"]/.xi->0)],{sp,prep[[2]]}];
 Do[emit[prep[[1]]<>If[positive,"_positive_KK_","_zero_mode_"]<>ch,derive[Expand[g[[index]]]]],{pair,{{1,"FW"},{2,"FR"}}},{index,{pair[[1]]}},{ch,{pair[[2]]}}],{prep,preparations},{positive,{False,True}}];
messages=$MessageList;emit["kernel_messages",<|"count"->Length[messages],"messages"->messages|>];If[Length[messages]>0,Exit[2]];
