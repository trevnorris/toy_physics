ClearAll["Global`*"];dst=Last[$ScriptCommandLine];If[FileExistsQ[dst],Exit[4]];st=OpenWrite[dst];
emit[n_,val_]:=Module[{line=ExportString[<|"object"->n,"value"->val|>,"RawJSON","Compact"->True]},WriteString[st,line,"\n"];Print[line]];str[v_]:=ToString[Factor[v],InputForm];
clock[a_,r_,m_]:=2(m a-2r)Sqrt[r+m a]/(3m^2);
emit["clock",<|"derivativeResidual"->Factor[D[clock[a,r,m],a]-a/Sqrt[r+m a]]|>];
exposure=eta(1-Exp[-(eta-n hub)t])/(eta-n hub);
emit["exposure",<|"residual"->FullSimplify[D[exposure,t]-eta Exp[(n hub-eta)t]],"resonance"->str[Limit[exposure,eta->n hub]],
 "velocityToBath"->Factor[4(n Sqrt[r+m+vac+f ref]/2)^2/n^2-r-m-vac-f ref]|>];
dx=v dv-v^2 ph;j0=(1+ell(ph-3ps))(1-2ell ph)(px+ell pxx dx)(v+ell dv);
emit["metric_scalar_current",<|"residual"->Factor[(D[j0,ell]/.ell->0)-((px+v^2 pxx)(dv-v ph)-3px v ps)]|>];
emit["trace_subtraction_control",<|"residual"->Expand[(tt+4del)-(avg+4del)-(tt-avg)],"fixedConstantRicciShift"->D[(tt+4del)/2+4lam,del]|>];
ai=1/10^7;
Do[ww=row[[1]];ff=row[[2]];rr=10^24 ai^4 If[ww==0,1,1+ff];mm=10^20 ai^3 If[ww==0,1+ff,1];
 lower=ai;upper=10000;
 Do[mid=(lower+upper)/2;If[clock[mid,rr,mm]-clock[ai,rr,mm]<10000,lower=mid,upper=mid],{220}];
 aval=(lower+upper)/2;
 emit["FLRW_exact_clock_spot",<|"w"->str[ww],"f"->str[ff],"a"->ToString[N[aval,50],InputForm],"H2"->ToString[N[rr/aval^4+mm/aval^3,50],InputForm]|>],
 {row,{{1/3,1/10},{0,1/10},{0,0}}}];
messages=$MessageList;emit["kernel_messages",<|"count"->Length[messages],"messages"->ToString[messages,InputForm]|>];Close[st];If[Length[messages]>0,Exit[2]];
