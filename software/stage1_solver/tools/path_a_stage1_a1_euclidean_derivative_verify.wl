(* Independent global ODE/Rolle analysis using the earlier Wolfram-derived g. *)
ClearAll["Global`*"];{input,out}=Take[$ScriptCommandLine,-2];data=Import[input,"RawJSON"];objects=<||>;seen=<||>;
enc[x_Association]:=Association[KeyValueMap[#1->enc[#2]&,x]];enc[x_List]:=enc/@x;enc[x_String]:=x;enc[x_]:=ToString[x,InputForm];
emit[key_,value_]:=Module[{row=enc[value]},AssociateTo[objects,{key->row}];Export[out,objects,"RawJSON"];Print[ExportString[<|"key"->key,"value"->row|>,"RawJSON","Compact"->True]]];
positiveRoots[pol_]:=If[Exponent[pol,u]==0,{},(u/.#&)/@Solve[{pol==0,u>0},u,Reals]];
fvalue[x_]:=Sqrt[Pi/x]Exp[-x/4]Erfi[Sqrt[x]/2];
keys=Select[Keys[data],StringEndsQ[#,"_derivative_sign"]&&Lookup[data[#],"uniform_sign_certificate",""]=="False"&];
emit["scope",<|"source"->input,"object"->"Global zeros/signs of u*gprime(u). Uniform derivative signs transfer through positive proper-time/KK measures; stationary counts are not inferred from nonuniform signs.","method"->"Independently derive rational critical points of sqrt(u) exp(u/4)(f-R); use exact algebraic Solve and 120-digit critical values. Python supplies separate outward value enclosures.","working_precision"->120|>];
Do[base=StringDrop[fullkey,-StringLength["_derivative_sign"]];key=base<>"_derivative";g=Expand[u ToExpression[data[base<>"_operands"]["gprime_reduced"]]];sig=ToString[g,InputForm];
 If[KeyExistsQ[seen,sig],emit[key<>"_alias",<|"identical_to"->seen[sig]|>];Continue[]];AssociateTo[seen,{sig->key}];
 aa=Coefficient[g,f];bb=g/.f->0;rr=Cancel[-bb/aa];lr=Factor[4 u D[rr,u]+(u+2)rr-2];crit=positiveRoots[Numerator[Together[lr]]];poles=positiveRoots[Denominator[rr]];common=PolynomialGCD[aa,bb];commonroots=positiveRoots[common];
 initialg=Sign[Limit[(g/.f->1-u/6+u^2/60-u^3/840)/u,u->0,Direction->"FromAbove"]];initialh=initialg Sign[aa/.u->0];asym=Together[g/.f->Sum[2 Product[4j-6,{j,2,n}]/u^n,{n,1,10}]];gc=Last[CoefficientList[Numerator[asym],u]]/Last[CoefficientList[Denominator[asym],u]];finalh=Sign[gc/Last[CoefficientList[aa,u]]];
 emit[key<>"_algebraic_operands",<|"g"->g,"a"->aa,"b"->bb,"R"->rr,"L_R"->lr,"critical_points"->crit,"poles"->poles,"common_positive_roots"->commonroots,"initial_g_sign"->initialg,"initial_h_sign"->initialh,"final_h_sign"->finalh|>];
 If[Length[commonroots]>0,emit[key<>"_unresolved",<|"reason"->"Common polynomial zero needs a separate multiplicity audit."|>];Continue[]];
 events=SortBy[Join[({#,"critical"}&)/@crit,({#,"pole"}&)/@poles],N[First[#],50]&];lastsign=initialh;count=0;
 Do[x=event[[1]];If[event[[2]]=="critical",delta=fvalue[N[x,120]]-N[rr/.u->x,120];sgn=Sign[delta];emit[key<>"_event_"<>ToString[index],<|"kind"->"critical","u"->x,"delta"->delta,"sign"->sgn|>];If[sgn!=lastsign,count++];lastsign=sgn,
   before=Sign[Limit[-rr,u->x,Direction->"FromBelow"]];after=Sign[Limit[-rr,u->x,Direction->"FromAbove"]];emit[key<>"_event_"<>ToString[index],<|"kind"->"pole","u"->x,"left_h_sign"->before,"right_h_sign"->after|>];If[before!=lastsign,count++];lastsign=after],{index,Length[events]},{event,{events[[index]]}}];
 If[finalh!=lastsign,count++];emit[key<>"_assessment",<|"global_integrand_zero_count"->count,"uniform_integrand_sign"->If[count==0,initialg,Null]|>],{fullkey,keys}];
messages=$MessageList;emit["kernel_messages",<|"count"->Length[messages],"messages"->messages|>];If[Length[messages]>0,Exit[2]];
