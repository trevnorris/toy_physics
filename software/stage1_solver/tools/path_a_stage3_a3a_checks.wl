ClearAll["Global`*"];dest=Last[$ScriptCommandLine];If[FileExistsQ[dest],Exit[4]];st=OpenWrite[dest];
emit[tag_,props_]:=Module[{v=<||>,line},AssociateTo[v,{"object"->tag,"value"->props}];line=ExportString[v,"RawJSON","Compact"->True];WriteString[st,line,"\n"];Print[line]];
str[v_]:=ToString[v,InputForm];p[x_]:={(x-1/4)^2/2,(x-1/4)/4,5/288};
pp=p[x].{1,1/(2n+3),3/((2n+3)(2n+5))};xmin=x/.First[Solve[D[pp,x]==0,x]];
emit["scalaron",<|"minimum"->str[Factor[pp/.x->xmin]],"minimizer"->str[xmin],"squareRemainder"->str[Factor[pp-(x-xmin)^2/2-(pp/.x->xmin)]]|>];
emit["continuum_log",<|"derivative"->str[FullSimplify[Integrate[4j y/(Pi(p0^2+j^2)(p0^2+y^2)),{p0,0,Infinity},Assumptions->j>0&&y>0&&j!=y],j>0&&y>0&&j!=y]]|>];
mom={ff,2(1-ff)/u,2(1-6(1-ff)/u)/u};
polys={{{0,0,1/24},p[x]},{{0,1/4,-1/6},{0,1/24,-5/72}},{{1/4,-1/2,1/12},{-1/48,1/24,5/144}}};
bv={(6ff+u-6)/(12u^2),(144ff u^2 x^2-72ff u^2 x+9ff u^2-144ff u x+36ff u+60ff+144u x-26u-60)/(288u^2),-(3ff u+12ff-u-12)/(6u^2),-(3ff u+30ff+2u-30)/(36u^2),(3ff u^2+12ff u+12ff-10u-12)/(12u^2),-(3ff u^2+12ff u-60ff-22u+60)/(144u^2)};
emit["BV_residuals",<|"six"->str[Factor /@ (Flatten[Map[#.mom&,polys,{2}]]-bv)]|>];
raw=Import["research/pde_ledger_v3/_measurements/path_a_stage1_a1_data/r3_spectrum.json","Text"];
tail=Last[StringSplit[raw,"\"eps_0.1_FEM_1024\"",2]];block=First[StringSplit[Last[StringSplit[tail,"\"lambda_over_kappa2\": [",2]],"]",2]];
decimal[s_]:=Module[{digits=StringSplit[StringTrim[s],"."]},FromDigits[digits[[1]]]+FromDigits[digits[[2]]]/10^StringLength[digits[[2]]]];
levels=Prepend[decimal /@ Take[Rest[StringSplit[block,","]],4],0];
aa={1/6-x,1/3,-2/3};z=2+3I;
Do[{id,order,modes}=test;Asum=0;val={0,0};
Do[{spin,xx,d0,delta,count}=row;Do[d=d0+j delta;c=count (-1)^j Binomial[order,j];If[d!=0,Asum+=c (aa[[spin]]/.x->xx)d Log[d]];
Do[poly=polys[[spin,ch]]/.x->xx;expr=If[d==0,Log[-z(1+v)/4],Log[d-z(1-v^2)/4]];
integ=NIntegrate[Evaluate[(poly.{1,v^2,v^4})expr],{v,0,1},WorkingPrecision->65,AccuracyGoal->45,PrecisionGoal->45,Method->{"GlobalAdaptive","SymbolicProcessing"->0}]-If[d==0,poly.Table[HarmonicNumber[2l+1]/(2l+1),{l,0,2}],0];val[[ch]]-=c integ,{ch,2}],{j,0,order}],{row,modes}];
emit["independent_spot",<|"case"->id,"A"->str[N[Asum,52]],"H"->(str /@ N[{Asum/2+z val[[1]],-Asum+6z val[[2]]},52])|>],
{test,Join[{{"heavy",2,{{1,1/12,4,1,1}}},{"bilayer",2,({1,0,#,1,1}& /@ levels)}},
Table[{row[[1]],3,{{1,0,0,1,row[[2]]},{2,0,0,1/400,row[[3]]},{3,0,0,1/400,1}}},{row,{{"PathB",5,0},{"Mix1",4,1},{"Mix2",10,1}}}]]}];
messages=$MessageList;emit["kernel_messages",<|"count"->Length[messages],"messages"->str[messages]|>];Close[st];If[Length[messages]>0,Exit[2]];
