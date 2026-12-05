ClearAll["Global`*"];
source=$ScriptCommandLine[[-2]];out=Last[$ScriptCommandLine];input=Import[source,"RawJSON"];objects=<||>;wp=110;
enc[x_Association]:=Association[KeyValueMap[#1->enc[#2]&,x]];enc[x_List]:=enc/@x;enc[x_String]:=x;enc[x_]:=ToString[x,InputForm];
emit[key_,value_]:=Module[{row=enc[value]},AssociateTo[objects,{key->row}];Export[out,objects,"RawJSON"];Print[ExportString[<|"key"->key,"value"->row|>,"RawJSON","Compact"->True]]];
decimal[str_String]:=Module[{parts=StringSplit[str,RegularExpression["[eE]"]],mant,sign,places,exponent},mant=First[parts];sign=If[StringStartsQ[mant,"-"],-1,1];places=If[StringContainsQ[mant,"."],StringLength[Last[StringSplit[mant,"."]]],0];exponent=If[Length[parts]==2,ToExpression[Last[parts]],0];sign FromDigits[StringDelete[mant,{".","-","+"}]]10^(exponent-places)];
complex[row_]:=N[decimal[row["real"]]+I decimal[row["imag"]],wp];
pop=input["scope"]["population"];
preps=Association[Join[Table["Pop-S0_m"<>st->{{"scalar",0,decimal[st],1}},{st,{"0","0.01","0.1","0.5"}}],Flatten[Table["Pop-Sxi_xi"<>StringReplace[x,"/"->"over"]<>"_m"<>st->{{"scalar",ToExpression[x],decimal[st],1}},{x,{"-1/2","1/12","1/6"}},{st,{"0","0.1"}}],1],Table["Pop-D_m"<>st->{{"Dirac",0,decimal[st],1}},{st,{"0","0.1"}}],{"Pop-M"->{{"Maxwell",0,0,1}},"Pop-PathB"->{{"scalar",0,0,5},{"Maxwell",0,0,1}},"Pop-Mix1"->{{"scalar",0,0,4},{"Dirac",0,0,1},{"Maxwell",0,0,1}},"Pop-Mix2"->{{"scalar",0,0,10},{"Dirac",0,0,1},{"Maxwell",0,0,1}}}]];
(* Parse preparation masses as exact decimals before any numerical evaluation. *)
items=preps[pop];mass=items[[1,3]];r=mass^2;
building[spin_,xi_]:=Switch[spin,"scalar",{1/6-xi,{0,0,1/24},{(xi-1/4)^2/2,xi/4-1/16,5/288}},"Dirac",{1/3,{0,1/4,-1/6},{0,1/24,-5/72}},"Maxwell",{-2/3,{1/4,-1/2,1/12},{-1/48,1/24,5/144}}];
aa=0;polys={{0,0,0},{0,0,0}};
Do[form=building[item[[1]],item[[2]]];aa+=item[[4]]form[[1]];polys+=item[[4]]Rest[form],{item,items}];
einstein=N[aa If[r==0,1,Exp[-r]-r ExpIntegralE[1,r]],wp];
emit["scope",<|"source"->source,"population"->pop,"exact_mass_squared"->r,"A_over_hLambda2"->einstein,"working_precision"->wp,"route"->"E1(x)=-EulerGamma-Log(x)+x HypergeometricPFQ[{1,1},{2,2},-x]. Exact integrated logarithm plus independent entire beta quadrature. Differentiate the entire term using Hypergeometric1F1[1,2,-x]."|>];
keys=Select[Range[Length[input["catalog"]]],input["catalog"][[#]]["location"]!="nonreal"&];
Do[
 row=input["catalog"][[key]];label="additional_root_"<>ToString[key];z=complex[row["z"]];ch=If[row["channel"]=="FW",1,2];scale=If[ch==1,1,6];p=polys[[ch]];adjacent=If[row["sheet"]=="physical",0,1];
 poly[b_]:=Sum[p[[ell+1]]b^(2ell),{ell,0,2}];
 If[r==0,
  clog=Sum[-p[[ell+1]](Log[-u]-2 Sum[1/(2j+1),{j,0,ell}])/(2ell+1),{ell,0,2}];mono=2Pi I adjacent Sum[p[[ell+1]]/(2ell+1),{ell,0,2}],
  beta=Sqrt[1-4r/u];lr=Log[-u/r]+2Log[(1+beta)/2];clog=-Sum[p[[ell+1]](Log[r]+beta^(2ell+1)lr-2 Sum[beta^(2j)/(2(ell-j)+1),{j,0,ell}])/(2ell+1),{ell,0,2}];mono=2Pi I adjacent Sum[p[[ell+1]]beta^(2ell+1)/(2ell+1),{ell,0,2}]
 ];
 If[r>0 && Im[z]==0 && Re[z]>0 && Re[z]<4r,
  bank=Lookup[row,"bank",1];beta=bank I Sqrt[4r/u-1];lr=Log[u/r]-bank I Pi+2Log[(1+beta)/2];
  clog=-Sum[p[[ell+1]](Log[r]+beta^(2ell+1)lr-2 Sum[beta^(2j)/(2(ell-j)+1),{j,0,ell}])/(2ell+1),{ell,0,2}];
  mono=2Pi I adjacent Sum[p[[ell+1]]beta^(2ell+1)/(2ell+1),{ell,0,2}]
 ];
 logarithm=N[(clog+mono)/.u->z,wp];dlogarithm=N[D[clog+mono,u]/.u->z,wp];
 entire=NIntegrate[poly[b](r-z(1-b^2)/4)HypergeometricPFQ[{1,1},{2,2},-r+z(1-b^2)/4],{b,0,1},WorkingPrecision->wp,AccuracyGoal->55,PrecisionGoal->55,MaxRecursion->40,Method->{"GlobalAdaptive","SymbolicProcessing"->0}];
 dentire=NIntegrate[-poly[b](1-b^2)/4 Hypergeometric1F1[1,2,-r+z(1-b^2)/4],{b,0,1},WorkingPrecision->wp,AccuracyGoal->55,PrecisionGoal->55,MaxRecursion->40,Method->{"GlobalAdaptive","SymbolicProcessing"->0}];
 curvature=logarithm-EulerGamma Sum[p[[ell+1]]/(2ell+1),{ell,0,2}]+entire;
 derivativeCurvature=dlogarithm+dentire;eh=If[ch==1,einstein/2,-einstein];kernel=z(eh+scale z curvature);derivative=eh+scale(2z curvature+z^2 derivativeCurvature);residue=1/derivative;
 emit[label<>"_operands",<|"z"->z,"logarithmic_curvature"->logarithm,"entire_curvature"->entire,"K_over_hLambda4"->kernel,"Kprime_over_hLambda2"->derivative,"residue_times_hLambda2"->residue,"saved_root_rectangle"->row["root_rectangle"],"saved_residue_rectangle"->row["residue_rectangle"],"sheet"->row["sheet"],"channel"->row["channel"],"location"->row["location"]|>];
 rootEstimate=z-kernel/derivative;
 emit[label<>"_comparison",<|"Newton_displacement"->kernel/derivative,"root_estimate"->rootEstimate,"residue"->residue,"residue_rectangle_components_contain_value"->MapThread[(decimal[#2[[1]]]<=#1<=decimal[#2[[2]]])&,{ReIm[residue],Lookup[row["residue_rectangle"],{"real","imag"}]}]|>];
 messages=$MessageList;If[Length[messages]>0,emit["kernel_messages",<|"count"->Length[messages],"messages"->messages|>];Exit[2]],{key,keys}];
emit["coverage",<|"additional_root_records"->Length[keys]|>];messages=$MessageList;emit["kernel_messages",<|"count"->Length[messages],"messages"->messages|>];If[Length[messages]>0,Exit[2]];
