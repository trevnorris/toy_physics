(* Fresh verification: analytic logarithmic threshold subtraction, exact input decimals, guard digits. *)
ClearAll["Global`*"];
{source,gridpath,priorpath,out}=Take[$ScriptCommandLine,-4];data=Import[source,"RawJSON"];grid=Import[gridpath,"RawJSON"];prior=Import[priorpath,"RawJSON"];objects=<||>;wp=100;ip=180;
enc[x_Association]:=Association[KeyValueMap[#1->enc[#2]&,x]];enc[x_List]:=enc/@x;enc[x_String]:=x;enc[x_]:=ToString[x,InputForm];
emit[key_,value_]:=Module[{row=enc[value]},AssociateTo[objects,{key->row}];Export[out,objects,"RawJSON"];Print[ExportString[<|"key"->key,"value"->row|>,"RawJSON","Compact"->True]]];
decimal[str_String]:=Module[{parts=StringSplit[str,RegularExpression["[eE]"]],mant,sign,places,exponent},mant=First[parts];sign=If[StringStartsQ[mant,"-"],-1,1];places=If[StringContainsQ[mant,"."],StringLength[Last[StringSplit[mant,"."]]],0];exponent=If[Length[parts]==2,ToExpression[Last[parts]],0];sign FromDigits[StringDelete[mant,{".","-","+"}]]10^(exponent-places)];
reg[x_?NumericQ]:=If[Abs[x]<1/2,-EulerGamma-Sum[(-x)^j/(j j!),{j,1,100}],Re[ExpIntegralE[1,x]]+Log[Abs[x]]];
(* Real primitive, with the Cauchy principal value only for the rational intermediate.
   The original logarithm is locally integrable and needs no pole prescription. *)
logmom[rr_,ss_,cap_]:=Module[{aa=rr-ss/4,bb=ss/4,jj,h},
 If[aa==0,Return[Table[-cap^(2l+1)(Log[bb cap^2]-2/(2l+1))/(2l+1),{l,0,2}]]];
 jj={If[aa>0,ArcTan[cap Sqrt[bb/aa]]/Sqrt[aa bb],h=Sqrt[-aa/bb];Log[Abs[(cap-h)/(cap+h)]]/(2bb h)]};
 Do[AppendTo[jj,cap^(2n-1)/(bb(2n-1))-aa Last[jj]/bb],{n,1,3}];
 Table[-cap^(2l+1)Log[Abs[aa+bb cap^2]]/(2l+1)+2bb jj[[l+2]]/(2l+1),{l,0,2}]];
mass=decimal[data["scope"]["base_mass_over_kappa"]]^2;
emit["scope",<|"source"->source,"grid"->gridpath,"preserved_attempt"->priorpath,"working_precision"->wp,"input_evaluation_precision"->ip,"indices"->{0,48,56,72,96},"route"->"Direct E1 plus analytic subtraction of -log|x|. Smooth entire remainder integrated independently; all threshold imaginary moments summed. Saved clean q0/q48 rows reused, failed q56 recomputed.","near_zero_series_remainder_bound"->N[Exp[1/2](1/2)^101/(101 101!),ip]|>];
Do[
 modes=decimal/@grid["Richardson_N"<>ToString[mesh]]["positive_lambda_over_kappa2"]+mass;
 Do[
  key="mesh"<>ToString[mesh]<>"_q"<>ToString[index];
  If[mesh==32768&&MemberQ[{0,48},index],emit[key<>"_operands",prior[key<>"_operands"]];emit[key<>"_comparison",prior[key<>"_comparison"]];Continue[]];
  row=data[key<>"_masters"];ss=decimal[row["s_over_kappa2"]];sc=If[ss>64,Sqrt[ss]/2,1];top=Min[sc,16];
  nodes=Sort[DeleteDuplicates[Join[{0,top},Select[{1/4,1/2,1,2,4,8,12},#<top&]]]];
  values=ConstantArray[0,3];
  Do[
   rn=N[rr,ip];sn=N[ss,ip];scaleN=N[sc,ip];pref=N[Exp[-ss/4],ip];logs=N[logmom[rr,ss,top/sc],ip];
   Do[fun[y_?NumericQ]:=(y/scaleN)^(2ell)pref reg[rn-sn(1-(y/scaleN)^2)/4]/scaleN;
    integ=NIntegrate[fun[y],Evaluate[Join[{y},N[nodes,ip]]],WorkingPrecision->wp,AccuracyGoal->55,PrecisionGoal->55,MaxRecursion->40,Method->{"GlobalAdaptive","SymbolicProcessing"->0}];values[[ell+1]]+=integ+pref logs[[ell+1]],{ell,0,2}],{rr,Take[modes,40]}];
  im=Table[N[Pi Sum[If[4rr<ss,(1-4rr/ss)^((2ell+1)/2),0],{rr,modes}]/(2ell+1),ip],{ell,0,2}];
  emit[key<>"_operands",<|"s"->ss,"real_moments_scaled"->values,"imaginary_moments"->im,"saved_real"->row["real_moments_scaled_by_exp_minus_s4"]["40"],"saved_imaginary"->row["imaginary_moments_all_open_thresholds"],"real_truncated_y_bound"->row["real_quadrature_truncation_bound_scaled_l0"]|>];
  emit[key<>"_comparison",<|"real_differences"->values-N[decimal/@row["real_moments_scaled_by_exp_minus_s4"]["40"],ip],"imaginary_differences"->im-N[decimal/@row["imaginary_moments_all_open_thresholds"],ip]|>];
  messages=$MessageList;If[Length[messages]>0,emit["kernel_messages",<|"count"->Length[messages],"messages"->messages|>];Exit[2]],
 {index,{0,48,56,72,96}}],{mesh,{32768,65536}}];
emit["coverage",<|"mesh_point_pairs"->10,"reused_clean_pairs"->2,"master_moments_per_pair"->6|>];messages=$MessageList;emit["kernel_messages",<|"count"->Length[messages],"messages"->messages|>];If[Length[messages]>0,Exit[2]];
