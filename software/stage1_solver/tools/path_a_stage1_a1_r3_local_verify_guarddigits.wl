(* Fresh guarded retry: exact decimal inputs evaluated at 180 digits before 120-digit quadrature; no precision padding or message suppression. *)
(* Independent direct Feynman-parameter construction of the saved comparison function. *)
ClearAll["Global`*"];
{input,out}=Take[$ScriptCommandLine,-2];data=Import[input,"RawJSON"];v=data["independent_verification_inputs"];objects=<||>;
enc[x_Association]:=Association[KeyValueMap[#1->enc[#2]&,x]];enc[x_List]:=enc/@x;enc[x_String]:=x;enc[x_]:=ToString[x,InputForm];
emit[key_,value_]:=Module[{row=enc[value]},AssociateTo[objects,{key->row}];Export[out,objects,"RawJSON"];Print[ExportString[<|"key"->key,"value"->row|>,"RawJSON","Compact"->True]]];
number[text_String]:=Module[{parts=StringSplit[ToLowerCase[text],"e"],mantissa,exponent,digits},If[StringContainsQ[text,"/"],Return[ToExpression[text]]];mantissa=First[parts];exponent=If[Length[parts]==2,ToExpression[parts[[2]]],0];digits=If[StringContainsQ[mantissa,"."],StringLength[Last[StringSplit[mantissa,".",All]]],0];ToExpression[StringReplace[mantissa,"."->""]] 10^(exponent-digits)];
complex[row_]:=number[row["real"]]+I number[row["imag"]];
mass=number[v["mass_squared"]];lam=number/@v["finite_positive_midpoints"];pz=number/@v["zero_polynomial"];pp=number/@v["positive_polynomial"];tail=number/@v["tail_coefficients"];einstein=number[v["A"]];scale=v["scale"];
(* Integration by parts gives the three logarithmic beta moments. The denominator
   moments are obtained independently by polynomial division and ArcTan. *)
logmom[m_,z_]:=Module[{aa=m-z/4,bb=z/4,jj,logs,derivatives},
 If[m==0,Return[{Table[-Log[-z]/(2 l+1)+2 Sum[1/(2 j+1),{j,0,l}]/(2 l+1),{l,0,2}],Table[-1/((2 l+1)z),{l,0,2}]}]];
 jj={ArcTan[Sqrt[bb]/Sqrt[aa]]/(Sqrt[aa]Sqrt[bb])};
 Do[AppendTo[jj,1/(bb(2 n-1))-aa Last[jj]/bb],{n,1,3}];
 logs=Table[-Log[m]/(2 l+1)+z jj[[l+2]]/(2(2 l+1)),{l,0,2}];
 derivatives=Table[(jj[[l+1]]-jj[[l+2]])/4,{l,0,2}];{logs,derivatives}];
curv[z_]:=Module[{val={0,0},pair},
 Do[pair=logmom[N[mass+j,180],z];val+=(-1)^j Binomial[2,j] {pz.pair[[1]],pz.pair[[2]]};
 Do[pair=logmom[N[mass+e+j,180],z];val+=(-1)^j Binomial[2,j] {pp.pair[[1]],pp.pair[[2]]},{e,lam}],{j,0,2}];
 val+{Sum[tail[[n+1]]z^n,{n,0,Length[tail]-1}],Sum[n tail[[n+1]]z^(n-1),{n,1,Length[tail]-1}]}];
emit["scope",<|"input"->input,"method"->"Independent integration by parts and denominator-moment recurrence; complete saved comparison tail polynomial. Physical KK uncertainty remains in the Python interval certificate.","precision"->120|>];
Do[z=N[complex[row],180];pair=curv[z];h=If[scale==1,einstein/2,-einstein]+scale z pair[[1]];hp=scale(pair[[1]]+z pair[[2]]);
 emit["sample_"<>ToString[index],<|"z"->z,"H"->h,"Hprime"->hp,"H_difference"->h-N[complex[row["H"]],120],"Hprime_difference"->hp-N[complex[row["Hprime"]],120]|>],{index,Length[v["sample_points"]]},{row,{v["sample_points"][[index]]}}];
(* A direct quadrature of representative finite-mode moments cross-checks the
   analytic recurrence and branch choices without differentiating saved data. *)
z=N[complex[First[v["sample_points"]]],180];
Do[m=N[mm,180];analytic=logmom[m,z];direct=If[mm==0,
 Table[NIntegrate[-Tanh[u]^(2 l)Sech[u]^2 (Log[-z/4]-2 Log[Cosh[u]]),{u,0,Infinity},WorkingPrecision->120,AccuracyGoal->70,PrecisionGoal->70,Method->"DoubleExponential"],{l,0,2}],
 Table[NIntegrate[-b^(2 l)Log[m-(1-b^2)z/4],{b,0,1},WorkingPrecision->120,AccuracyGoal->70,PrecisionGoal->70,Method->"DoubleExponential"],{l,0,2}]];
 emit["quadrature_mass_"<>ToString[mm,InputForm],<|"mass_squared"->m,"analytic_log_moments"->analytic[[1]],"direct_log_moments"->direct,"differences"->direct-analytic[[1]]|>],{mm,{mass,First[lam]+mass,lam[[5]]+mass}}];
messages=$MessageList;emit["kernel_messages",<|"count"->Length[messages],"messages"->messages|>];If[Length[messages]>0,Exit[2]];
