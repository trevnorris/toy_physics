(* Proposed fresh memory-bounded verifier. Preserves/reuses completed WL pieces. *)
ClearAll["Global`*"];
{priorPath,out}=Take[$ScriptCommandLine,-2];prior=Import[priorPath,"RawJSON"];objects=<||>;
enc[x_Association]:=Association[KeyValueMap[#1->enc[#2]&,x]];
enc[x_List]:=enc/@x;enc[x_String]:=x;enc[x_]:=ToString[x,InputForm];
emit[key_,value_]:=Module[{row=enc[value]},AssociateTo[objects,{key->row}];Export[out,objects,"RawJSON"];Print[ExportString[<|"key"->key,"value"->row|>,"RawJSON","Compact"->True]]];
nodes=ToExpression/@prior["quadrature"]["nodes"];weights=ToExpression/@prior["quadrature"]["weights"];
emit["reused_completed_Wolfram_operands",<|"prior_path"->priorPath,"quadrature"->prior["quadrature"],"skipped_completed_meshes"->{"epsilon=1/10, N=64","epsilon=1/10, N=128"},"method"->"Tridiagonal generalized Sturm counts and bisection; no dense arbitrary-precision eigensolver."|>];
Do[
 aa=eps/(1+eps);yc=N[ArcSinh[1/Sqrt[aa]],80];
 Do[
  If[eps==1/10&&MemberQ[{64,128},elements],Continue[]];
  h=2 yc/elements;kd=ConstantArray[0,elements+1];md=kd;ko=ConstantArray[0,elements];mo=ko;
  Do[yy=-yc+h (cell-1/2)+h nodes/2;prof=((1-aa Sinh[#]^2)/(1+aa Sinh[#]^2))^2& /@ yy;ww=h weights prof/2;ll=(1-nodes)/2;rr=(1+nodes)/2;kk=Total[ww]/h^2;
   kd[[cell]]+=kk;kd[[cell+1]]+=kk;ko[[cell]]=-kk;
   md[[cell]]+=Total[ww ll^2];md[[cell+1]]+=Total[ww rr^2];mo[[cell]]=Total[ww ll rr],{cell,elements}];
  residual=kd+Join[ko,{0}]+Join[{0},ko];
  emit["operator_eps"<>ToString[eps,InputForm]<>"_N"<>ToString[elements],<|"epsilon"->eps,"elements"->elements,"stiffness_diagonal"->kd,"stiffness_offdiagonal"->ko,"mass_diagonal"->md,"mass_offdiagonal"->mo,"constant_mode_residual"->residual|>];
  count[value_?NumericQ]:=Module[{pivot=kd[[1]]-value md[[1]],negative=0,off},
   If[pivot<0,negative++];
   Do[off=ko[[j-1]]-value mo[[j-1]];If[pivot==0,Return[Indeterminate]];pivot=kd[[j]]-value md[[j]]-off^2/pivot;If[pivot<0,negative++],{j,2,elements+1}];negative];
  eigen={0};brackets={};
  Do[lower=If[n==1,N[0,80],Last[eigen]];upper=N[(n+2)^2 Pi^2/(2 yc)^2+4,80];
   While[count[upper]<=n,upper*=2];
   While[upper-lower>10^-45 (1+upper),middle=(lower+upper)/2;which=count[middle];If[!IntegerQ[which],emit["indeterminate_pivot",<|"epsilon"->eps,"elements"->elements,"n"->n,"lambda"->middle|>];Exit[3]];If[which<=n,lower=middle,upper=middle]];
   AppendTo[eigen,(lower+upper)/2];AppendTo[brackets,<|"mode"->n,"lower"->lower,"upper"->upper,"lower_count"->count[lower],"upper_count"->count[upper]|>],{n,1,Min[80,elements]}];
  emit["spectrum_eps"<>ToString[eps,InputForm]<>"_N"<>ToString[elements],<|"epsilon"->eps,"elements"->elements,"first_eigenvalues"->Take[eigen,11],"retained_eigenvalues"->eigen,"bisection_brackets"->brackets,"zero_mode"->"Exact constant mode from assembled row sum; no fitted eigenvalue replacement.","tail"->"Not truncated to zero; continuum infinite-tail envelopes reside in the separate Python comparison-operator output."|>];
  messages=$MessageList;emit["messages_eps"<>ToString[eps,InputForm]<>"_N"<>ToString[elements],<|"count"->Length[messages],"messages"->messages|>];If[Length[messages]>0,Exit[2]],
 {elements,{64,128,256}}],{eps,{1/10,1/100,1/1000}}];
rmax=2/5;dlow=1/4-(3/2)/(500-rmax);dhigh=1/4+(3/2)/(500-rmax);
lowerBound=200 (dlow-dhigh^2 rmax Exp[dhigh rmax]/2)/4;
expUpper=Exp[dhigh rmax] 14 Sqrt[2]/(4 (9/10-2 rmax/500));algUpper=2^(7/4)/(6 (1-rmax/500));
emit["sharp_scalar_Rouche_constants",<|"y_times_lower_abs_L"->N[lowerBound,70],"y_times_upper_remainder"->N[expUpper+algUpper,70],"difference"->N[lowerBound-expUpper-algUpper,70]|>];
messages=$MessageList;emit["kernel_messages",<|"count"->Length[messages],"messages"->messages|>];If[Length[messages]>0,Exit[2]];
