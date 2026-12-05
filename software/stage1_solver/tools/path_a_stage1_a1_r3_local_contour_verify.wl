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
 Do[pair=logmom[N[mass+j,120],z];val+=(-1)^j Binomial[2,j] {pz.pair[[1]],pz.pair[[2]]};
 Do[pair=logmom[N[mass+e+j,120],z];val+=(-1)^j Binomial[2,j] {pp.pair[[1]],pp.pair[[2]]},{e,lam}],{j,0,2}];
 val+{Sum[tail[[n+1]]z^n,{n,0,Length[tail]-1}],Sum[n tail[[n+1]]z^(n-1),{n,1,Length[tail]-1}]}];
emit["scope",<|"input"->input,"method"->"Independent analytic Feynman-parameter evaluator on every saved endpoint of the smallest certified comparison circle.","precision"->120,"physical_uncertainty"->"Reuses the complete outward finite-spectrum/infinite-tail Rouche bound; this is an independent numerical contour check."|>];
keys=Select[Keys[data],StringEndsQ[#,"_certified_pole"]&];key=First[SortBy[keys,number[data[#]["disk_radius"]]&]];raw=data[StringDrop[key,-StringLength["_certified_pole"]]<>"_raw"];radius=number[raw["radius"]];center=complex[data["scope"]["source_candidate"]];cache=<||>;total=0;
value[q_]:=Module[{z,pair,h},If[KeyExistsQ[cache,q],Return[cache[q]]];z=N[center+radius Exp[2 Pi I q],120];pair=curv[z];h=If[scale==1,einstein/2,-einstein]+scale z pair[[1]];AssociateTo[cache,{q->h}];h];
Do[row=raw["segments"][[index]];left=number[row["left"]];right=number[row["right"]];vl=value[left];vr=value[right];change=Arg[vr Conjugate[vl]];total+=change;bounds=number/@row["phase_increment"];
 emit["segment_"<>ToString[index],<|"left"->left,"right"->right,"H_left"->vl,"H_right"->vr,"phase_increment"->change,"Python_phase_interval"->bounds,"difference_from_interval_midpoint"->change-Mean[bounds],"minimum_endpoint_modulus"->Min[Abs[vl],Abs[vr]]|>],{index,Length[raw["segments"]]}];
emit["contour",<|"selected_circle"->key,"radius"->radius,"phase_sum"->total,"winding"->total/(2 Pi),"Python_winding_interval"->raw["comparison_winding_interval"],"endpoints"->Length[cache]|>];
messages=$MessageList;emit["kernel_messages",<|"count"->Length[messages],"messages"->messages|>];If[Length[messages]>0,Exit[2]];
