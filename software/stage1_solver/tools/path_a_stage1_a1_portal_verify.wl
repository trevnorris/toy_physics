(* Independent portal frequency/heat integrals, one portal and one bulk mass. *)
ClearAll["Global`*"];
{portal,massText,out}=Take[$ScriptCommandLine,-3];bulkMass=ToExpression[massText];objects=<||>;
enc[x_Association]:=Association[KeyValueMap[#1->enc[#2]&,x]];
enc[x_List]:=enc/@x;enc[x_String]:=x;enc[x_]:=ToString[x,InputForm];
emit[key_,value_]:=Module[{row=enc[value]},AssociateTo[objects,{key->row}];Export[out,objects,"RawJSON"];Print[ExportString[<|"key"->key,"value"->row|>,"RawJSON","Compact"->True]]];
frequencyParent=(nu^2-r^2/3)/((nu^2+r^2)^2 (nu^2+energy^2));
frequency=Factor[I (Residue[frequencyParent,{nu,I r}]+Residue[frequencyParent,{nu,I energy}])];
p1Radial=Factor[r^2 frequency/Pi^2];
emit["P1_frequency_derivation",<|"integrand"->frequencyParent,"frequency_integral"->frequency,"radial_coefficient"->p1Radial|>];
spatialDen=den+2 hh ky pp+(hh+4 bb ky^2) pp^2+4 bb ky pp^3+bb pp^4;
spatialVertex=2 kx (hh+2 bb ky pp+bb pp^2);
spatialBubble=Expand[(D[spatialVertex^2/(den spatialDen),{pp,2}]/2)/.pp->0];
temporalBubble=Expand[(D[4 kx^2 hh^2/(den (den+2 ktime pp+pp^2)),{pp,2}]/2)/.pp->0];
angles[expr_]:=Expand[expr/.{kx^2 ky^2->r^4/15,kx^2->r^2/3,ky^2->r^2/3}];
sb=angles[spatialBubble];tb=angles[temporalBubble];
intDen[power_]:=Gamma[power-1/2]/(2 Sqrt[Pi] Gamma[power] energy^(2 power-1));
magnetic=Factor[-Sum[Coefficient[sb,den,-j] intDen[j],{j,2,4}]];
electric=Factor[-Sum[Coefficient[Coefficient[tb,den,-j],ktime,0] intDen[j],{j,2,4}]-Coefficient[Coefficient[tb,den,-4],ktime,2]/(32 energy^5)];
p2Radial=Factor[(magnetic-electric) r^2/(4 Pi^2)];
emit["P2_transverse_derivation",<|"spatial_bubble"->sb,"temporal_bubble"->tb,"magnetic"->magnetic,"electric"->electric,"radial_coefficient"->p2Radial|>];
emit["covariant_controls",<|"P1_proper_time_radial"->FullSimplify[Gamma[3/2]/(2 u^(3/2))-2 u Gamma[5/2]/(6 u^(5/2)),u>0],"P2_proper_time_radial"->FullSimplify[-4 u^2 Gamma[5/2]/(18 u^(5/2))+8 u^3 Gamma[7/2]/(90 u^(7/2)),u>0],"P2_sign"->"Physical +Tr log = negative heat integral; compare to the authorized negation of preserved Python PT output"|>];
p1Piece[rr_?NumericQ,disp_,mm_]:=p1Radial/.{r->rr,energy->Sqrt[rr^2+disp rr^4+mm^2]};
p2Piece[rr_?NumericQ,disp_,mm_]:=p2Radial/.{r->rr,bb->disp,hh->1+2 disp rr^2,energy->Sqrt[rr^2+disp rr^4+mm^2]};
Do[
 masses={bulkMass,pair[[1]],pair[[2]]};coeff={1,-(pair[[2]]^2-bulkMass^2)/(pair[[2]]^2-pair[[1]]^2),(pair[[1]]^2-bulkMass^2)/(pair[[2]]^2-pair[[1]]^2)};
 emit["PV_operands_"<>ToString[pair,InputForm],<|"masses"->masses,"coefficients"->coeff,"zeroth_moment"->Total[coeff],"second_moment"->coeff.(masses^2)|>];
 pvfun[rr_?NumericQ]:=If[rr==0,0,If[portal=="P1",Sum[coeff[[j]] (p1Piece[rr,1,masses[[j]]]-p1Piece[rr,0,masses[[j]]]),{j,3}],Sum[coeff[[j]] (p2Piece[rr,1,masses[[j]]]-p2Piece[rr,0,masses[[j]]]),{j,3}]]];
 value=NIntegrate[pvfun[rr],{rr,0,1,4,16,64,256,1024,Infinity},WorkingPrecision->90,AccuracyGoal->40,PrecisionGoal->30,MinRecursion->2,MaxRecursion->35,Method->{"GlobalAdaptive","SymbolicProcessing"->0}];
 emit["PV_"<>ToString[pair[[1]]]<>"_"<>ToString[pair[[2]]],<|"speed_coefficient"->value,"g_bound_one_loop"->Sqrt[10^-15/Abs[value]],"working_precision"->90|>],
{pair,{{20,40},{40,80},{80,160},{160,320}}}];
heatMoment[power_,aa_,del_]:=Gamma[power,del aa]/aa^power;
(* Integrate proper time first, retaining the Feynman parameter as a genuinely
   independent two-dimensional quadrature for P1. *)
p1PT[rr_?NumericQ,xx_?NumericQ,del_]:=If[rr==0||xx==0||xx==1,0,Module[{base=rr^2+xx bulkMass^2,full=rr^2+xx (bulkMass^2+rr^4)},rr^2 (1-xx) (heatMoment[3/2,full,del]-heatMoment[3/2,base,del]-2 rr^2 (heatMoment[5/2,full,del]-heatMoment[5/2,base,del])/3)/(4 Pi^(5/2))]];
p2PTpiece[rr_?NumericQ,disp_,del_]:=Module[{base=rr^2+disp rr^4+bulkMass^2,hfun=1+2 disp rr^2},-rr^2 ((8 disp hfun rr^2/3+16 disp^2 rr^4/15) heatMoment[3/2,base,del]-(2 hfun^3 rr^2/3+8 disp hfun^2 rr^4/5-2 rr^2 hfun^2/9) heatMoment[5/2,base,del]+8 hfun^4 rr^4 heatMoment[7/2,base,del]/45)/(8 Pi^(5/2))];
Do[
 delta=1/cutoff^2;
 If[portal=="P1",
  value=NIntegrate[p1PT[rr,xx,delta],{rr,0,1,4,16,Infinity},{xx,0,1/4,1/2,3/4,1},WorkingPrecision->90,AccuracyGoal->40,PrecisionGoal->25,MinRecursion->2,MaxRecursion->30,Method->{"GlobalAdaptive","SymbolicProcessing"->0}],
  p2fun[rr_?NumericQ]:=If[rr==0,0,p2PTpiece[rr,1,delta]-p2PTpiece[rr,0,delta]];
  value=NIntegrate[p2fun[rr],{rr,0,1,4,16,Infinity},WorkingPrecision->90,AccuracyGoal->65,PrecisionGoal->30,MinRecursion->2,MaxRecursion->35,Method->{"GlobalAdaptive","SymbolicProcessing"->0}]];
 emit["PT_"<>ToString[cutoff],<|"speed_coefficient"->value,"g_bound_one_loop"->Sqrt[10^-15/Abs[value]],"working_precision"->90,"portal"->portal,"M_bulk_over_Lambda"->bulkMass|>],
{cutoff,{1,2,4,8}}];
messages=$MessageList;emit["kernel_messages",<|"count"->Length[messages],"messages"->messages|>];If[Length[messages]>0,Exit[2]];
