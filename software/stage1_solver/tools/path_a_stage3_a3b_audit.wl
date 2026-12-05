ClearAll["Global`*"];dst=Last[$ScriptCommandLine];If[FileExistsQ[dst],Exit[4]];st=OpenWrite[dst];
emit[n_,val_]:=Module[{line=ExportString[<|"object"->n,"value"->val|>,"RawJSON","Compact"->True]},WriteString[st,line,"\n"];Print[line]];
total=Total[-Signature[#]^2 & /@ Permutations[Range[4]]];emit["four_form",<|"contraction"->total,"interactionSign"->-total/24|>];
matter=ell^4 ff[y/ell^2];surf=sig[lam/(ell^4 m4)];conj=D[surf,lam];
emit["conditional_two_variable_control",<|"matterWardResidual"->Factor[ell D[matter,ell]-(4matter-2y D[matter,y])],
 "sigmaWardResidual"->Factor[ell D[surf,ell]+4lam conj],"globalLambda"->ToString[lam/.First[Solve[-vol avgT-4lam vol==0,lam]],InputForm],
 "averaged_shift"->Expand[del-(avgT+4del)/4+avgT/4],"scalePresentInStipulatedAction"->False|>];
rate=(1+w)eta rv/h;emit["evolving_rest_frame",<|"velocityDamping"->ToString[rate,InputForm],"densityWaveSource"->ToString[Factor[-eta^2 dv-I k(I k(dv-w dp))+w k^2 dp],InputForm]|>];
r={1,-1,-2,0};ll={0,1,0,0};tt={0,0,1,0};qd={1,-3,0,0};ps=(r+2ll)/2;mu=r-qd;
dims=<|"Euler"->{r-ll,r-ll},"Q_time"->{r-tt,r-tt},"Q_length"->{r-ll,r-tt-(ll-tt)},"shift_EL"->{r-ps,ps-2ll},
"phase_force"->{r-ps,mu-ps+qd},"P_X"->{0r,r-r},"K"->{0r,r-r},"cs2"->{0r,0r},"UC"->{-2ll,r-(r+2ll)},
"global_volume"->{4ll,(r+4ll)-r},"Xi"->{r-2qd,r-2qd},"beta_over_mu"->{-ps,(mu-ps)-mu},
"flux"->{mu,(r-2qd)+qd},"hydrostatic"->{r-ll,r-ll},"time_rate"->{-tt,-ll+(ll-tt)}|>;
emit["dimensional_closure",<|"terms"->Map[#[[1]]-#[[2]]&,dims]|>];
messages=$MessageList;emit["kernel_messages",<|"count"->Length[messages],"messages"->ToString[messages,InputForm]|>];Close[st];If[Length[messages]>0,Exit[2]];
