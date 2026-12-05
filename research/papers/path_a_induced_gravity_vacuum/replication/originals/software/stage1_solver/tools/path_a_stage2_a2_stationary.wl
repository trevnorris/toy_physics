ClearAll["Global`*"]; dest=Last[$ScriptCommandLine];If[FileExistsQ[dest],Exit[3]];
stream=OpenWrite[dest];emit[key_,body_]:=Module[{row=<||>,line},
 AssociateTo[row,{"object"->key,"value"->Map[ToString[#,InputForm]&,body]}];
 line=ExportString[row,"RawJSON","Compact"->True];WriteString[stream,line,"\n"];Print[line]];
vq=del-xi(q^2-qi^2)/2+ll(q^2-qi^2)^2/4;
vqf=del-qi xx+(f2 mass^2/b^2-1)xx^2/2;
Do[Module[{name=cfg[[1]],v=cfg[[2]],field=cfg[[3]],roots,energies},
 roots=Solve[D[v,field]==0,field];energies=Factor[v /. #]& /@ roots;
 emit[name,<|"stationarity"->D[v,field],"roots"->roots,"energies"->energies,
 "curvatures"->(Factor[D[v,{field,2}]/.#]& /@ roots),
 "H2_response_if_admissible"->D[energies/(6 aa),del]|>]],
 {cfg,{{"q_literal",vq/.ll->0,q},{"q_quartic",vq,q},{"four_form_X",vqf,xx}}}];
emit["four_form_flat_curvature",<|"remaining_gradient"->Simplify[D[vqf,xx] /. mass^2->b^2/f2]|>];
emit["brane_transport",<|"solution"->DSolveValue[{y'[t]==-ss gain rate y[t],y[0]==shift},y[t],t]|>];
(* On stationary backgrounds the matter metric source couples to the scalar through the
   variation of the stress tensor. Retain the scalar and volume variations until the end. *)
action=vol(kin kk xx^2/2+pot[xx])+source metric;
mix=D[action,vol,xx] /. {xx->0,pot'[0]->0};
emit["scalar_exchange",<|"metric_mix"->mix,"direct_source_mix"->D[action,source,xx],
 "inverse_propagator"->(D[action,{xx,2}]/.xx->0),"exchange"->(mix^2/(kin kk+pot''[0]))|>];
msgs=$MessageList;emit["kernel_messages",<|"count"->Length[msgs],"messages"->msgs|>];Close[stream];
If[Length[msgs]>0,Exit[2]];
