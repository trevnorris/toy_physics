ClearAll["Global`*"];dest=Last[$ScriptCommandLine];If[FileExistsQ[dest],Exit[3]];
stream=OpenWrite[dest];emit[key_,body_]:=Module[{row=<||>,line},
 AssociateTo[row,{"object"->key,"value"->Map[ToString[#,InputForm]&,body]}];
 line=ExportString[row,"RawJSON","Compact"->True];WriteString[stream,line,"\n"];Print[line]];
f=6 aa(h[t]^2+k/a[t]^2)-rad[t]-dust[t]-rv[t]-proj[t];
laws={a'[t]->a[t]h[t],rad'[t]->-4h[t]rad[t],dust'[t]->-3h[t]dust[t],
 rv'[t]->flux-3h[t](rv[t]+pv[t]),proj'[t]->-flux-3h[t](1+w)proj[t],
 h'[t]->k/a[t]^2-(4rad[t]/3+dust[t]+rv[t]+pv[t]+(1+w)proj[t])/(4aa)};
sum=Factor[D[rv[t]+proj[t],t]/.laws];
emit["conservation",<|"constraint_derivative"->Factor[D[f,t]/.laws],"sum"->sum,
 "vacuum_control"->Simplify[sum/.{w->-1,pv[t]->-rv[t]}],
 "scalar_control"->Simplify[sum/.{w->-1,pv[t]->kap vel^2-rv[t]}]|>];
qwave=-3 gb h[t]kap vel^2;
emit["wave_control",<|"invariant"->Simplify[D[proj[t]+gb rv[t]/(1+gb),t]/.laws/.
 {w->-1,pv[t]->kap vel^2-rv[t],flux->qwave}]|>];
vac=shift Exp[-g rate t];emit["feedback",<|"vacuum"->vac,"projected_control"->shift-vac,
 "forcing_comoving_projection"->-a[t]^(3(1+w))D[vac,t]|>];
g=DiagonalMatrix[{1-2e ph,-1-2e ps,-1-2e ps,-1-2e ps}];u={1-e ph,e vb,0,0};
fluid=(1+w)(base+e dproj)Outer[Times,u,u]-w(base+e dproj)g;
dt=D[fluid,e]/.{e->0,base->0};df=D[-rate e dv u,e]/.e->0;
emit["static",<|"dT_00_01_11"->{dt[[1,1]],dt[[1,2]],dt[[2,2]]},"dJ"->df|>];
(* i k v_long = k^2 dq / qdot follows from d_i q = qdot u_i. *)
schar=-speed kk dq+kk dq+gb vel div;
fchar=-ent speed kk dq/vel+w(ent-gb kap vel^2)div;
eqs={schar,fchar}/.div->kk dq/vel;
emit["longitudinal",<|"characteristics"->Factor/@eqs,"required"->(Solve[#==0,speed]&/@eqs),
 "compatibility"->Factor[eqs[[2]]vel/(kk dq)/.speed->1+gb],
 "fluid_speeds_for_nonzero_enthalpy"->Eigenvalues[{{0,ent},{w/ent,0}}]|>];
msgs=$MessageList;emit["kernel_messages",<|"count"->Length[msgs],"messages"->msgs|>];Close[stream];
If[Length[msgs]>0,Exit[2]];
