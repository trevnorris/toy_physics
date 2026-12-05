ClearAll["Global`*"];dest=Last[$ScriptCommandLine];If[FileExistsQ[dest],Exit[3]];
stream=OpenWrite[dest];emit[key_,body_]:=Module[{row=<||>,line},
 AssociateTo[row,{"object"->key,"value"->Map[ToString[#,InputForm]&,body]}];
 line=ExportString[row,"RawJSON","Compact"->True];WriteString[stream,line,"\n"];Print[line]];
coords={t,x,y,z};eta=DiagonalMatrix[{1,-1,-1,-1}];field=f@@coords;
p=D[field,#]& /@ coords;
dg=Table[Symbol["g"<>ToString[Min[i,j]]<>ToString[Max[i,j]]],{i,4},{j,4}];
ll=kap p.(eta+e dg).p/2-v[field];
dl=(D[ll,e]-Tr[eta.dg]ll/2)/.e->0;
stress=Table[If[i==j,2,1]D[dl,dg[[i,j]]],{i,4},{j,4}];
div=Table[Sum[eta[[i,i]]D[stress[[i,j]],coords[[i]]],{i,4}],{j,4}];
el=kap Sum[eta[[i,i]]D[field,{coords[[i]],2}],{i,4}]+v'[field];
emit["covariant_scalar",<|"stress"->stress,"EL"->el,"divergence"->(Factor/@div),
 "off_shell_identity"->Simplify[div-p el]|>];
(* Differentiate normalized velocities to first order at the rest point. *)
vel={1,ux@@coords,uy@@coords,uz@@coords};rho=density@@coords;
Tfluid=(1+w)rho Outer[Times,vel,vel]-w rho eta;
rest={ux@@coords->0,uy@@coords->0,uz@@coords->0};
fluidEqs=Table[Simplify[(Sum[D[Tfluid[[i,j]],coords[[i]]],{i,4}]+flux vel[[j]])/.rest],{j,4}];
emit["fluid",<|"rest_frame_energy_and_momentum"->fluidEqs,"empty_spatial_operator"->(Rest[fluidEqs]/.rho->0)|>];
g3=a^2 IdentityMatrix[3];extr=Inverse[g3].(a^2 {{0,dh,0},{dh,0,0},{0,0,0}})/2;
kt=aa a^3(Tr[extr.extr]-Tr[extr]^2);
emit["tensor",<|"EH_kinetic_one_cross"->kt,"per_hij"->Simplify[kt/(2a^3 dh^2)]|>];
emit["feedback",<|"temporal_reaction"->Solve[(s+rate)dr==0,s],
 "spatial_constraint"->I k dr-rate rv vx,
 "bare_fluid_determinant"->Factor[Det[{{s,I k ent},{I k w,s ent}}]],
 "localized_vacuum_zero_transfer"->Solve[I k dr==0,dr]|>];
msgs=$MessageList;emit["kernel_messages",<|"count"->Length[msgs],"messages"->msgs|>];Close[stream];
If[Length[msgs]>0,Exit[2]];
