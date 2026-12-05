(* Linearize the exact Christoffel formula at first order; do not read Python data. *)
ClearAll["Global`*"]; dest=Last[$ScriptCommandLine]; If[FileExistsQ[dest],Exit[3]];
stream=OpenWrite[dest];
emit[label_,assoc_] := Module[{row=<||>,line},
 AssociateTo[row,{"object"->label,"value"->Map[ToString[#,InputForm]&,assoc]}];
 line=ExportString[row,"RawJSON","Compact"->True];WriteString[stream,line,"\n"];Print[line]];
coords={t,x,y,z}; eta=DiagonalMatrix[{1,-1,-1,-1}];
metric=eta+s DiagonalMatrix[{2pot[x,y,z],2space[x,y,z],2space[x,y,z],2space[x,y,z]}];
linearConnection[g_] := Module[{dg},
 dg=D[g,s] /. s->0;
 Table[Sum[eta[[l,m]] (D[dg[[m,j]],coords[[i]]]+D[dg[[m,i]],coords[[j]]]-
 D[dg[[i,j]],coords[[m]]])/2,{m,4}],{l,4},{i,4},{j,4}]];
ricci[ch_] := Table[-Sum[D[ch[[n,i,j]],coords[[n]]]-D[ch[[n,i,n]],coords[[j]]],{n,4}],
 {i,4},{j,4}];
ri=ricci[linearConnection[metric]]; ein=Simplify[ri-eta Tr[eta.ri]/2];
emit["static_metric",<|"G00"->ein[[1,1]],"Gii_sum"->Tr[ein[[2;;4,2;;4]]],"Gxy"->ein[[2,3]],"R00"->ri[[1,1]]|>];
rho=mass Exp[-r^2/(2 width^2)]/(2 Pi width^2)^(3/2);
mg=FullSimplify[Integrate[4 Pi r^2 rho,{r,0,rad},Assumptions->rad>0&&width>0],rad>0&&width>0];
testPhi=-grav mass Erf[rad/(Sqrt[2] width)]/rad;
emit["gaussian",<|"mass_inside"->mg,"potential"->testPhi,
 "gradient_residual"->FullSimplify[D[testPhi,rad]-grav mg/rad^2,rad>0&&width>0]|>];
lag=a^3 (kap (vel^2-(gx^2+gy^2+gz^2)/a^2)-vpp pert^2)/2;
emit["scalar",<|"kinetic"->Simplify[D[lag,{vel,2}]/a^3],
 "cs2"->Simplify[-a^2 D[lag,{gx,2}]/D[lag,{vel,2}]],
 "roots"->Solve[kap (om^2+3 H (1+gb) om+kk^2/a^2)+vpp==0,om]|>];
emit["stationary_field",<|"metric_equation_operand"->potential[fixed[d]]+d,
 "derivative"->D[potential[fixed[d]]+d,d],"stationary_derivative"->(D[potential[fixed[d]]+d,d] /. potential'[fixed[d]]->0)|>];
metric=eta+s Normal[SparseArray[{{2,3}->wave[t,z],{3,2}->wave[t,z]},{4,4}]];
emit["tensor",<|"R12"->ricci[linearConnection[metric]][[2,3]]|>];
msgs=$MessageList;emit["kernel_messages",<|"count"->Length[msgs],"messages"->msgs|>];Close[stream];
If[Length[msgs]>0,Exit[2]];
