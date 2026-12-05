root=DirectoryName[$InputFileName];Get[FileNameJoin[{root,"material.wl"}]];
out=<||>;put[key_,expr_]:=AssociateTo[out,key->ToString[Factor[expr],InputForm]];
nom=symbolLong[1];flipped=symbolLong[-1];
put["vacuum_sign_determinant",Det[flipped]-Det[nom]];
put["vacuum_sign_force",lowerForce[-1]-lowerForce[1]];
put["dust_polynomial",Det[nom]/.w->0];
put["empty_time_rank",MatrixRank[First[symbols[1]]/.b->0]];
sk=Table[Which[i==j,0,i<j,coef[i,j],True,-coef[j,i]],{i,5},{j,5}];
put["odd_skew_determinant",Det[sk]];
put["transfer_time_symbol",D[Det[First[symbols[1]]],eta]];
put["resonant_integral",Limit[(Exp[(h-eta)t]-1)/(h-eta),eta->h]];
put["unstable_log_rate",D[Log[Exp[-eta t]],t]/.eta->-1];
put["zero_rate_fraction",DSolveValue[{fun'[t]==0,fun[0]==1},fun[t],t]];
put["conformal_einstein",((1/6-x) Integrate[v^2,{v,0,1}])/.x->1/6];
put["quadratic_volume_shift",D[(c-1)^2/2-c^2/2,c]];
put["dust_required_gradient",grad/.First[Solve[(b grad+w gradp/.w->0)==0,grad]]];
(* Disrupt the stress projector in a boosted chart. The scalar tested is
   u^nu h_nu^mu grad_mu for a coordinate-time covector. *)
boost={5/4,3/4,0,0};jet={1,0,0,0};
put["projector_baseline",boost.project[boost].jet];
put["ablate_projector",boost.(project[boost,0]-project[boost]).jet];
put["ablate_legendre",D[reduced[g X,0]-reduced[g X],X]/.X->0];
put["ablate_phase_vertex",D[reduced[0]-reduced[beta phi],phi]/.phi->0];
put["ablate_maxwell_contact",angular[weights[[5]]-1/4]-angular[weights[[5]]]];
faults={{1,4,2,2,1,1},{2,3,2,2,1,1},{2,4,1,2,1,1},{2,4,2,1,1,1},{2,4,2,2,0,1},{2,4,2,2,1,0}};
Do[put["ablate_dim"<>ToString[i-1],((dimensionTerms@@faults[[i]])[[i]]-energy).{unit0,unit1,unit2,unit3}],{i,6}];
Export[FileNameJoin[{root,"calculations","boundary_wolfram.json"}],<|"expressions"->out,"kernel_messages"->Length[$MessageList]|>,"RawJSON"];
Print[ExportString[<|"kernel_messages"->Length[$MessageList]|>,"RawJSON","Compact"->True]];
If[Length[$MessageList]>0,Exit[2]];
