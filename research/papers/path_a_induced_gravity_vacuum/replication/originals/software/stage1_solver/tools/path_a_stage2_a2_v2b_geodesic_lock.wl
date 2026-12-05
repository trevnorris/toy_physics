(* Arbitrary symmetric inverse metric at the event. Use metric compatibility in the
   given coordinate basis and a torsion-free connection with unrestricted components. *)
ClearAll["Global`*"];
dest=Last[$ScriptCommandLine]; If[FileExistsQ[dest],Exit[3]]; stream=OpenWrite[dest];
emit[key_,body_]:=Module[{row=<||>,line},
 AssociateTo[row,{"object"->key,"value"->Map[ToString[#,InputForm]&,body]}];
 line=ExportString[row,"RawJSON","Compact"->True];WriteString[stream,line,"\n"];Print[line]];
inv[i_,j_]:=ig[Min[i,j],Max[i,j]];
conn[l_,i_,j_]:=ch[l,Min[i,j],Max[i,j]];
second[i_,j_]:=dd[Min[i,j],Max[i,j]];
coeffs=Table[D[-Log[sign yy]/eta,yy],{sign,{-1,1}}];
u[i_]:=First[coeffs]p[i]; up[i_]:=Sum[inv[i,j]u[j],{j,4}];
du[i_,j_]:=D[u[j],yy]p[i]+First[coeffs]second[i,j];
dInv[i_,j_,n_]:=-Sum[conn[i,n,l]inv[l,j]+conn[j,n,l]inv[i,l],{l,4}];
acc[n_]:=Sum[up[i](du[i,n]-Sum[conn[l,i,n]u[l],{l,4}]),{i,4}];
halfNorm[n_]:=Sum[dInv[i,j,n]u[i]u[j]/2+inv[i,j]du[n,i]u[j],{i,4},{j,4}];
emit["curved_gradient",<|"log_slopes_on_both_sign_patches"->coeffs,
 "gradient_times_supply"->Simplify[-eta yy coeffs],"a_minus_half_norm_gradient"->Table[Expand[acc[n]-halfNorm[n]],{n,4}],
 "half_gradient_of_unit_norm"->(D[1,#]/2& /@ {x0,x1,x2,x3})|>];
(* Mixed perfect stress divergence decomposed into a longitudinal scalar and lower-index
   acceleration; contract directly with the normalized rest-space projector. *)
metric=DiagonalMatrix[{1,-1,-1,-1}]; velocity={Cosh[b],Sinh[b],0,0}; cov=metric.velocity;
proj=IdentityMatrix[4]-Outer[Times,cov,velocity];
grad=Array[r,4]; acel={-Sinh[b],Cosh[b],0,0} a0;
div=cov expansion+enthalpy acel-w grad;
emit["euler",<|"normalization"->Simplify[velocity.cov],"projected_exchange"->Simplify[proj.(-supply cov)],
 "projected_on_geodesic"->Simplify[proj.div/.a0->0],"radiation_at_rest"->Simplify[proj.div/.{b->0,a0->0,w->1/3}],
 "dust_on_geodesic"->Simplify[proj.div/.{a0->0,w->0}]|>];
(* Zero shift uses the original equation, which is regular at zero flux. *)
eq={ (ss+eta) dv,I k dv+flux vx,ss vx,w(I k dp+pdot vx),ss dp+I k enth vx-eta dv};
vars={dv,dp,vx}; mat=Table[D[eq[[i]],vars[[j]]],{i,Length[eq]},{j,3}];
(* Complementary rank minors, one surviving at zero frequency, the other on the reaction root. *)
polys=Factor /@ (Det[(mat/.w->1/3)[[#]]]& /@ {{1,2,4},{2,3,4}});
emit["modes",<|"amplitudes"->vars,"equations"->eq,"pressure_minors"->polys,
 "simultaneous_spectral_roots"->Reduce[And@@(#==0& /@ polys)&&k!=0&&flux!=0&&eta>0,ss,Complexes],
 "dust_zero_frequency"->NullSpace[mat/.{w->0,ss->0}],"zero_supply_spatial"->(eq[[2]]/.flux->0)|>];
(* Follow the exact background supply in a local nonexpanding patch. tau is a proper-time displacement. *)
background=target+offset Exp[-eta t]; qbase=D[background,t]; dVac=qbase tau[t];
vLong=Simplify[-I k dVac/qbase]; dProj=Simplify[qbase vLong/(I k)];
timeRule=First[Solve[D[dVac,t]+eta dVac==0,tau'[t]]];
emit["evolving_supply",<|"reaction_constraint"->timeRule,"locked_velocity"->vLong,
 "geodesic_residual"->Simplify[D[vLong,t]/.timeRule],"density_from_rest_gradient"->dProj,
 "continuity"->Simplify[(D[dProj,t]+I k enth vLong-eta dVac)/.timeRule]|>];
msgs=$MessageList;emit["kernel_messages",<|"count"->Length[msgs],"messages"->msgs|>];Close[stream];
If[Length[msgs]>0,Exit[2]];
