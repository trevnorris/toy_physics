(* A2. Work in an oriented orthonormal frame for the tensor contraction and
   vary a homogeneous three-form component before imposing its first integral. *)
ClearAll["Global`*"];
dest = Last[$ScriptCommandLine];
If[FileExistsQ[dest], Exit[3]];
stream = OpenWrite[dest];
encode[x_Association] := Association[KeyValueMap[#1 -> encode[#2] &, x]];
encode[x_List] := encode /@ x;
encode[x_] := ToString[x, InputForm];
emit[key_, value_] := Module[{row, line},
  row = <||>; AssociateTo[row, {"object" -> key, "value" -> encode[value]}];
  line = ExportString[row,"RawJSON","Compact" -> True];
  WriteString[stream,line,"\n"]; Print[line]];
emit["engine", $Version];
metric = {1,-1,-1,-1};
perms = Permutations[Range[4]];
lower[idx_] := -Signature[idx];
upper[idx_] := (Times @@ metric[[idx]]) lower[idx];
norm = Total[(lower[#] upper[#]) & /@ perms];
eps[x_] := e0 + xi (x - qm)^2/2;
qFlux = -cc'[t]/vol[t];
componentF[idx_] := Signature[idx] cc'[t];
ef = Total[(upper[#] componentF[#]) & /@ perms]/(24 vol[t]);
lag = -vol[t] (eps[qFlux] + delta + b ph[t] ef);
momentum = Factor[D[lag,cc'[t]] /. cc'[t] -> -q vol[t]];
formEL = D[momentum /. q -> qq[t],t];
required = eps'[q] + b ph[t];
rhoMetric = Factor[-D[lag,vol[t]] /. cc'[t] -> -q vol[t]];
emit["four_form", <|"contraction" -> norm, "q_at_fixed_F" -> qFlux,
  "eps_F_over_24" -> ef, "lagrangian" -> lag, "canonical_momentum" -> momentum,
  "EL" -> formEL, "requested" -> required, "difference" -> Expand[momentum-required],
  "energy" -> rhoMetric|>];
solution = First[Solve[momentum == mu,q]];
vred = Expand[-(lag-mu cc'[t])/vol[t] /. cc'[t] -> -q vol[t] /. solution] +
    mass^2 fsq ph[t]^2/2;
emit["four_form_scalar", <|"q" -> (q /. solution), "V_fixed_mu" -> vred,
  "force_gradient_initial" -> Factor[D[vred,ph[t]] /. {ph[t]->0,mu->xi(qi-qm)}],
  "Vpp_over_f2" -> Factor[D[vred,{ph[t],2}]/fsq], "V_shift_partial" -> D[vred,delta]|>];
vac[x_] := eps[x] + delta - x eps'[x];
vq[x_] := vac[x] + quart (x^2-qi^2)^2/4;
scalarL = lapse[t] a[t]^3 (kap qf'[t]^2/(2 lapse[t]^2)-vq[qf[t]]);
gauge = {lapse[t]->1,lapse'[t]->0};
el = Factor[(D[D[scalarL,qf'[t]],t]-D[scalarL,qf[t]])/a[t]^3 /. gauge];
rhoS = Factor[-D[scalarL,lapse[t]]/a[t]^3 /. gauge];
pressS = Factor[D[scalarL,a[t]]/(3 a[t]^2) /. gauge];
h = a'[t]/a[t];
fluxS = D[rhoS,t]+3h (rhoS+pressS);
damping = First[Solve[el+3 gb h kap qf'[t]==0,qf''[t]]];
emit["scalar_q", <|"EL"->el,"rho"->rhoS,"p"->pressS,
  "gradient_at_initial"->Factor[vq'[qi]],"Vpp_over_K"->Factor[vq''[q]/kap],
  "divergence"->Factor[fluxS],"off_shell_residual"->Factor[fluxS-qf'[t] el],
  "open_flux"->Factor[fluxS /. damping],"shift_partial"->D[vq[q],delta]|>];
flow = -rate (eps'[q]-eps'[qi])/xi;
emit["chemical_q", <|"flow"->Factor[flow],"at_initial"->Factor[flow /. q->qi],
  "energy_divergence"->Factor[vac'[q] flow],"mode"->D[flow,q]|>];
(* The continuity identity is derived by differentiating the Hamiltonian
   constraint with live a(t) and H(t), then using the spatial metric equation. *)
constraint = 6 aa (hub[t]^2+k/a[t]^2) - rad[t]-dust[t]-vacuum[t];
ray = k/a[t]^2-(4rad[t]/3+dust[t]+vacuum[t]+pv[t])/(4aa);
fluids = {a'[t]->a[t] hub[t],rad'[t]->-4hub[t]rad[t],dust'[t]->-3hub[t]dust[t],
   vacuum'[t]->jj-3hub[t](vacuum[t]+pv[t])};
baseResidual = Factor[D[constraint,t] /. fluids /. hub'[t]->ray];
bulkResidual = Factor[D[constraint-bulk[t],t] /. fluids /.
   hub'[t]->ray-(bulk[t]+pb[t])/(4aa)];
emit["einstein_constraint", <|"constraint"->constraint,"brane_derivative"->baseResidual,
  "with_bulk"->bulkResidual,"required"->Solve[bulkResidual==0,bulk'[t]]|>];
exchange = rateF sigma (mub-(mub+gain (r-r0)));
emit["freezing", <|"flux"->Factor[exchange],"initial"->Factor[exchange /. r->r0+delta],
  "mode"->D[exchange,r],"constant_density_flux"->3hub[t](r+pv[t]),
  "alpha_fixed"->Simplify[(coef/thick)/(coef/thick)],
  "alpha_stretch"->Simplify[(coef/(thick/a[t]^3))/(coef/thick)],
  "curvature_radius_lower_edge"->Sqrt[1/(4/1000)],"rate_ratio_unit_gain"->10^-18/10^43|>];
{dm,dl,dt,dc}=IdentityMatrix[4]; dz=0 dm; de=dm-dl-2dt; dq=dm-3dl;
dmu=de-dq; dxi=dmu-dq; da=de+2dl; dk=da-2dq; ds=dl-dt;
dh=dm+2dl-dt; dzimp=ds+2dc-dh-dl;
dim[x_,y_]:=<|"value"->x,"target"->y,"residual"->(x-y)|>;
emit["dimensions_MLTQ", <|"AR"->dim[da-2dl,de],"kinetic_q"->dim[dk+2(dq-dl),de],
 "quartic"->dim[de-4dq+4dq,de],"quadratic"->dim[dxi+2dq,de],
 "phi_F"->dim[dmu+dq,de],"phi_gradient"->dim[da-2dl,de],"phi_mass"->dim[da-2dl,de],
 "q_force"->dim[de-dq-dk,dq-2dl],"wave_drag"->dim[dq-2dl,dq-2dl],
 "chemical_proper_time"->dim[-dt-dxi+dmu,dq-dt],"chemical_length"->dim[-dl-dxi+dmu,dq-dl],
 "constraint"->dim[da-2dl,de],"Q_normalized_mu"->dim[de-dt,de-dt],
 "Q_E2_mu"->dim[de-dt+dmu,de-dt],"flux_x0"->dim[de-dt-ds,de-dl],
 "rate_ratio"->dim[-dt-(ds-dl),dz],"alpha"->dim[ds+2dc-dh-dzimp-dl,dz]|>];
messagesSeen = $MessageList;
emit["kernel_messages", <|"count"->Length[messagesSeen],"messages"->messagesSeen|>];
Close[stream];
If[Length[messagesSeen]>0,Exit[2]];
