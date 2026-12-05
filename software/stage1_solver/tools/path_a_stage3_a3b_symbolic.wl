ClearAll["Global`*"];
dst=Last[$ScriptCommandLine];If[FileExistsQ[dst],Exit[4]];out=OpenWrite[dst];
str[x_]:=ToString[Factor[x],InputForm];
emit[name_,fields_]:=Module[{row},row=ExportString[<|"object"->name,"value"->fields|>,"RawJSON","Compact"->True];WriteString[out,row,"\n"];Print[row]];
metric=DiagonalMatrix[{1,-1,-1,-1}];uu={1,0,0,0};hp=IdentityMatrix[4]-Outer[Times,uu,metric.uu];
acc={0,ax,ay,az};gv={v0,v1,v2,v3};gp={p0,p1,p2,p3};div=(qq+hh th)uu+hh acc+metric.(gv-gp);
emit["projector",<|"idempotency"->(hp.hp-hp),"transverse"->(hp.uu),"projected_lower"->(str /@ (metric.hp.div)),
  "gradient_residual"->(Factor /@ (metric.hp.div-hh metric.acc+hp.(gp-gv)))|>];
vd=-eta vv;pd=-3 hh hub-vd;
ev=drv-phi vd+eta dv;ep=drp-phi pd+3hub(1+w)dp+hh(theta-3psid-3hub phi)-eta dv;
mom=hh(thetad+2hub theta)+(w pd-vd)theta-(kk/a)^2(hh phi+w dp-dv);
emit["newtonian_gauge",<|"vacuum"->str[ev],"fluid"->str[ep],"sum"->str[ev+ep],"euler"->str[mom],
  "momentum_conservation_residual"->Factor[mom-(hh thetad+((1+w)pd+5hub hh)theta-(kk/a)^2(hh phi+w dp-dv))]|>];
mat={{ss+eta,0,0},{-eta,ss,I kk},{-I kk,I kk w,ss}};vm=mat.DiagonalMatrix[{1,1,hh}];em=vm;em[[3,3]]+=hd;
emit["longitudinal",<|"momentum"->str[Det[mat]],"velocity"->str[Det[vm]],"evolving_velocity"->str[Det[em]],
  "momentumFactorResidual"->Factor[Det[mat]-(ss+eta)(ss^2+w kk^2)],"evolvingCorrection"->str[Det[em]-Det[vm]]|>];
bath=r0 lapse^(-(1+w)/w);
emit["hydrostatic",<|"radiation"->str[w lapse D[bath,lapse]+(1+w)bath],"linear"->str[D[bath,lapse]/.lapse->1],
 "dust"->str[r0 force],"staticVacuum"->str[eta dv]|>];
emit["comoving_bath",<|"massDerivativeResidual"->Factor[n hub a^n pp+a^n(-n hub pp+eta vv)-a^n eta vv],
 "vacuumResidual"->Factor[D[del Exp[-eta t],t]+eta del Exp[-eta t]],
 "accelerationResidual"->Factor[-n(4rr+3rm+n pp)/4+n^2(rr+rm+pp+vv)/4-n((n-4)rr+(n-3)rm+n vv)/4]|>];
eps=e0+xi(q-qm)^2/2;
Do[src=pair[[2]];lag=c1 xx+c2 xx^2+(mu+src)q-eps-del;
 qs=q/.First[Solve[D[lag,q]==0,q]];
 red=Factor[lag/.q->qs/.mu->xi(q0-qm)/.e0->xi(q0^2-qm^2)/2];
 px=D[red,xx];kin=px+2xx D[px,xx];energy=2xx px-red;
 emit[pair[[1]],<|"flux"->str[D[lag,q]],"q"->str[qs],"reduced"->str[red],"energy"->str[energy],
 "P_X"->str[px],"kinetic"->str[kin],"cs2"->str[px/kin],"phase_force"->str[D[red,psi]],
 "tadpole"->str[-D[red,psi]/.psi->0],"fixed_field_slope"->str[D[energy,del]/(6 aa)],
 "velocity_hessian_residual"->Factor[D[red/.xx->v^2/2,{v,2}]-(kin/.xx->v^2/2)]|>],{pair,{{"F2a1",kap xx},{"F2a2",beta psi}}}];
ee=del+b xx+3 d xx^2;
emit["stationary",<|"shiftCurrent"->str[v(b+d v^2)],"currentDerivative"->str[D[v(b+d v^2),v]],
 "rho0"->str[ee/.xx->0],"rhoStar"->str[ee/.xx->-b/(2d)],"slope"->str[D[ee/.xx->-b/(2d),del]/(6aa)],
 "staticDeltaRhoStar"->str[-2b(v dpsidot-v^2 phi)],"cs2Star"->str[(b+2d xx)/(b+6d xx)/.xx->-b/(2d)]|>];
emit["unimodular",<|"tracefree_div"->str[dR/4-dT/(8aa)],"trace_parent"->str[-rrc+4lint+tt/(2aa)],
 "fixed_L"->str[D[lint/3+del/(6aa),del]],"fixed_Hi"->str[D[(lint-del/(2aa))/3+del/(6aa),del]]|>];
action=-volume lam+sig[lam/m4];globalVariation=D[action,lam];
emit["global",<|"volume_variation"->str[globalVariation],"pointwise_shift_residual"->str[(lam-del)+(rho+del)-(lam+rho)],
 "fixedGeometryVariationUnderCompensation"->str[-D[globalVariation,lam]],"matterTraceVariation"->str[D[globalVariation,rho]]|>];
lower={{eta,0},{-eta,n hub}};lin=IdentityMatrix[2]ss+lower;adj=-ss IdentityMatrix[2]+Transpose[lower];alt=Log[x]py-eta(x+y);
emit["helmholtz",<|"difference"->Map[str,lin-adj,{2}],"timeSymbol"->Map[str,D[lin-adj,ss],{2}],
 "alternative_x"->str[D[alt,x]],"alternative_y"->str[D[alt,y]-D[D[alt,py],x]pxv]|>];
rhoDim={1,-1,-2,0};len={0,1,0,0};tim={0,0,1,0};qDim={1,-3,0,0};psiDim=(rhoDim+2len)/2;
muDim=rhoDim-qDim;xdim=2psiDim-2len;adim=rhoDim+2len;
emit["dimensions",<|"psi"->(str /@ psiDim),"beta"->(str /@ (muDim-psiDim)),"X"->xdim,"kappa"->(-qDim),
 "actionResiduals"->(#-rhoDim& /@ {xdim,-rhoDim+2xdim,-qDim+xdim+qDim,muDim-psiDim+psiDim+qDim,muDim+qDim,adim-2len}),
 "exchangeResidual"->(rhoDim-tim-(rhoDim-tim))|>];
msgs=$MessageList;emit["kernel_messages",<|"count"->Length[msgs],"messages"->ToString[msgs,InputForm]|>];Close[out];If[Length[msgs]>0,Exit[2]];
