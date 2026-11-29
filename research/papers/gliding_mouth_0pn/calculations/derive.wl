(* Author reproduction from exact stipulated kernels; not a non-author review.
   Positive energies/radii/speeds; z>=0; subsonic u; positive live shape h.
   Capacity nonsingular on the large-separation branch. Exact zero-rim branch:
   (p+q)x<1. Constant scalar source and locally quadratic LW trajectory.
   No PDE/ODE evolution. Emit operands and residual before every guard. *)
ClearAll["Global`*"]; $HistoryLength=0;
Print["engine | ",$Version]; count=0; names={};
check[name_,lhs_,rhs_]:=Module[{r=FullSimplify[lhs-rhs]},
 Print[name," | computed ",InputForm[lhs]," | comparison ",InputForm[rhs]," | residual ",InputForm[r]];
 If[r=!=0,Exit[1]];AppendTo[names,name];count++];
tay[expr_,var_,order_]:=Sum[Factor[(D[expr,{var,k}]/.var->0)/k!]var^k,{k,0,order}];
$Assumptions=And@@Thread[{ef,er,ei,cs,cw,cg,c,h,r,a,b,rho,drop,p,q,r1,r2}>0] && z>=0;
(* Exact Appendix A integrands: derivatives occur before rest substitutions. *)
gf=1/((1-u^2 mu^2/cs^2)Sqrt[1+(h^2-1)mu^2]);
gr=Sqrt[h^2 mu^2+(1-u^2/cw^2)(1-mu^2)];
rest={u->0,h->1};
j0=Integrate[gf/.rest,{mu,0,1}];ju=Integrate[D[gf,u]/.rest,{mu,0,1}];
juu=Integrate[D[gf,{u,2}]/.rest,{mu,0,1}];jh=Integrate[D[gf,h]/.rest,{mu,0,1}];
jrules={jj[0,1]->j0,Derivative[1,0][jj][0,1]->ju,Derivative[2,0][jj][0,1]->juu,Derivative[0,1][jj][0,1]->jh};
mf=FullSimplify[(D[-ef/jj[u,h],{u,2}]/.rest)/.jrules];
sf=FullSimplify[(D[-ef/jj[u,h],h]/.rest)/.jrules];
mr=-er Integrate[D[gr,{u,2}]/.rest,{mu,0,1}];sr=-er Integrate[D[gr,h]/.rest,{mu,0,1}];
check["carrier_mass",mf,2 ef/(3 cs^2)];check["rim_mass",mr,2 er/(3 cw^2)];
check["carrier_shape",sf,-ef/3];check["rim_shape",sr,-er/3];
(* Actual radial Dirichlet mode, including regular origin and boundary flux. *)
psi=Sin[Pi r]/r;lap=D[r^2 D[psi,r],r]/r^2;
check["ball_eigen_equation",-lap,Pi^2 psi];check["ball_boundary",psi/.r->1,0];
check["ball_origin",Limit[psi,r->0],Pi];
bound=r^2 psi D[psi,r];
check["ball_gradient_ibp",D[bound,r],r^2 D[psi,r]^2+r^2 psi lap];
check["ball_origin_flux",Limit[bound,r->0],0];check["ball_boundary_flux",bound/.r->1,0];
normrad=Integrate[r^2 psi^2,{r,0,1}];
energyrad=Limit[bound,r->1]-Limit[bound,r->0]+Pi^2 normrad;
norm3=4 Pi normrad;grad3=4 Pi energyrad;xgrad3=2 Pi Integrate[mu^2,{mu,-1,1}]energyrad;
Print["ball_volume_integrals | norm ",InputForm[norm3]," | gradient ",InputForm[grad3]," | x_gradient ",InputForm[xgrad3]];
check["ball_rayleigh",grad3/norm3,Pi^2];slope=FullSimplify[xgrad3/grad3];
check["isotropic_gradient_fraction",slope,1/3];
(* Arbitrary lambda, not its hand-linearized replacement. *)
betaInternal=1-u^2/cg^2;
li=-ei Sqrt[betaInternal lam[betaInternal/h^2]/lam[1]];
miGeneral=FullSimplify[D[li,{u,2}]/.rest];
check["internal_mass_arbitrary_lambda",miGeneral,ei(lam[1]+lam'[1])/(cg^2 lam[1])];
check["internal_lambda_second_coefficient",D[miGeneral/.lam''[1]->lambdaSecond,lambdaSecond],0];
spectrum={lam'[1]->xgrad3/norm3,lam[1]->grad3/norm3};
mi=FullSimplify[miGeneral/.spectrum];si=FullSimplify[(D[li,h]/.rest)/.spectrum];
check["internal_mass",mi,4 ei/(3 cg^2)];check["internal_shape",si,ei/3];
check["virial_shape_sum",(sf+sr+si)/.ei->ef+er,0];
(* Exact pullback u^2=c^2(1-h^2), 0<h<=1. *)
gfc=FullSimplify[gf/.{cs->c,u^2->c^2(1-h^2)}];
primitive=mu/Sqrt[1-(1-h^2)mu^2];
check["contracted_carrier_primitive",D[primitive,mu],gfc];
jc=(primitive/.mu->1)-(primitive/.mu->0);
check["contracted_carrier",-ef/jc,-ef h];
check["contracted_rim",-er Integrate[FullSimplify[gr/.{cw->c,u^2->c^2(1-h^2)}],{mu,0,1}],-er h];
check["contracted_internal",FullSimplify[li/.{cg->c,u^2->c^2(1-h^2)}],-ei h];
e0=a(1+z)r+b/r;beq=b/.First[Solve[D[e0,r]==0,b]];
check["radial_equilibrium",beq,a(1+z)r^2];check["radial_hessian",D[e0,{r,2}]/.b->beq,2 a(1+z)/r];
mass=mf+mr+mi;energy={ef->a r,er->a z r,ei->a(1+z)r};
mis=FullSimplify[(mass/.energy)/.{cs->c,cw->c,cg->c}];
check["equal_speed_closure",mis,(e0/.b->beq)/c^2];
Do[check[row[[1]],FullSimplify[(((mass/.energy)/.{cs->row[[3]]c,cw->c,cg->c})/mis-1)/.z->row[[2]]],row[[4]]],
 {row,{{"unequal_speed_z1/2_cs1/2",1/2,1/2,2/3},{"unequal_speed_z1/2_cs2",1/2,2,-1/6},{"unequal_speed_z0_cs1/2",0,1/2,1},{"unequal_speed_z0_cs2",0,2,-1/4}}}];
intake0=4 Pi rho drop r;ge=(intake0/mis)^2/(4 Pi rho);
check["compactness",ge mis/(r c^2)/.a->2 Pi rho drop^2,1/(1+z)];

(* General-speed compactness, derived independently of equal-speed G. *)
mgen=FullSimplify[mass/.energy];ggen=(intake0/mgen)^2/(4 Pi rho);
kgen=FullSimplify[(ggen mgen/(r c^2))/.a->2 Pi rho drop^2];
check["compactness_general_speeds",kgen,1/(c^2/(3 cs^2)+z c^2/(3 cw^2)+2(1+z)c^2/(3 cg^2))];
check["compactness_energy_identity",kgen,2 a r/(mgen c^2)];
check["compactness_slow_carrier",Limit[kgen/cs^2,cs->0,Assumptions->c>0&&cw>0&&cg>0&&z>=0],3/c^2];
check["compactness_slow_internal",Limit[kgen/cg^2,cg->0,Assumptions->c>0&&cw>0&&cs>0&&z>=0],3/(2(1+z)c^2)];
check["carrier_inertia_fraction_rim_half",(mf/.energy)/mis/.{cs->c,z->1/2},2/9];

check["compactness_rest_energy",kgen,(e0/.b->beq)/((1+z)mgen c^2)];
station=rho qk^2/(8 Pi rk^2)+z a-a(1+z)rk0^2/rk^2;
check["cluster_stationarity",(station rk^2/(a rk0^2))/.a->2 Pi rho drop^2,(qk/(4 Pi drop rk0))^2+z(rk/rk0)^2-1-z];
local=First[Solve[{dq-dr/rk0+pot==0,dq+z dr/rk0==0},{dq,dr}]];
check["cluster_local_intake",dq/.local,-z pot/(1+z)];
deltaQ=4 Pi drop(-z/(1+z))2 ww;ug=-2 a ww;mcluster=2 a(1+z)ss/c^2;
check["cluster_weak_binding",(deltaQ/(4 Pi drop ss))/(ug/(mcluster c^2)),2 z];
(* Relaxed self energies and regulated Coulomb convolution, independently differentiated. *)
ctef=a rk0(2(dq/.local)-(dr/.local)/rk0);
cter=z a(dr/.local);ctei=-a(1+z)(dr/.local);
check["cluster_self_virial_shift",(-ctef-cter+ctei)/3,0];
ctmass=(2 ctef+2 cter+4 ctei)/(3 c^2);
check["cluster_local_self_mass",ctmass,-2 a rk0 pot/c^2];
check["cluster_total_self_mass",ctmass/.pot->2 ww/rk0,2 ug/c^2];
$Assumptions=$Assumptions && Element[{ctx,cty,ctz},Reals] && ctx^2+cty^2+ctz^2>0;
ctv={ctx,cty,ctz};ctd=Sqrt[ctv.ctv];ctconv=-ctd/(8 Pi);
ctlap=Total[D[ctconv,{#,2}]&/@ctv];
check["cluster_green_convolution_poisson",ctlap,-1/(4 Pi ctd)];
ctK=-Table[D[ctconv,ctv[[i]],ctv[[j]]],{i,3},{j,3}];ctn=ctv/ctd;
ctexpected=(IdentityMatrix[3]-Outer[Times,ctn,ctn])/(8 Pi ctd);
tensorcheck[name_,lhs_,rhs_]:=(Print[name,"_operands | computed ",InputForm[lhs]," | comparison ",InputForm[rhs]];check[name,Total[(Factor[#]^2&/@Flatten[lhs-rhs])],0]);
tensorcheck["cluster_cross_gradient_tensor",ctK,ctexpected];
ctu=-rho ctqi ctqj/(4 Pi ctd);ctcross=2 rho ctqi ctqj ctK/c^2;
ctstress=rho ctqi ctqj(2 ctK-IdentityMatrix[3]Tr[ctK]);
tensorcheck["cluster_cross_momentum_tensor",ctcross,ctu(-IdentityMatrix[3]+Outer[Times,ctn,ctn])/c^2];
tensorcheck["cluster_cross_stress_tensor",ctstress,ctu Outer[Times,ctn,ctn]];
cttotal=2 ctu IdentityMatrix[3]/c^2+ctcross;
tensorcheck["cluster_total_inertia_tensor",cttotal,ctu(IdentityMatrix[3]+Outer[Times,ctn,ctn])/c^2];
tensorcheck["cluster_anisotropy_equals_stress",c^2 cttotal-ctu IdentityMatrix[3],ctstress];
(* Only balancing stress is included here; its energy and boost law are extra hypotheses. *)
tensorcheck["cluster_balancing_stress_cancellation",cttotal-ctstress/c^2,ctu IdentityMatrix[3]/c^2];
check["conditional_nordtvedt",D[(1+2 z epsb)/(1+epsb),epsb]/.epsb->0,2 z-1];
background=4 Pi rr^3/(3 ll^3);
check["periodic_background_gauss",D[background,rr],4 Pi rr^2/ll^3];
check["periodic_gradient_factor",1-background,1-4 Pi rr^3/(3 ll^3)];

(* Sensitivity at fixed rest-energy coefficients, derived from sector momenta. *)
mspeed=(mass/.energy)/.{cs->c(1+small ds),cw->c(1+small dw),cg->c(1+small dg)};
speedcoef=FullSimplify[D[mspeed/mis-1,small]/.small->0];
check["speed_linear_sensitivity",speedcoef,-2 ds/(3(1+z))-2 z dw/(3(1+z))-4 dg/3];
check["speed_linear_rim_half",speedcoef/.z->1/2,-4 ds/9-2 dw/9-4 dg/3];
check["speed_common_fractional_change",speedcoef/.{ds->1,dw->1,dg->1},-2];
check["speed_internal_common_fraction",D[speedcoef,dg]/Total[D[speedcoef,#]&/@{ds,dw,dg}],2/3];
check["speed_common_radius_independence",D[intake0/mspeed,r],0];
(* An explicit extra membrane sector for sensitivity only; no baseline run changes. *)
$Assumptions=$Assumptions && ea>0 && ca>0 && sa>=0 && rref>0 && qzero>0 && rbar>0;
deformation=DiagonalMatrix[{h,1,1}];normal={mu,Sqrt[1-mu^2],0};
areaVector=Det[deformation]Transpose[Inverse[deformation]].normal;
areaSq=Expand[areaVector.areaVector];normalXSq=Factor[areaVector[[1]]^2/areaSq];
ga=Sqrt[Factor[areaSq(1-u^2 normalXSq/ca^2)]];
check["membrane_geometric_integrand",ga,Sqrt[h^2(1-mu^2)+(1-u^2/ca^2)mu^2]];
ma=-ea Integrate[FullSimplify[D[ga,{u,2}]/.rest],{mu,0,1}];
shapeArea=-ea Integrate[FullSimplify[D[ga,h]/.rest],{mu,0,1}];
check["membrane_mass",ma,ea/(3 ca^2)];
check["membrane_shape",shapeArea,-2 ea/3];
check["membrane_contracted",-ea Integrate[FullSimplify[ga/.{ca->c,u^2->c^2(1-h^2)}],{mu,0,1}],-ea h];
eplus=a(1+z)r+sa r^2+b/r;bplus=b/.First[Solve[D[eplus,r]==0,b]];
check["membrane_radial_support",bplus/r,a(1+z)r+2 sa r^2];
check["membrane_radial_hessian",D[eplus,{r,2}]/.b->bplus,2 a(1+z)/r+6 sa];
check["membrane_virial_stress",(sf+sr+si+shapeArea)/.ei->ef+er+2 ea,0];
mplus=FullSimplify[((mass+ma)/.{ef->a r,er->a z r,ei->a(1+z)r+2 sa r^2,ea->sa r^2})/.{cs->c,cw->c,cg->c,ca->c}];
check["membrane_total_mass",mplus,(2 a(1+z)r+3 sa r^2)/c^2];
check["membrane_laue_closure",mplus,(eplus/.b->bplus)/c^2];
dmArea=Factor[intake0/mplus];spread=Factor[(dmArea/.r->qzero rref)/(dmArea/.r->rref)-1];
areaCoefficient=Factor[D[spread/.sa->eta a/rref,eta]/.eta->0];
check["area_universality_linear",areaCoefficient,-3(qzero-1)/(2(1+z))];
check["area_universality_no_rim",areaCoefficient/.z->0,-3(qzero-1)/2];
check["area_universality_rim_half",areaCoefficient/.z->1/2,-(qzero-1)];
supportPoly=a(1+z)r^2+2 eta a r^3/rref-a(1+z)rbar^2;
shiftEq=D[supportPoly/.r->rbar+radialShift eta,eta]/.eta->0;
shiftSol=radialShift/.First[Solve[shiftEq==0,radialShift]];
check["area_fixed_support_radius_shift",shiftSol,-rbar^2/((1+z)rref)];
radiusRef=rref+(shiftSol/.rbar->rref)eta;
radiusOther=qzero rref+(shiftSol/.rbar->qzero rref)eta;
dmEta=dmArea/.sa->eta a/rref;
fixedSupportSpread=(dmEta/.r->radiusOther)/(dmEta/.r->radiusRef)-1;
check["area_fixed_support_universality",D[fixedSupportSpread,eta]/.eta->0,areaCoefficient];

(* Exact monopole-mutual two-body potential, with both radii live. *)
mat={{1/(4 Pi r1),x/(4 Pi)},{x/(4 Pi),1/(4 Pi r2)}};
intakes=Factor[Inverse[mat].{drop,drop}];
vraw=rho drop Total[intakes]/2+ss(r1+r2)+b1/r1+b2/r2;
check["potential_radius1",D[vraw,r1],rho intakes[[1]]^2/(8 Pi r1^2)+ss-b1/r1^2];
check["potential_radius2",D[vraw,r2],rho intakes[[2]]^2/(8 Pi r2^2)+ss-b2/r2^2];
check["potential_force",-x^2 D[vraw,x],rho intakes[[1]]intakes[[2]]x^2/(4 Pi)];
vpot=Factor[vraw/.{rho->a/(2 Pi drop^2),ss->a z,b1->a(1+z)p^2,b2->a(1+z)q^2}];
grad=D[vpot,#]&/@{r1,r2};trial={r1->p+h1 x,r2->q+h2 x};
grad1=(D[#/.trial,x]/.x->0)&/@grad;
sol=First[Solve[Thread[grad1==0],{h1,h2}]];
Print["live_radius_first_order | gradients ",InputForm[grad1]," | solution ",InputForm[sol]];
check["radius1_first_order",h1/.sol,p q/(1+z)];check["radius2_first_order",h2/.sol,p q/(1+z)];
live=trial/.sol;trial2={r1->(r1/.live)+g1 x^2,r2->(r2/.live)+g2 x^2};
grad2=((D[#/.trial2,{x,2}]/.x->0)/2)&/@grad;
sol2=First[Solve[Thread[grad2==0],{g1,g2}]];
Print["live_radius_second_order | gradients ",InputForm[grad2]," | solution ",InputForm[sol2]];
live2=trial2/.sol2;
Do[check["stationarity_through_x2_"<>ToString[i],tay[grad[[i]]/.live2,x,2],0],{i,2}];
ftotal=-x^2 tay[D[vpot/.live2,x],x,2];fpartial=-x^2 tay[D[vpot,x]/.live2,x,2];
check["envelope_through_x4",ftotal,fpartial];
qt=Total[intakes];qinf=qt/.{r1->p,r2->q,x->0};
qfrac=tay[(qt/.live)/qinf-1,x,1];
ub=tay[(vpot/.live)-(vpot/.{r1->p,r2->q,x->0}),x,1];msum=2 a(1+z)(p+q)/c^2;
check["binding_energy",ub,-2 a p q x];check["binding_source_ratio",Cancel[qfrac/(ub/(msum c^2))],2 z];
force=-x^2 D[vpot,x];fzero=2 a p q x^2;
check["force_shielding",tay[(force/fzero)/.live,x,1],1-z(p+q)x/(1+z)];
check["held_width_shielding",tay[(force/fzero)/.{r1->p,r2->q},x,1],1-(p+q)x];
qp=-x^2 tay[D[qt/.live2,x],x,0];
check["intake_derivative_signed",qp,8 Pi drop p q z x^2/(1+z)];
gamma=rho qp^2/(4 Pi c);m1=2 a(1+z)p/c^2;m2=2 a(1+z)q/c^2;
ratio=gamma/(m1 m2/(m1+m2)v x)/.a->2 Pi rho drop^2;
check["monopole_kepler",ratio/.x->(1+z)v^2/(c^2(p+q)),4 z^2 p q/(p+q)^2(v/c)^5];
zero={z->0,r1->p/(1-q x),r2->q/(1-p x)};
Do[check["no_rim_stationarity"<>ToString[i],grad[[i]]/.zero,0];
 check["no_rim_intake"<>ToString[i],intakes[[i]]/.zero,4 Pi drop {p,q}[[i]]],{i,2}];
(* Implicit retarded-time differentiation on BOTH observer sides. *)
Do[
 suffix=If[side==1,"plus","minus"];
 xs=-vel tau+acc tau^2/2;vr=vel-acc tau;
 retard=cs tau-side(xo-xs);taux=Factor[-D[retard,xo]/D[retard,tau]];
 phi=qq/(4 Pi cs tau(1-side vr/cs));ff=-D[phi,tau]taux;
 xonow=xo/.First[Solve[retard==0,xo]];dnow=side xonow;
 ratioLW=Factor[(ff 4 Pi xo^2/(side qq))/.xo->xonow];
 lw=Factor[ratioLW/.{vel->beta cs,acc->eps cs/tau}];
 Print["lw_implicit_",suffix," | retardation ",InputForm[retard]," | delay_gradient ",InputForm[taux]," | force ",InputForm[ff]," | derived_ratio ",InputForm[lw]];
 expected=(1-side beta+side eps/2)^2(1-side beta+2 side eps)/(1-side beta+side eps)^3;
 check["lw_retarded_ratio_"<>suffix,lw,expected];
 check["lw_uniform_velocity_"<>suffix,lw/.eps->0,1];
 check["lw_velocity_quadratic_"<>suffix,D[lw/.eps->0,{beta,2}],0];
 nowmap=Factor[(acc dnow/cs^2)/.{vel->beta cs,acc->eps cs/tau}];
 invtrial=k1 enow+k2 enow^2;invpoly=tay[(nowmap/.eps->invtrial)-enow,enow,2];
 invsol=First[Solve[Table[Coefficient[Expand[invpoly],enow,j]==0,{j,1,2}],{k1,k2}]];
 inv=invtrial/.invsol;
 check["lw_separation_inverse_"<>suffix,tay[nowmap/.eps->inv,enow,2],enow];
 nowseries=tay[lw/.eps->inv,enow,2];
 Print["lw_current_separation_series_",suffix," | enow=a*dnow/cs^2, signed acceleration | ",InputForm[nowseries]];
 check["lw_current_linear_"<>suffix,Coefficient[Expand[nowseries],enow,1],0];
 check["lw_current_quadratic_"<>suffix,Coefficient[Expand[nowseries],enow,2],-3/(4(1-side beta)^4)],
 {side,{1,-1}}];
(* Supplied rank-one continuum Green shift; no Madelung evaluation or fit. *)
matShift=mat-xi ell/(4 Pi)ConstantArray[1,{2,2}];
shiftintake=Factor[Inverse[matShift].{drop,drop}];
staticratio=Factor[Times@@shiftintake/(Times@@intakes)];
coefficient=Factor[D[staticratio,ell]/.ell->0];
check["static_rank_one_coefficient",coefficient,2 xi(r1+r2-2 r1 r2 x)/(1-r1 r2 x^2)];
check["static_distant_coefficient",coefficient/.{r1->1,r2->4,x->0},10 xi];
mzero=rho qq^2/(6 Pi^2 cs^2)Integrate[Exp[-sigma^2 k^2],{k,0,Infinity},Assumptions->sigma>0];
check["outgoing_zero_frequency_mass",mzero/.sigma->r/Sqrt[Pi],2(rho qq^2/(8 Pi r))/(3 cs^2)];

(* Resource arithmetic: counts and allocation extrapolation, no trajectory. *)
ii=Integrate[k^2 Exp[-sigma^2 k^2]/(k^2+kap^2),{k,0,Infinity},Assumptions->sigma>0&&kap>0];
ic=Sqrt[Pi]/(2 sigma)-Pi kap Exp[kap^2 sigma^2]Erfc[kap sigma]/2;
check["impedance_imaginary_axis_integral",ii,ic];
oc=ComplexExpand[ic/.kap->-I om/cs,TargetFunctions->{Re,Im}];
zz=om sigma/cs;dawson=Sqrt[Pi]Exp[-zz^2]Erfi[zz]/2;
check["impedance_dawson_real",FullSimplify[ComplexExpand[Re[oc]],Assumptions->sigma>0&&om>0&&cs>0],Sqrt[Pi]/(2 sigma)(1-2 zz dawson)];
check["impedance_damping_residue",FullSimplify[ComplexExpand[Im[oc]],Assumptions->sigma>0&&om>0&&cs>0]rho qq^2 om/(6 Pi^2 cs^2),rho qq^2 om^2 Exp[-zz^2]/(12 Pi cs^3)];
(* Local quadratic periodic background; not the complete evolving self field. *)
bgtrial=bgcoef(bgx^2+bgy^2+bgz^2);
bglap=Total[D[bgtrial,{#,2}]&/@{bgx,bgy,bgz}];
bgsolution=bgcoef/.First[Solve[-bglap==-bgq/bgL^3,bgcoef]];
check["probe_background_potential_coefficient",bgsolution,bgq/(6 bgL^3)];
bgphi=bgtrial/.bgcoef->bgsolution;
check["probe_background_poisson",-Total[D[bgphi,{#,2}]&/@{bgx,bgy,bgz}],-bgq/bgL^3];
bgforce=(bgD D[bgphi,bgx])/.bgq->bgD/bgrho;
check["probe_background_force",bgforce,bgD^2 bgx/(3 bgrho bgL^3)];
bgmass=bgD^2/(12 Pi bgrho bgR bgcs^2);bgshift=Factor[-bgforce/(bgmass bgacc)];
check["probe_background_mass_shift",bgshift,-4 Pi bgR bgcs^2 bgx/(bgL^3 bgacc)];
(* For pure harmonic motion a=-omega^2 X, hence a positive apparent-mass shift. *)
check["probe_background_harmonic_shift",bgshift/.bgacc->-bgom^2 bgx,4 Pi bgR bgcs^2/(bgom^2 bgL^3)];
(* Intake response, differentiating the exact angular kernel before integration. *)
kvkernel=gf/.{h->1,cs->c,u->kvbeta c};
kvjrules={kvj[0]->Integrate[kvkernel/.kvbeta->0,{mu,0,1}],
 Derivative[1][kvj][0]->Integrate[D[kvkernel,kvbeta]/.kvbeta->0,{mu,0,1}],
 Derivative[2][kvj][0]->Integrate[D[kvkernel,{kvbeta,2}]/.kvbeta->0,{mu,0,1}]};
kvfixed=((D[1/kvj[kvbeta],{kvbeta,2}]/.kvbeta->0)/.kvjrules)/2;
check["intake_fixed_beta2",kvfixed,-1/3];
check["intake_kappa_fixed",2 kvfixed,-2/3];
check["intake_contracted_exact",1/jc,h];
kvcontractB=b/.First[Solve[D[-e0 h,r]==0,b]];
check["intake_contracted_radius_independent",kvcontractB,beq];
kvcontract=D[Sqrt[1-kvbeta^2],{kvbeta,2}]/.kvbeta->0;
check["intake_kappa_contracted",kvcontract,-1];
kvMfree=(mass/.{ef->a r,er->z a r,ei->b/r})/.{cs->c,cw->c,cg->c};
kvL=-e0+kvMfree c^2 kvbeta^2/2;kvR=kvR0(1+kvr kvbeta^2);
kvstat=D[kvL,r]/.{b->a(1+z)kvR0^2,r->kvR};
kvsol=kvr/.First[Solve[(D[kvstat,{kvbeta,2}]/.kvbeta->0)==0,kvr]];
check["intake_relaxed_radius_beta2",kvsol,-1/6];
kvqrel=(kvR/kvR0)/kvj[kvbeta];
kvrel=(((D[kvqrel,{kvbeta,2}]/.kvbeta->0)/.kvjrules)/.kvr->kvsol)/2;
check["intake_relaxed_beta2",kvrel,-1/2];
check["intake_kappa_relaxed",2 kvrel,-1];
kvsource=kappa(kvM1 kvv1^2+kvM2 kvv2^2)/(2(kvM1+kvM2)c^2);
check["intake_common_kinetic_weight",kvsource,kappa(kvM1 kvv1^2/2+kvM2 kvv2^2/2)/((kvM1+kvM2)c^2)];
kvqorb=(2 z kvU+kappa(kvOrb-kvU))/kvMc2;kvcoef=D[kvqorb,kvU]kvMc2;
check["intake_eccentric_monopole_derivative",kvcoef,2 z-kappa];
check["intake_eccentric_monopole_square",kvcoef^2,(2 z-kappa)^2];
check["intake_quasistatic_monopole_limit",kvcoef^2/.kappa->0,4 z^2];
check["intake_negative_kappa_nonvanishing",(kvcoef^2-kappa^2)/.kappa->-kveta,4 z(z+kveta)];
(* Ebal's source weight and the inertial energy law are explicit premises. *)
kvMG=1+kveps(2 z kvU+kappa kvEb)/kvMc2;kvMI=1+kveps(kvU+kvEb)/kvMc2;
kvlinear=D[kvMG/kvMI-1,kveps]/.kveps->0;
check["intake_general_bound_mass_ratio",kvlinear,((2 z-1)kvU+(kappa-1)kvEb)/kvMc2];
check["intake_zero_balancing_energy",(kvlinear/.kvEb->0)kvMc2/kvU,2 z-1];
check["intake_energy_tracking_balance",(kvlinear/.kappa->1)kvMc2/kvU,2 z-1];
kvvirial=Factor[(kvlinear/.kvEb->-kvU/2)kvMc2/kvU];
check["intake_kinetic_nordtvedt",kvvirial,2 z-(1+kappa)/2];
kvheldweight=Cancel[(tay[(qt/qinf)/.{r1->p,r2->q},x,1]-1)/(ub/(msum c^2))];
kvheldeta=kvheldweight-(1+2 kvfixed)/2;
check["intake_held_kinetic_expression",kvheldeta,2 z+11/6];
check["intake_held_kinetic_positive",Boole[FullSimplify[kvheldeta>0,Assumptions->z>=0]],1];
check["intake_kinetic_root_relaxed",z/.First[Solve[(kvvirial/.kappa->-1)==0,z]],0];
check["intake_tracking_joint_eta",kvvirial/.{kappa->1,z->1/2},0];
check["intake_tracking_joint_monopole",kvcoef^2/.{kappa->1,z->1/2},0];
check["intake_internal_energy_composition",D[kvlinear,kvEb],(kappa-1)/kvMc2];
kvheldq=tay[(qt/qinf)/.{r1->p,r2->q},x,1]-1;
check["intake_held_binding_source_weight",Cancel[kvheldq/(ub/(msum c^2))],2(1+z)];
kvbg=(-bgforce/(kvReM bgacc))/.bgacc->-bgom^2 bgx;
check["probe_background_relative_reactive_mass",kvbg,4 Pi bgR bgcs^2 bgmass/(bgom^2 bgL^3 kvReM)];
Get[FileNameJoin[{DirectoryName[$InputFileName],"derivation_steps.wl"}]];
boxconfig=Import[FileNameJoin[{DirectoryName[$InputFileName],"..","evidence","software","stage1_solver","tools","zero_pn_effective_wave_configs","z05_d40_box384.json"}],"RawJSON"];
nold=boxconfig["N"];nnew=BitOr[Floor[1920/(3/4)],1];
modeRatio=nnew^3/nold^3;scaledCapTiB=28 modeRatio/1024;
Print["periodic_allocation_scaling | baseline_L ",boxconfig["L"]," | baseline_N ",nold," | baseline_modes ",nold^3," | proposed_L 1920 | proposed_N ",nnew," | proposed_modes ",nnew^3," | mode_ratio_exact ",InputForm[modeRatio]," | mode_ratio_decimal ",InputForm[N[modeRatio,17]]," | baseline_cap_gib 28 | scaled_cap_tib ",InputForm[N[scaledCapTiB,17]]," | Cap scaling only, not measured peak memory; proposed grid is not run."];

Print["SUMMARY_JSON ",ExportString[<|"equalities_checked"->count,"check_names"->names,"new_trajectories"->0,"scope"->"Author algebra reproduction; no microscopic derivation or formal review"|>,"RawJSON","Compact"->True]];
