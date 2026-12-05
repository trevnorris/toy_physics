root=DirectoryName[$InputFileName];
values=<||>;
emit[key_,value_]:=AssociateTo[values,key->ToString[Factor[value],InputForm]];
weights={v^4/24,(xi-1/4)^2/2+(xi-1/4)v^2/4+5v^4/288,
 v^2/4-v^4/6,v^2/24-5v^4/72,1/4-v^2/2+v^4/12,-1/48+v^2/24+5v^4/144};
(* Find the exact derivative under the angular integral and evaluate its endpoints. *)
angular[p_]:=Module[{primitive=a v+b v^3,rule},
 rule=First[Solve[Thread[CoefficientList[Expand[d+D[primitive,v]+u v primitive/2-p],v]==0],{d,a,b}]];
 (d f+(primitive/.v->1)-(primitive/.v->0))/.rule];
form=angular /@ weights;
infra=Integrate[#,{v,0,1}]& /@ weights;
Do[emit["angular"<>ToString[i-1],form[[i]]];emit["infrared"<>ToString[i-1],infra[[i]]],{i,6}];
(* Integrate by parts before applying the Frullani log to exponential differences. *)
frullani[poly_] := -Sum[Coefficient[poly,y,k] Log[k],{k,1,Exponent[poly,y]}];
logD[p_]:=-y D[p,y];
Do[win=Expand[(1-y)^n];e1=frullani[Expand[logD[win]]];
 emit["ein"<>ToString[n],e1];
 emit["moment2_"<>ToString[n],logD[logD[win]]/.y->1];
 emit["small"<>ToString[n],SeriesCoefficient[(1-Exp[-x])^n,{x,0,n}]];
 Do[einstein=e1 (pop[[1]]/6+(pop[[2]]/3-2pop[[3]]/3)/20^2);
    match=First[Solve[1/(16Pi)==lambda2 einstein/(32Pi^2),lambda2]];
    emit["gravity_"<>ToString[pop[[1]]]<>"_"<>ToString[n],lambda2/.match],{pop,{{5,0,1},{4,1,1},{10,1,1}}}];
 contributions={scalars,1,1}.({1/6,1/3,-2/3} {1,1/20,1/20}^2);
 newtonMatch=1/(16 Pi)==lambda2 e1 contributions/(32 Pi^2);
 scaleSquared=lambda2/.First[Solve[newtonMatch,lambda2]];
 Do[emit["species_scale_"<>ToString[count]<>"_"<>ToString[n],
         Sqrt[scaleSquared/.scalars->count]],{count,{20,50,100}}];
 crossing=scalars/.First[Solve[newtonMatch/.lambda2->1,scalars]];
 emit["species_crossing_"<>ToString[n],crossing];
 emit["species_first_"<>ToString[n],Floor[crossing]+1],{n,{2,3}}];
n3=Expand[logD[logD[(1-y)^3]]]; integral=frullani[n3]/2;
emit["vacuum_integral",integral];emit["vacuum_log",-2integral];
pv=y^0+b1 y^2+b2 y^4+b3 y^6;
sol=First[Solve[{pv==0,logD[pv]==0,logD[logD[pv]]==0}/.y->1,{b1,b2,b3}]];
emit["pv_rescaling",(pv/.sol)-(1-y^2)^3];emit["fault_pv_scale",(pv/.sol)-(1-y)^3];
kernels={z(A/2+z cc),z(-A+6z bb)};
res=Limit[z/#,z->0]& /@ kernels;emit["residue2",res[[1]]];emit["residue0",res[[2]]];
(* Form the cut density from H on the upper lip and project its Laplace transform. *)
dens=FullSimplify[{Im[A/2+s h cw I Pi],Im[-A+6s h cr I Pi]}/(Pi s) res^2,Element[{A,s,h,cw,cr},Reals]];
dR=dens Integrate[2 x Exp[-r x],{x,0,Infinity},Assumptions->r>0];
{ph,ps}=A {{2,1},{1,-1}}.(res+t dR)/3;
wrong=A {1,1}.(res+t dR)/3;
emit["slip_coefficient",-SeriesCoefficient[ps/ph,{t,0,1}] A r^2/h];
emit["fault_projector",SeriesCoefficient[(wrong-ps)/ph,{t,0,1}] A r^2/h];
emit["mix_weight",({4,1,1}.(8infra[[{1,3,5}]]+24infra[[{2,4,6}]]))/.xi->0];
emit["fault_contact",Integrate[(weights[[5]]-1/4),{v,0,1}]-infra[[5]]];
emit["planck_ratio",((hbar c/(32Pi^2))/(c^4/(16Pi g)))/(hbar g/c^3)];
emit["levinson",Integrate[-2/(Pi(1+x^2)),{x,0,Infinity}]];
(* With k=j tan(theta), the normalized Gaussian resolvent satisfies
   F'(a)-F(a)=-1/Sqrt[Pi a], F(0)=1. Integrate after multiplying by Exp[-a]. *)
heat=Integrate[Exp[-t]/Sqrt[Pi t],{t,0,j^2 s},Assumptions->s>0&&j>0];
emit["well",heat];emit["well_small",Limit[heat/Sqrt[s],s->0,Direction->"FromAbove",Assumptions->j>0]];
emit["well_ein",FullSimplify[2 Integrate[(1-Exp[-x])^2/x^(3/2),{x,0,Infinity}]/(2Sqrt[Pi])]];
emit["fault_missing_continuum",1-Limit[heat,s->0,Assumptions->j>0]];
(* Separate the contact terms from J3 directly in the sharp scalar Hessian. *)
sharpIntegrand=Expand[z^2 (form[[1]]/.u->-s z)/s];
emit["sharp_constant",Simplify[z/12+Integrate[sharpIntegrand/.f->0,{s,1,Infinity}]]];
(* s=1+v/(-z) on the descending endpoint ray; exp(sz/4) supplies exp(-v/4). *)
emit["sharp_endpoint",-(Coefficient[sharpIntegrand,f]/.s->1) Sqrt[Pi] Integrate[Exp[-v/4],{v,0,Infinity}]];
rel[k_]:=Product[(2i-1)/(2L+2i+1),{i,1,k}];
moment=Total[Table[Coefficient[Expand[weights[[2]]],v,2k] rel[k],{k,0,2}]];
center=xi/.First[Solve[D[moment,xi]==0,xi]];
emit["scalar_center",center];emit["scalar_min",moment/.xi->center];
emit["well_coefficient",2 kappa Sum[j,{j,1,nu}]/Sqrt[Pi]];
(* Balance the z^(−3/2) endpoint with a constant and wind its exponential. *)
emit["sharp_drift",a/.First[Solve[a/4-3/2==0,a]]];
emit["sharp_frequency",ComplexExpand[Im[Sqrt[4 (2Pi I)]]]];
{mass,len,time,charge}=IdentityMatrix[4];speed=len-time;newton=3len-mass-2time;
aa=4speed-newton;hh=mass+2len-time+speed;den=mass-len-2time;
vectors={aa-2len-den,hh-4len-den,hh-2len-aa,hh-3len-aa};
Do[emit[If[i==4,"fault_dim","dim"]<>"_"<>ToString[i-1]<>"_"<>ToString[k-1],vectors[[i,k]]],{i,4},{k,4}];
(* Hessian with respect to the ten symmetric source amplitudes.
   Set Q along the time axis before reducing to the spatial block. *)
amps=Array[amp,10];pairs=Flatten[Table[{i,j},{i,4},{j,i,4}],1];
pert=ConstantArray[0,{4,4}];
Do[{i,j}=pairs[[k]];pert[[i,j]]=amps[[k]];pert[[j,i]]=amps[[k]],{k,10}];
block=pert[[2;;4,2;;4]];tr2=Tr[block.block];trsq=Tr[block]^2;
Do[lag=({1/6-xi,1/3,-2/3}[[k]] u (trsq-tr2)/2+
 u^2(form[[2k-1]](tr2-trsq/3)+2form[[2k]]trsq))/2;
 Do[emit["tensor_"<>{"scalar","Dirac","Maxwell"}[[k]]<>"_"<>ToString[i-1]<>"_"<>ToString[j-1],
 D[lag,amps[[i]],amps[[j]]]],{i,10},{j,10}],{k,3}];
Export[FileNameJoin[{root,"results","wolfram.json"}],<|"objects"->values,"kernel_messages"->Length[$MessageList]|>,"RawJSON"];
If[Length[$MessageList]>0,Exit[2],Exit[0]];
