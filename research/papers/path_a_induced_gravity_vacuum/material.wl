(* In normal coordinates at a rest event the Christoffel symbols vanish.
   Normalization is imposed before differentiating the stress tensor. *)
metric = DiagonalMatrix[{1,-1,-1,-1}];
vel = {vx,vy,vz}; vars = Join[{rv,rp},vel];
rest = Thread[vel -> {0,0,0}];
uu = Prepend[vel,Sqrt[1+vel.vel]];
project[u_,factor_:1] := IdentityMatrix[4]-factor Outer[Times,metric.u,u];
stress[sign_] := (1+w)rp Outer[Times,uu,uu]+(sign rv-w rp)metric;
jacobian[expr_,xs_] := Table[D[expr[[i]],xs[[j]]],{i,Length[expr]},{j,Length[xs]}];
(* Use total divergence, then eliminate the vacuum time derivative with its law.
   Upper spatial row is the upper-index momentum equation. *)
symbols[sign_] := Module[{tt=stress[sign],density,flux,jt,jx,src},
 density=Join[{rv,tt[[1,1]]-sign rv},Rest[tt[[1]]]];
 flux=Join[{0,tt[[2,1]]},Rest[tt[[2]]]];
 jt=(jacobian[density,vars]/.rest)/.rp->b/(1+w);
 jx=(jacobian[flux,vars]/.rest)/.rp->b/(1+w);
 src=jacobian[{eta rv,-sign eta rv,0,0,0},vars];
 {jt,jx,src}];
symbolLong[sign_] := Module[{a0,ax,source},
 {a0,ax,source}=symbols[sign];
 ((s a0+I k ax+source)[[1;;3,1;;3]]).DiagonalMatrix[{1,1,1/b}]];
(* Full lower-index divergence and projector, evaluated for arbitrary jets. *)
lowerForce[sign_] := Module[{tt=stress[sign],jets,div,proj},
 jets=Array[deriv,{4,5}];
 div=Table[Total[Flatten[Table[(D[tt[[mu,nu]],vars[[l]]]/.rest) jets[[mu,l]],{mu,4},{l,5}]]],{nu,4}];
 proj=Expand[(project[uu]/.rest).metric.div];
 Factor[-(1+w)rp (deriv[1,3]/.First[Solve[proj[[2]]==0,deriv[1,3]]]) /.
    {deriv[2,1]->rvx,deriv[2,2]->prx/w}]];
(* Routhian at fixed canonical momentum, with vacuum subtraction at q0. *)
reduced[coupling_,leg_:1] := Module[{lag,stat,zero},
 lag=c X+X^2+coupling q-xi(q-qmin)^2/2+leg mu q-delta;
 stat=First[Solve[D[lag,q]==0,q]];
 zero=mu qz-xi(qz-qmin)^2/2;
 Factor[(lag/.stat)-zero /. qmin->qz-mu/xi]];
(* Integrate the polynomial weight against exp[-u(1-v²)/4] using a
   polynomial primitive plus the master integral. Both endpoints are kept. *)
angular[weight_] := Module[{primitive=al v+be v^3,coeff},
 coeff=First[Solve[Thread[CoefficientList[Expand[aa+D[primitive,v]+u v primitive/2-weight],v]==0],{aa,al,be}]];
 Factor[(aa f+(primitive/.v->1))/.coeff]];
weights={v^4/24,(x-1/4)^2/2+(x-1/4)v^2/4+5v^4/288,
 v^2/4-v^4/6,v^2/24-5v^4/72,1/4-v^2/2+v^4/12,-1/48+v^2/24+5v^4/144};

length={0,1,0,0};time={0,0,1,0};mass={1,0,0,0};charge={0,0,0,1};
speed=length-time;newton=3length-mass-2time;planck=mass+2length-time;
energy=mass-length-2time;density=mass-3length;
field={1/2,1/2,-1,0};compress={-1,5,-2,0};coupling={-1,3,0,0};phaseCoupling={-1/2,3/2,-1,0};
dimensionTerms[r_:2,zp_:4,order_:2,sq_:2,includeX_:1,includeField_:1] :=
 {4speed-newton-r length,planck+speed-zp length,order field-2length,compress+sq density,coupling+includeX energy+density,phaseCoupling+includeField field+density};
