(* Four independent checks, all on the physical sheet. *)
ClearAll["Global`*"];
dst = Last[$ScriptCommandLine];
If[FileExistsQ[dst], Exit[4]];
stream = OpenWrite[dst];
emit[tag_, fields_] := Module[{row},
  row = ExportString[<|"object" -> tag, "value" -> fields|>, "RawJSON", "Compact" -> True];
  WriteString[stream, row, "\n"]; Print[row]
];
form[value_] := ToString[value, InputForm];
scalarR[x_] := {(x-1/4)^2/2, (x-1/4)/4, 5/288};
weights = {{0,0,1/24}, scalarR[x], {0,1/4,-1/6}, {0,1/24,-5/72},
           {1/4,-1/2,1/12}, {-1/48,1/24,5/144}};
mom2 = 2(1-f)/u;
angular = {f, mom2, 2(1-3mom2)/u};
bv = {(6f+u-6)/(12u^2),
      (144f u^2 x^2-72f u^2 x+9f u^2-144f u x+36f u+60f+144u x-26u-60)/(288u^2),
      -(3f u+12f-u-12)/(6u^2), -(3f u+30f+2u-30)/(36u^2),
      (3f u^2+12f u+12f-10u-12)/(12u^2), -(3f u^2+12f u-60f-22u+60)/(144u^2)};
emit["BV_residuals", <|"order" -> {"scalar FW","scalar FR","Dirac FW","Dirac FR","Maxwell+ghosts FW","Maxwell+ghosts FR"},
                        "six" -> (Factor /@ (weights.angular-bv))|>];

moment = scalarR[x].{1,1/(2n+3),3/((2n+3)(2n+5))};
location = x /. First[Solve[D[moment,x]==0,x]];
minimum = Factor[moment /. x->location];
emit["scalaron", <|"minimizer"->form[Factor[location]], "minimum"->form[minimum],
                    "squareRemainder"->Factor[moment-(x-location)^2/2-minimum]|>];

(* The arctangent primitive also fixes the integration constant at k=0. *)
primitive = 4j y/(Pi (y^2-j^2)) (ArcTan[k/j]/j-ArcTan[k/y]/y);
integrand = 4j y/(Pi (k^2+j^2) (k^2+y^2));
endpoint = Limit[ArcTan[k/d]/d,k->Infinity,Assumptions->d>0];
integral = Factor[4j y/(Pi (y^2-j^2)) ((endpoint /. d->j)-(endpoint /. d->y))-(primitive /. k->0)];
emit["continuum_log", <|"primitiveResidual"->Factor[D[primitive,k]-integrand],
     "derivative"->form[integral], "residual"->Factor[integral-D[2Log[j+y],y]],
     "diagonalByContinuity"->form[integral /. y->j]|>];

(* Integrals of v^(2l) Log[d-z(1-v^2)/4] on 0 <= v <= 1. *)
moments[0,z_] := Table[(Log[-z]-2 Sum[1/(2s+1),{s,0,l}])/(2l+1),{l,0,2}];
moments[d_,z_] := Module[{b=Sqrt[1-4d/z], integralLog},
  integralLog=Log[-z/d]+2Log[(1+b)/2];
  Table[(Log[d]+b^(2l+1)integralLog-2 Sum[b^(2s)/(2(l-s)+1),{s,0,l}])/(2l+1),{l,0,2}]
];
value[t_] := form[N[t,58]];
pair[t_] := {value[Re[t]],value[Im[t]]};
spot[name_, coupling_, modes_] := Module[{z=N[2+3I,90],a=0,curvature={0,0},d,w,logs,h},
  Do[d=mass+j; w=(-1)^j Binomial[2,j];
     If[d!=0,a+=w (1/6-coupling)d Log[N[d,90]]];
     logs=moments[d,z]; curvature-=w {weights[[1]].logs,scalarR[coupling].logs},
     {mass,modes},{j,0,2}];
  h={a/2+z curvature[[1]],-a+6z curvature[[2]]};
  emit["independent_spot",<|"case"->name,"n"->2,"xi"->form[coupling],"massesSquared"->(form /@ modes),
       "z"->{2,3},"A"->value[a],"H"->(pair /@ h)|>]
];
spectrum=Import["research/pde_ledger_v3/_measurements/path_a_stage1_a1_data/r3_spectrum.json","Text"];
block=First[StringSplit[Last[StringSplit[Last[StringSplit[spectrum,"\"eps_0.1_FEM_1024\"",2]],
                                          "\"lambda_over_kappa2\": [",2]],"]",2]];
decimal[t_] := With[{digits=StringSplit[StringTrim[t],"."]},
  FromDigits[First[digits]]+FromDigits[Last[digits]]/10^StringLength[Last[digits]]];
spot["heavy",1/12,{4}];
spot["bilayer",0,Prepend[decimal /@ Take[Rest[StringSplit[block,","]],4],0]];
messages=$MessageList;
emit["kernel_messages",<|"count"->Length[messages],"messages"->form[messages]|>];
Close[stream];
If[Length[messages]>0,Exit[2]];
