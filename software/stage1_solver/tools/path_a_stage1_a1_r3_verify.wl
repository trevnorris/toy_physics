(* Independent arbitrary-precision weighted Galerkin spectra and KK moments. *)
ClearAll["Global`*"];
out=Last[$ScriptCommandLine];objects=<||>;
enc[x_Association]:=Association[KeyValueMap[#1->enc[#2]&,x]];
enc[x_List]:=enc/@x;enc[x_String]:=x;enc[x_]:=ToString[x,InputForm];
emit[key_,value_]:=Module[{row=enc[value]},AssociateTo[objects,{key->row}];Export[out,objects,"RawJSON"];Print[ExportString[<|"key"->key,"value"->row|>,"RawJSON","Compact"->True]]];
nodes=Sort[x/.NSolve[LegendreP[12,x]==0,x,WorkingPrecision->80]];
weights=2/((1-#^2) (D[LegendreP[12,x],x]/.x->#)^2)& /@ nodes;
emit["quadrature",<|"nodes"->nodes,"weights"->weights,"weight_sum"->Total[weights],"precision"->80|>];
Do[
 aa=eps/(1+eps);yc=N[ArcSinh[1/Sqrt[aa]],80];
 Do[
  h=2 yc/elements;stiff=ConstantArray[0,{elements+1,elements+1}];mass=stiff;
  Do[
   yy=-yc+h (cell-1/2)+h nodes/2;
   prof=((1-aa Sinh[#]^2)/(1+aa Sinh[#]^2))^2& /@ yy;
   weighted=h weights prof/2;left=(1-nodes)/2;right=(1+nodes)/2;
   kval=Total[weighted]/h^2;
   stiff[[cell,cell]]+=kval;stiff[[cell+1,cell+1]]+=kval;
   stiff[[cell,cell+1]]-=kval;stiff[[cell+1,cell]]-=kval;
   mass[[cell,cell]]+=Total[weighted left^2];mass[[cell+1,cell+1]]+=Total[weighted right^2];
   cross=Total[weighted left right];mass[[cell,cell+1]]+=cross;mass[[cell+1,cell]]+=cross,
  {cell,elements}];
  eigen=Sort[Eigenvalues[{stiff,mass}]];
  emit["spectrum_eps"<>ToString[eps,InputForm]<>"_N"<>ToString[elements],<|"epsilon"->eps,"elements"->elements,"y_c"->yc,"first_eigenvalues"->Take[eigen,11],"all_eigenvalues"->eigen,"constant_mode_stiffness_residual"->stiff.ConstantArray[1,elements+1]|>];
  smoothMoment=2 Log[2]+Total[(# Log[#]-2 (# +1) Log[# +1]+(# +2) Log[# +2])& /@ Rest[eigen]];
  sharpMoment=1+Total[(Exp[-#]-# ExpIntegralE[1,#])& /@ Rest[eigen]];
  emit["moments_eps"<>ToString[eps,InputForm]<>"_N"<>ToString[elements],<|"smooth_full_finite_Galerkin_sum"->smoothMoment,"sharp_full_finite_Galerkin_sum"->sharpMoment,"zero_mode"->"Exact supplied constant mode evaluated separately after retaining the raw numerical eigenvalue","variational_scope"->"Finite conforming Galerkin sum gives a lower estimate of the positive complete-trace moment; omitted continuum modes are not set to zero"|>],
 {elements,{64,128,256}}],
{eps,{1/10,1/100,1/1000}}];
(* Independent explicit constants in the sharp scalar Rouche estimate. *)
rmax=2/5;dlow=1/4-(3/2)/(500-rmax);dhigh=1/4+(3/2)/(500-rmax);
lower=200 (dlow-dhigh^2 rmax Exp[dhigh rmax]/2)/4;
expUpper=Exp[dhigh rmax] 14 Sqrt[2]/(4 (9/10-2 rmax/500));algUpper=2^(7/4)/(6 (1-rmax/500));
emit["sharp_scalar_Rouche_constants",<|"y_times_lower_abs_L"->N[lower,70],"y_times_upper_remainder"->N[expUpper+algUpper,70],"difference"->N[lower-expUpper-algUpper,70],"domain"->"y>=500, 0<x<y/10, disk radius=200/y"|>];
messages=$MessageList;emit["kernel_messages",<|"count"->Length[messages],"messages"->messages|>];If[Length[messages]>0,Exit[2]];
