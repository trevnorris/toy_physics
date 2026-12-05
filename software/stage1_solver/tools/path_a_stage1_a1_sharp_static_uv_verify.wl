ClearAll["Global`*"];
out=Last[$ScriptCommandLine];objects=<||>;
enc[x_Association]:=Association[KeyValueMap[#1->enc[#2]&,x]];
enc[x_List]:=enc/@x;enc[x_String]:=x;enc[x_]:=ToString[x,InputForm];
emit[key_,value_]:=Module[{row=enc[value]},AssociateTo[objects,{key->row}];Export[out,objects,"RawJSON"];Print[ExportString[<|"key"->key,"value"->row|>,"RawJSON","Compact"->True]]];
order=28;qmin=1024;wp=100;
preparations={{"Pop-S0_m0",0,0},{"Pop-S0_m0.01",1/100,0},{"Pop-S0_m0.1",1/10,0},{"Pop-S0_m0.5",1/2,0},{"Pop-Sxi_xi-1over2_m0",0,-1/2},{"Pop-Sxi_xi-1over2_m0.1",1/10,-1/2}};
coefficients=Table[Table[FullSimplify[(D[(1-y)^(ell-1/2),{y,n}]/n!)/.y->0],{n,0,order+1}],{ell,0,2}];
emit["Taylor_derivative_coefficients",coefficients];
emit["moment_identity",<|"Laplace_route"->"E1(r+x)=Integral[Exp[-(r+x)s]/s,{s,1,Infinity}]; integrating x^n first gives n! ExpIntegralE[n+2,r].","nonnegative_mass_bound"->"ExpIntegralE[n+2,r] <= 1/(n+1) for r>=0; the Taylor remainder uses n=N+1, hence (N+1)!/(N+2)."|>];
Do[
 name=prep[[1]];mass=prep[[2]];xi=prep[[3]];a1=1/6-xi;poly={{0,0,1/24},{(xi-1/4)^2/2,xi/4-1/16,5/288}};
 moments=Table[If[mass==0,1/j,ExpIntegralE[j+1,mass^2]],{j,1,order+2}];moments=N[moments,wp];aa=N[a1 moments[[1]],wp];errors={};
 Do[
  scale=If[ch==1,1,6];leading=If[ch==1,-a1/2,a1]+2 scale Total[poly[[ch]]];
  kc=Join[{leading moments[[1]]},Table[2 scale Sum[poly[[ch,ell+1]]coefficients[[ell+1,n+1]]4^n,{ell,0,2}]n! moments[[n+1]],{n,1,order}]];
  first=If[leading!=0,0,First[FirstPosition[Rest[kc],x_/;x!=0]]];power=1-first;den=Drop[kc,first];m=Length[den]-1;inv={1/First[den]};
  Do[AppendTo[inv,-Sum[den[[j+1]]inv[[n-j+1]],{j,1,n}]/First[den]],{n,1,m}];
  epoly=0;eexp=0;
  Do[
   exponent=ell-1/2;b=qmin/8;
   rem=2/qmin Abs[coefficients[[ell+1,order+2]]]2^(order+1-exponent)(4/qmin)^(order+1)(order+1)!/(order+2);
   etail=4/qmin 2^(-exponent-1)/(exponent+1)Exp[-b];
   ptail=2/qmin Exp[-b](1/b+Sum[Abs[coefficients[[ell+1,n+1]]](4/qmin)^n (n-1)! Sum[b^j/j!,{j,0,n-1}],{n,1,order}]);
   epoly+=scale qmin^2 Abs[poly[[ch,ell+1]]]rem;eexp+=scale qmin^2 Abs[poly[[ch,ell+1]]](etail+ptail),{ell,0,2}];
  epoly=N[epoly,wp];eexp=N[eexp,wp];ls=Abs[den[[1]]]-Sum[Abs[den[[j+1]]]/qmin^j,{j,1,m}];lp=ls-(epoly+eexp)/qmin^power;
  products=Table[{n,Sum[den[[j+1]]inv[[n-j+1]],{j,Max[0,n-m],Min[m,n]}]},{n,m+1,2m}];
  emit[name<>"_ch"<>ToString[ch-1]<>"_operands",<|"leading_q_power"->power,"K_series_lower_coefficient"->ls,"physical_K_lower_coefficient"->lp,"K_polynomial_error_at_q0"->epoly,"K_exponential_error_at_q0"->eexp,"nonvanishing_inverse_product_coefficients"->products|>];
  If[!TrueQ[ls>0&&lp>0],emit["unresolved_lower_bound",<|"population"->name,"channel"->ch|>];Exit[3]];
  ik=epoly qmin^(1-2power)/(order+2power-1)/(lp ls)+eexp 8 qmin^(-2power)(1+8/qmin)/(lp ls);
  ig=Total[(Abs[#[[2]]]qmin^(1-#[[1]]-power)/(#[[1]]+power-1))&/@products]/ls;
  error=(ik+ig)/Pi;AppendTo[errors,error];emit[name<>"_ch"<>ToString[ch-1]<>"_Fourier_UV_error",<|"P_absolute_error_upper"->error,"integral_kernel_remainder"->ik,"integral_inverse_polynomial_residual"->ig|>],{ch,1,2}];
 emit[name<>"_normalized_potential_UV_bounds",<|"Phi_over_minus_GM_by_r_absolute_error_upper"->Abs[aa](2errors[[1]]+errors[[2]])/3,"Psi_over_minus_GM_by_r_absolute_error_upper"->Abs[aa](errors[[1]]+errors[[2]])/3|>];
 messages=$MessageList;If[Length[messages]>0,emit["kernel_messages",<|"count"->Length[messages],"messages"->messages|>];Exit[2]],{prep,preparations}];
messages=$MessageList;emit["kernel_messages",<|"count"->Length[messages],"messages"->messages|>];If[Length[messages]>0,Exit[2]];
