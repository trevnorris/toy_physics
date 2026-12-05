(* Independent finite-expansion sums, analytic derivatives and larger-disk bounds.
   The exact full-kernel remainder identity has a separate direct E1 check.
   No root finder is used in this verifier. *)
ClearAll["Global`*"];
{input,physicalPath,adjacentPath,pilotPath,out}=Take[$ScriptCommandLine,-5];data=Import[input,"RawJSON"];phys=Import[physicalPath,"RawJSON"];adj=Import[adjacentPath,"RawJSON"];pilot=Import[pilotPath,"RawJSON"];objects=<||>;journal=OpenWrite[out<>".raw.jsonl"];
enc[x_Association]:=Association[KeyValueMap[#1->enc[#2]&,x]];enc[x_List]:=enc/@x;enc[x_String]:=x;enc[x_]:=ToString[x,InputForm];
emit[k_,v_]:=Module[{row=enc[v],line},AssociateTo[objects,{k->row}];line=ExportString[<|"key"->k,"value"->row|>,"RawJSON","Compact"->True];WriteString[journal,line<>"\n"];Print[line];If[Mod[index,25]==0||MemberQ[{"kernel_messages","coverage"},k],Export[out,objects,"RawJSON"]]];
number[t_String]:=If[StringContainsQ[t,"/"],ToExpression[t],Module[{p=StringSplit[ToLowerCase[t],"e"],m,e,d},m=First[p];e=If[Length[p]==2,ToExpression[p[[2]]],0];d=If[StringContainsQ[m,"."],StringLength[Last[StringSplit[m,".",All]]],0];ToExpression[StringReplace[m,"."->""]]10^(e-d)]];
population=data["scope"]["population"];order=32;index=0;
Do[
 index++;base="R1_"<>population<>"_"<>row["channel"];op=phys[base<>"_operands"];level=First[op["levels"]];jump=adj[base<>"_monodromy"];rr=N[number[jump["mass_squared"]],200];coeff=number/@level["b"];poly=number/@jump["beta_polynomial"];sc=If[row["channel"]=="FW",1,6];sheet=row["signed_sheet"];
 zz=N[number[row["comparison_center"]["real"]]+I number[row["comparison_center"]["imag"]],200];aa=rr-zz/4;
 imom=Association[1->If[rr==0,N[1,200],Exp[-rr]-rr ExpIntegralE[1,rr]]];Do[AssociateTo[imom,{j->(Exp[-rr]-rr imom[j-1])/j}],{j,2,order+3}];
 linear=(number[level["D1_coefficient"]]+2coeff[[3]])imom[1];constant=-coeff[[1]]imom[2];value=linear zz+constant;prime=linear;
 Do[nn=3-power;nu=nn+1/2;
  exponential=Sqrt[Pi]zz^(-1/2)Exp[-aa]Sum[(-1)^j Pochhammer[nu,j]/aa^(j+1),{j,0,order-1}];
  algebraic=-2Sum[(-4)^j Pochhammer[1/2,j]imom[nn+j]/zz^(j+1),{j,0,order-1}];
  expprime=Sqrt[Pi]zz^(-1/2)Exp[-aa]Sum[(-1)^j Pochhammer[nu,j]((1/4-1/(2zz))/aa^(j+1)+(j+1)/(4aa^(j+2))),{j,0,order-1}];
  algprime=2Sum[(j+1)(-4)^j Pochhammer[1/2,j]imom[nn+j]/zz^(j+2),{j,0,order-1}];
  value+=coeff[[power+1]]zz^power(exponential+algebraic);prime+=coeff[[power+1]](power zz^(power-1)(exponential+algebraic)+zz^power(expprime+algprime)),{power,0,2}];
 beta=Sqrt[1-4rr/zz];primitive=Sum[poly[[j+1]]beta^(2j+1)/(2j+1),{j,0,2}];value+=sheet 2Pi I sc zz^2 primitive;prime+=sheet 2Pi I sc(2zz primitive+2rr Sum[poly[[j+1]]beta^(2j-1),{j,0,2}]);
 certificate=If[KeyExistsQ[data["certificates"],row["certificate_key"]],data["certificates"][row["certificate_key"]],pilot[row["certificate_key"]]];rad=N[number[certificate["radius"]],200];
 remainder[radius_]:=Module[{zmin=Abs[zz]-Sqrt[2]radius,zmax=Abs[zz]+Sqrt[2]radius,amin=Abs[aa]-Sqrt[2]radius/4,xx=Abs[Re[zz]]+radius,yy=Im[zz]-radius,delta,decay},delta=1/Sqrt[1+(xx/yy)^2];decay=(rr-(Re[zz]+radius)/4+yy/4)/Sqrt[2];Sum[Abs[coeff[[power+1]]]zmax^power*(2*4^order*Pochhammer[1/2,order]*Exp[-rr]/((3-power+order)*delta^(order+1/2)*zmin^(order+1))+Sqrt[Pi]*Exp[(Re[zz]+radius)/4-rr]*Pochhammer[7/2-power,order]/(Sqrt[zmin]*amin^order*decay)),{power,0,2}]];
 zmin=Abs[zz]-Sqrt[2];zmax=Abs[zz]+Sqrt[2];amin=Abs[aa]-Sqrt[2]/4;
 boundM=Abs[linear]zmax+Abs[constant]+Sum[Abs[coeff[[power+1]]]zmax^power*(Sqrt[Pi/zmin]*Exp[(Re[zz]+1)/4-rr]*Sum[Pochhammer[7/2-power,j]/amin^(j+1),{j,0,order-1}]+2Sum[4^j Pochhammer[1/2,j]Abs[imom[3-power+j]]/zmin^(j+1),{j,0,order-1}]),{power,0,2}]+2Pi Abs[sheet]sc zmax^2 Sum[Abs[poly[[j+1]]](1+4rr/zmin)^(j+1/2)/(2j+1),{j,0,2}];
 errNear=remainder[rad];errOuter=remainder[N[1,200]];rounding=(1+Abs[value]+Abs[prime]+boundM+errNear+errOuter)/10^120;
 margin=Abs[prime]*rad-Abs[value]-boundM*rad^2/(1-rad)-errNear-rounding;variation=boundM*((1-rad)^(-2)-1)+errOuter*(1-rad)^(-2)+rounding;simpleMargin=Abs[prime]-variation;
 emit["case"<>ToString[index]<>"_raw",<|"channel"->row["channel"],"signed_sheet"->sheet,"seed_index"->row["asymptotic_seed_index"],"center"->zz,"radius"->rad,"reference_kernel"->value,"analytic_reference_derivative"->prime,"independent_unit_disk_modulus_upper"->boundM,"independent_full_kernel_remainder_near"->errNear,"independent_full_kernel_remainder_unit_disk"->errOuter,"rounding_padding"->rounding,"Rouche_margin"->margin,"simple_pole_margin"->simpleMargin,"unit_disk_sector_margin"->(Im[zz]-1)/2-(Abs[Re[zz]]+1),"residue_center"->1/prime,"residue_radius"->If[simpleMargin>0,variation/(Abs[prime]*simpleMargin),"Not certified"]|>];
 emit["case"<>ToString[index]<>"_assessment",<|"one_full_kernel_pole_in_disk"->TrueQ[margin>0&&simpleMargin>0&&(Im[zz]-1)/2>Abs[Re[zz]]+1]|>];
 If[Length[$MessageList]>0,emit["kernel_messages",<|"count"->Length[$MessageList],"messages"->$MessageList|>];Exit[2]],
 {row,data["catalog"]}];
emit["kernel_messages",<|"count"->Length[$MessageList],"messages"->$MessageList|>];emit["coverage",<|"new_and_reused_annular_centers"->index,"root_searches_replayed"->0,"method"->"Independent sum and analytic derivative; full-kernel Rouché bounds use a separately derived larger triangle majorant."|>];Close[journal];If[Length[$MessageList]>0,Exit[2]];
