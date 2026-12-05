(* Independent exact dispersion and time-transform algebra; no numerical target. *)
ClearAll["Global`*"];out=Last[$ScriptCommandLine];objects=<||>;
enc[x_Association]:=Association[KeyValueMap[#1->enc[#2]&,x]];enc[x_List]:=enc/@x;enc[x_String]:=x;enc[x_]:=ToString[x,InputForm];
emit[k_,v_]:=Module[{row=enc[v]},AssociateTo[objects,{k->row}];Export[out,objects,"RawJSON"];Print[ExportString[<|"key"->k,"value"->row|>,"RawJSON","Compact"->True]]];
emit["divided_difference",<|"residual"->Together[1/(rr+tt*q)-1/(rr+tt*qq)-(qq-q)*tt/((rr+tt*q)*(rr+tt*qq))],"conformal_residual"->Together[1/(rr+tt*q)-1/rr+q*tt/(rr*(rr+tt*q))]|>];
before=-(aa+bb*q)/(q*(q-qq))-nn/((q-qq)*(q+ss));after=aa/(qq*q)-(aa/qq+bb+nn/(qq+ss))/(q-qq)+nn/((qq+ss)*(q+ss));
emit["tachyon_partial_fractions",<|"before"->before,"after"->after,"residual"->Together[before-after],"sum_of_weights"->Together[aa/qq-(aa/qq+bb+nn/(qq+ss))+nn/(qq+ss)]|>];
emit["conformal_subtraction",<|"residual"->Together[-(aa+bb*q)/q^2-nn/(q*(q+ss))-(-aa/q^2-bb/q-nn/ss*(1/q-1/(q+ss)))]|>];
base=Sin[kk*time]/kk;double=(Sin[kk*time]-kk*time*Cos[kk*time])/(2kk^3);shift=Sin[Sqrt[kk^2+ss]*time]/Sqrt[kk^2+ss];
Do[actual=LaplaceTransform[item[[2]],time,pp,Assumptions->pp>0&&kk>0&&ss>0];emit["Laplace_"<>item[[1]],<|"computed"->actual,"residual"->FullSimplify[actual-item[[3]],pp>0&&kk>0&&ss>0]|>],{item,{{"simple",base,1/(pp^2+kk^2)},{"double",double,1/(pp^2+kk^2)^2},{"subtracted_cut",(base-shift)/ss,1/((pp^2+kk^2)*(pp^2+kk^2+ss))}}}];
emit["cut_density",<|"residual"->FullSimplify[-ComplexExpand[Im[1/(zz*(hr+I*hi))]]/Pi-hi/(Pi*zz*(hr^2+hi^2)),Element[{zz,hr,hi},Reals]]|>];
emit["Bromwich_coefficient",<|"exact"->Integrate[beta^2*(1-beta^2)/4,{beta,1/4,1/2}]/64|>];
emit["kernel_messages",<|"count"->Length[$MessageList],"messages"->$MessageList|>];If[Length[$MessageList]>0,Exit[2]];
