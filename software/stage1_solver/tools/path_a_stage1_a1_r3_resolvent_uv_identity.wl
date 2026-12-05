(* Independent exact resolvent identities and checks against saved UV results. *)
ClearAll["Global`*"];{input,uvInput,logInput,out}=Take[$ScriptCommandLine,-4];data=Import[input,"RawJSON"];uv=Import[uvInput,"RawJSON"];logData=Import[logInput,"RawJSON"];objects=<||>;
enc[x_Association]:=Association[KeyValueMap[#1->enc[#2]&,x]];enc[x_List]:=enc/@x;enc[x_String]:=x;enc[x_]:=ToString[x,InputForm];
emit[k_,v_]:=Module[{row=enc[v]},AssociateTo[objects,{k->row}];Export[out,objects,"RawJSON"];Print[ExportString[<|"key"->k,"value"->row|>,"RawJSON","Compact"->True]]];
parse[t_String]:=ToExpression[StringReplace[t,{"**"->"^","pi"->"Pi"}]];
av=ArcTanh[1/Sqrt[1+del]];h0=4/(1+del)-4av/(1+del)^(3/2);hj0=4av/Sqrt[1+del];hj2=4(Sqrt[1+del]av-1);p0=4ArcTanh[b/Sqrt[1+del]]/Sqrt[1+del];p2=4Sqrt[1+del]ArcTanh[b/Sqrt[1+del]]-4b;
emit["micro_resolvent",<|"primitive0"->FullSimplify[D[p0,b]-4/(1+del-b^2)],"primitive2"->FullSimplify[D[p2,b]-4b^2/(1+del-b^2)],"h0_relation"->FullSimplify[h0-4/del-2D[hj0,del]],"h0_derivative"->FullSimplify[del D[h0,del]-(2-4del)/(1+del)^2-6del av/(1+del)^(5/2)],"hj0_derivative"->FullSimplify[del D[hj0,del]+2/(1+del)+2del av/(1+del)^(3/2)],"hj2_derivative"->FullSimplify[del D[hj2,del]-2del av/Sqrt[1+del]+2]|>];
emit["derivative_majorant",<|"factored_margin"->Factor[8-(8+4del)/(1+del)^2],"negative_domain"->Reduce[8-(8+4del)/(1+del)^2<0&&del>0,del,Reals]|>];
theta0=4length Sqrt[r]/(1+4r/q);thetaJ0=2length Sqrt[q]ArcTan[Sqrt[q/(4r)]];
emit["theta_continuous",<|"h0_relation"->FullSimplify[theta0-q length/Sqrt[r]-q D[thetaJ0,r]/2,Assumptions->{q>0,r>0,length>0}]|>];
gg=u/(Exp[u]-1);emit["winding",<|"derivative_residual"->FullSimplify[gg-u D[gg,u]/2-(u/(Exp[u]-1)+u^2Exp[u]/(Exp[u]-1)^2)/2],"second_moment"->Gamma[5]Zeta[5]/(8length^4)|>];
lap=Integrate[Exp[-yy t-aa^2/(4t)]/Sqrt[t],{t,0,Infinity},Assumptions->{aa>0,yy>0}];emit["positive_laplace",<|"integral"->lap,"residual"->FullSimplify[lap-Sqrt[Pi/yy]Exp[-aa Sqrt[yy]],Assumptions->{aa>0,yy>0}]|>];
emit["log_identity",<|"derivative_residual"->FullSimplify[D[av-Log[1/del]/2-Log[Sqrt[1+del]+1],del],Assumptions->del>0],"anchor_ratio_residual"->FullSimplify[(1+1/Sqrt[2])/(1-1/Sqrt[2])-(Sqrt[2]+1)^2]|>];
keys=Select[Keys[data],AssociationQ[data[#]]&&KeyExistsQ[data[#],"polynomial"]&];
Do[row=data[key];pp=parse/@row["polynomial"];a1=parse[row["A1"]];scale=If[StringEndsQ[key,"_FW"],1,-6];ell=If[scale==1,a1/2-2Total[pp],a1+12Total[pp]];logcoef=scale(-4pp[[1]]+4pp[[2]]+12pp[[3]]);bulk=scale Pi(2pp[[2]]+3pp[[3]]);norm=Abs[scale](16Abs[pp[[1]]]+8Abs[pp[[2]]]+12Abs[pp[[3]]]);constant=scale(8pp[[1]]-24pp[[3]]);
 emit[key,<|"local"->ell,"log"->logcoef,"theta_bulk"->bulk,"mass_derivative_norm"->norm,"constant_before_mass_log_average"->constant,"python_differences"->FullSimplify[{ell-parse[row["local_q_I1_coefficient"]],logcoef-parse[row["single_mode_log_coefficient"]],bulk-parse[row["theta_continuous_sqrt_q_coefficient_over_length"]],norm-parse[row["mass_derivative_norm_coefficient"]]}],"saved_UV_differences"->FullSimplify[{ell-parse[uv[key]["linear_u_coefficient"]],bulk/2-parse[uv[key]["sqrt_q_coefficient_over_transverse_length"]],logcoef-parse[logData[key<>"_constant"]["gtilde_infinity"]]}]|>];
 If[Length[$MessageList]>0,emit["kernel_messages",<|"count"->Length[$MessageList],"messages"->$MessageList|>];Exit[2]],{key,keys}];
emit["kernel_messages",<|"count"->Length[$MessageList],"messages"->$MessageList|>];emit["coverage",<|"level_channels"->Length[keys],"global_axis_count_complete"->False|>];If[Length[$MessageList]>0,Exit[2]];
