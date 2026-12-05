(* Independent local residue identity accompanying the analytic closure test. *)
ClearAll["Global`*"];{input,out}=Take[$ScriptCommandLine,-2];data=Import[input,"RawJSON"];objects=<||>;
enc[x_Association]:=Association[KeyValueMap[#1->enc[#2]&,x]];enc[x_List]:=enc/@x;enc[x_String]:=x;enc[x_]:=ToString[x,InputForm];
emit[k_,v_]:=Module[{row=enc[v]},AssociateTo[objects,{k->row}];Export[out,objects,"RawJSON"];Print[ExportString[<|"key"->k,"value"->row|>,"RawJSON","Compact"->True]]];
emit["local_identity",<|"simple_inverse_pole_residue"->Residue[1/(cc(z-zz)+dd(z-zz)^2),{z,zz}],"residual"->FullSimplify[Residue[1/(cc(z-zz)+dd(z-zz)^2),{z,zz}]-1/cc,cc!=0],"real_imaginary_split"->ComplexExpand[{Re[xx+I yy-ss],Im[xx+I yy-ss]}],"real_spectral_atom_nonreal_singularity_domain"->Reduce[yy!=0&&xx-ss==0&&yy==0,{ss,xx,yy},Reals]|>];
emit["saved_witness_scope",<|"channels"->Length[data["catalog"]],"argument"->"Compact-uniform real-support dispersion integrals are holomorphic off their real support. The separately verified full-kernel nonreal simple poles are therefore incompatible with that representation. This statement does not sum or prescribe the infinite nonreal pole series."|>];
emit["kernel_messages",<|"count"->Length[$MessageList],"messages"->$MessageList|>];If[Length[$MessageList]>0,Exit[2]];
