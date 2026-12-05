ClearAll["Global`*"]; dest=Last[$ScriptCommandLine]; If[FileExistsQ[dest],Exit[3]];
stream=OpenWrite[dest];
emit[key_,body_]:=Module[{row=<||>,line},
 AssociateTo[row,{"object"->key,"value"->Map[ToString[#,InputForm]&,body]}];
 line=ExportString[row,"RawJSON","Compact"->True];WriteString[stream,line,"\n"];Print[line]];
clock={t,x,y,z}; phi=pot[t,z]; psi=space[t,z]; scalar=f[t]+e pert[t,z];
iv=DiagonalMatrix[{1/(1+2e phi),-1/(a[t]^2 (1-2e psi)),-1/(a[t]^2 (1-2e psi)),-1/(a[t]^2 (1-2e psi))}];
vol=a[t]^3 (1+2e phi)^(1/2)(1-2e psi)^(3/2);
box=Sum[D[vol iv[[j,j]]D[scalar,clock[[j]]],clock[[j]]],{j,4}]/vol;
kg=Simplify[D[kap box+v'[scalar],e] /. e->0];
emit["scalar_FLRW",<|"linear_KG"->kg,"on_background"->Simplify[kg /. f''[t]->-3a'[t]f'[t]/a[t]-v'[f[t]]/kap]|>];
bg=DiagonalMatrix[{1,-a[t]^2,-a[t]^2,-a[t]^2}];
met=bg+e Normal[SparseArray[{{2,3}->-a[t]^2 wave[t,z],{3,2}->-a[t]^2 wave[t,z]},{4,4}]];
inv0=Inverse[bg]; inv1=-inv0.(D[met,e]).inv0;
(* A pair keeps the zeroth and first Taylor coefficients separately. *)
pair[i_,j_,k_]:=pair[i,j,k]=Module[{cmb},
 cmb[g_,n_]:=D[g[[n,k]],clock[[j]]]+D[g[[n,j]],clock[[k]]]-D[g[[j,k]],clock[[n]]];
 Simplify[{Sum[inv0[[i,n]] cmb[bg,n],{n,4}]/2,
 Sum[inv0[[i,n]] cmb[D[met,e],n]+inv1[[i,n]] cmb[bg,n],{n,4}]/2}]];
prod[{a0_,a1_},{b0_,b1_}]:={a0 b0,a0 b1+a1 b0};
ric[i_,j_]:=-Sum[D[pair[k,i,j],clock[[k]]]-D[pair[k,i,k],clock[[j]]]+
 Sum[prod[pair[k,k,n],pair[n,i,j]]-prod[pair[k,j,n],pair[n,i,k]],{n,4}],{k,4}];
emit["tensor_FLRW",<|"mixed_G12"->Simplify[inv0[[2,2]]ric[2,3][[2]]+inv1[[2,3]]ric[3,3][[1]]]|>];
flat=DiagonalMatrix[{1,-1,-1,-1}]; test=arbitrary[x,y,z];
dalam=Sum[flat[[i,i]]D[test,{clock[[i]],2}],{i,4}];
extra=Table[flat[[i,j]]dalam-D[test,clock[[i]],clock[[j]]],{i,4},{j,4}];
emit["reservoir_static",<|"divergence"->Table[Simplify[Sum[flat[[i,i]]D[extra[[i,j]],clock[[i]]],{i,4}]],{j,4}],
 "Psi_source"->extra[[1,1]],"Phi_source"->Simplify[Tr[extra]]|>];
msgs=$MessageList;emit["kernel_messages",<|"count"->Length[msgs],"messages"->msgs|>];Close[stream];
If[Length[msgs]>0,Exit[2]];
