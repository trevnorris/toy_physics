ClearAll["Global`*"];dst=Last[$ScriptCommandLine];If[FileExistsQ[dst],Exit[4]];st=OpenWrite[dst];
emit[n_,val_]:=Module[{line=ExportString[<|"object"->n,"value"->val|>,"RawJSON","Compact"->True]},WriteString[st,line,"\n"];Print[line]];
metric=DiagonalMatrix[{1,-a[t]^2,-a[t]^2,-a[t]^2}];dmetric=DiagonalMatrix[{2ph[t],2a[t]^2 ps[t],2a[t]^2 ps[t],2a[t]^2 ps[t]}];
im=Inverse[metric];dim=-im.dmetric.im;
der[expr_,idx_,order_]:=Switch[idx,1,D[expr,t],2,If[order==1,I k expr,0],_,0];
conn[g_,upper_,o_]:=Table[Sum[upper[[i,l]](der[g[[l,j]],b,o]+der[g[[l,b]],j,o]-der[g[[j,b]],l,o])/2,{l,4}],{i,4},{j,4},{b,4}];
cc=conn[metric,im,0];dc=conn[dmetric,im,1]+conn[metric,dim,0];
ric[z_,o_]:=Table[Factor[Sum[der[z[[l,i,j]],l,o]-der[z[[l,i,l]],j,o]+Sum[z[[l,l,m]]cc[[m,i,j]]-z[[l,j,m]]cc[[m,i,l]]+
 If[o==1,cc[[l,l,m]]dc[[m,i,j]]-cc[[l,j,m]]dc[[m,i,l]],0],{m,4}],{l,4}]],{i,4},{j,4}];
r=ric[cc,0];dr=ric[dc,1];mixed=dim.r+im.dr;ein=mixed-IdentityMatrix[4]Tr[mixed]/2;
hub=a'[t]/a[t];pot=ps'[t]+hub ph[t];pressure=ps''[t]+hub(ph'[t]+3ps'[t])+(2D[hub,t]+3hub^2)ph[t];
emit["einstein_variation",<|"constraint"->(Factor /@ {ein[[1,1]]+2(k^2 ps[t]/a[t]^2+3hub pot),ein[[1,2]]-2I k pot,ein[[2,2]]+2pressure}),
 "transverse_minus_longitudinal"->ToString[Factor[ein[[3,3]]-ein[[2,2]]],InputForm],
 "E2G00"->ToString[Factor[-(im.r)[[1,1]]+Tr[im.r]/2],InputForm]|>];
h=rho[t]+p[t];tt=DiagonalMatrix[{rho[t],-p[t],-p[t],-p[t]}];dt=DiagonalMatrix[{de[t],-dp[t],-dp[t],-dp[t]}];
dt[[1,2]]=-a[t]h v[t];dt[[2,1]]=h v[t]/a[t];
div[j_]:=Sum[der[dt[[i,j]],i,1]+Sum[cc[[i,i,l]]dt[[l,j]]+dc[[i,i,l]]tt[[l,j]]-cc[[l,i,j]]dt[[i,l]]-dc[[l,i,j]]tt[[i,l]],{l,4}],{i,4}];
energy=de'[t]+3hub(de[t]+dp[t])+h(I k v[t]/a[t]-3ps'[t]);
momentum=-a[t](h v'[t]+(D[h,t]+4hub h)v[t])-I k(dp[t]+h ph[t]);
emit["total_conservation",<|"energyResidual"->Factor[div[1]-energy],"momentumResidual"->Factor[div[2]-momentum]|>];
messages=$MessageList;emit["kernel_messages",<|"count"->Length[messages],"messages"->ToString[messages,InputForm]|>];Close[st];If[Length[messages]>0,Exit[2]];
