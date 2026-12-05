ClearAll["Global`*"];dst=Last[$ScriptCommandLine];If[FileExistsQ[dst],Exit[4]];st=OpenWrite[dst];
emit[n_,val_]:=Module[{line=ExportString[<|"object"->n,"value"->val|>,"RawJSON","Compact"->True]},WriteString[st,line,"\n"];Print[line]];
str[v_]:=ToString[Factor[v],InputForm];mu=xi(q0-qm);
Do[src=z[[2]];bare=c1 xx+c2 xx^2+q src-xi(q-qm)^2/2-del-xi(q0^2-qm^2)/2;
 qs=q0+src/xi;pp=Factor[(bare+mu q)/.q->qs];px=D[pp,xx];kin=px+2xx D[px,xx];force=D[pp,psi];
 second=D[pp/.{xx->xx+ell v dv+ell^2(dv^2-dx^2)/2,psi->psi+ell dpsi},{ell,2}]/.ell->0;
 quad=kin dv^2-px dx^2+D[force,psi]dpsi^2;
 lf=a[t]^3 (pp/.{xx->f'[t]^2/2,psi->f[t]});eq=D[D[lf,f'[t]],t]-D[lf,f[t]];
 target=D[a[t]^3(px/.xx->f'[t]^2/2)f'[t],t]-a[t]^3(force/.psi->f[t]);
 emit["variation",<|"model"->z[[1]],"flux"->Factor[(D[bare,q]+mu)/.q->qs],"stressPressure"->Factor[((bare-q D[bare,q])/.q->qs)-pp],
 "stressGradient"->Factor[(D[bare,xx]/.q->qs)-px],"quadratic"->Factor[(second-quad)/.xx->v^2/2],"EL"->Factor[eq-target],
 "freq2"->str[(px k^2-D[force,psi])/kin],"staticTadpole"->str[-force/.psi->0]|>],{z,{{"shift",kap xx},{"phase",beta psi}}}];
d0=DiagonalMatrix[{1,1,h,h,h}];dd=ConstantArray[0,{5,5}];dd[[2,3]]=h;dd[[3,1]]=-1;dd[[3,2]]=w;
skew=Table[Which[i<j,bb[i,j],i>j,-bb[j,i],True,0],{i,5},{j,5}];
emit["PDE_helmholtz",<|"timeSymbol"->Map[str,d0,{2}],"spatialX"->Map[str,dd,{2}],"timeDet"->str[Det[d0]],"skew5Det"->Factor[Det[skew]],
 "algebraicVelocityHessian"->D[fun[q,rp,u],{v,2}]|>];
gq=D[-vol lam+(lam/scale)^2/2,lam];
emit["global_counterexample",<|"quadraticConstraint"->str[gq],"compensatedDifference"->str[(gq/.lam->lam-del)-gq],
 "linearSigma"->D[-vol lam+lam/scale,{lam,2}],"matterTraceDerivative"->D[gq,rho]|>];
kin=b+6d xx;deltaX=v dv-v^2 ph;star=-b/(2d);
emit["local_scalar",<|"empty"->Factor[kin deltaX/.{xx->0,v->0}],"Kstar"->str[kin/.xx->star],
 "aligned"->str[kin deltaX/.dv->0/.v^2->2xx/.xx->star],"unexcited"->Factor[kin deltaX/.dv->v ph]|>];
(* Use the original decimal tokens of this single field to keep edge subtraction well conditioned. *)
lines=Import["research/pde_ledger_v3/_measurements/path_a_stage2_a2_data/sources.jsonl","Lines"];
num[s_]:=Module[{parts=StringSplit[StringTrim[s],"e"],mant,sg=1,digits,power},
 mant=First[parts];If[StringStartsQ[mant,"-"],sg=-1;mant=StringDrop[mant,1]];
 digits=StringSplit[mant,"."];power=If[Length[parts]==2,ToExpression[Last[parts]],0];
 sg(FromDigits[First[digits]]+If[Length[digits]==2,FromDigits[Last[digits]]/10^StringLength[Last[digits]],0])10^power];
Do[If[StringContainsQ[line,"\"grid\": 513"],data=ImportString[line,"RawJSON"];field=First[StringSplit[Last[StringSplit[line,"\"Phi\": [",2]],"]",2]];
 values=StringSplit[field,","];p0=num[First[values]];pe=num[Last[values]];ans=((1+2pe)/(1+2p0))^2-1;
 emit["hydro_spot",<|"source"->data["object"],"radiationCenterRelative"->ToString[N[ans,32],InputForm],
 "savedExterior"->data["value"]["exterior_gamma_minus_one"]|>]],{line,lines}];
messages=$MessageList;emit["kernel_messages",<|"count"->Length[messages],"messages"->ToString[messages,InputForm]|>];Close[st];If[Length[messages]>0,Exit[2]];
