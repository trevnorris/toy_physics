Module[{dir,ns,lap,proof,twist,poly,corners,root,matching,grid,vals,all={},l,w,xyz,k3,k4,om,inv,field3,field4,err,res,msg,ok,n,q,j,zz,nn,f,h,ep,ex,ec,kx,kc,bb,fc,bs,sp,uu,rr,mm},
dir="research/pde_ledger_v3/_measurements/model_m_stage1c_data/";
ns={12,16,24};
proof=Table[Expand[(zz-1) Total[zz^Range[0,n-1]]-(zz^n-1)]===0 && Total[ConstantArray[1,n]]===n,{n,ns}];
lap=Table[Module[{sh=Array[q,d]},Together[Total[(2-#-1/#)&/@sh]/Total[((#-1)(1/#-1))&/@sh]]],{d,{3,4}}];
twist=FullSimplify[Exp[-I aa] Exp[-I bb] Exp[I aa] Exp[I bb]];
poly=FullSimplify[Exp[-I aa]^nn,Element[nn,Integers]];
corners=Table[Expand[mm/.First[Solve[mm+rr Total[1-uu Cos[#]&/@Join[ConstantArray[Pi,j],ConstantArray[0,5-j]]]==0,mm]]],{j,0,1}];
root=nn/.First[Solve[bb+fc+nn bs==sp,nn]];
matching=First[Solve[{h+(ex+nn ec)==ep,f+h/4+(kx+nn kc)==1+ep/4},{f,h}]];
Do[
 om=Table[4. Sin[Pi j/l]^2,{j,0,l-1}]; k3=Outer[Plus,om,om,om]; inv=ReplacePart[k3,{1,1,1}->1.];
 field3=Re[Fourier[ReplacePart[1/inv,{1,1,1}->0.],FourierParameters->{-1,1}]];
 k4=Total[Table[If[j==0,ReplacePart[1/inv,{1,1,1}->0.],1/(k3+4. Sin[Pi j/w]^2)],{j,0,w-1}]]/w;
 field4=Re[Fourier[k4,FourierParameters->{-1,1}]];
 grid=Select[Tuples[Range[0,l/2],3],#[[1]]>=#[[2]]>=#[[3]] && #[[1]]>0&];
 vals=({l,w,Sequence@@#,Extract[field3,1+#],Extract[field4,1+#]}&/@grid);all=Join[all,vals],
 {l,{12,16}},{w,{16,24}}];
Export[dir<>"green_wolfram.csv",Prepend[all,{"Ls","Lw","x","y","z","G3","G4"}],"CSV"];
ok=And@@proof && lap=={1,1} && twist==1 && Simplify[(bb+fc+nn bs-sp)/.nn->root]==0 && And@@(TrueQ[Simplify[#]==0]&/@({h+ex+nn ec-ep,f+h/4+kx+nn kc-1-ep/4}/.matching));
res=<|"geometricCharacterProof"->proof,"nonzeroFourierMultiplier"->lap,"plaquette"->twist,"polyakov"->ToString[poly,InputForm],"masses"->ToString[corners,InputForm],"flavorBoundary"->ToString[root,InputForm],"matching"->ToString[matching,InputForm],"ok"->ok,"kernelMessages"->(ToString[#,InputForm]&/@$MessageList)|>;
Export[dir<>"wolfram.json",res,"RawJSON"];Print["identities ",ok," numerical rows ",Length[all]," messages ",Length[$MessageList]];
If[TrueQ[ok]&&Length[$MessageList]==0,Exit[0],Exit[1]]]
