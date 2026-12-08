Module[{out,phase,edges,t,d,hmat,vel,weyl,rows,groups,rot,j,v,x,g,p,dd,m,shift,sines,ss,onsite,mass,kk,pool,vals,ans,msg},
out="research/pde_ledger_v3/_measurements/model_m_stage1c_ext_data/wolfram.json";
t=Append[Array[dd,4],0];edges=Array[x,4];
phase=Function[pair,With[{f=Function[{ts},Exp[I (edges[[1]]-ts[[pair[[1]]]])] Exp[I (edges[[2]]-ts[[pair[[2]]]])] Exp[-I (edges[[3]]-ts[[pair[[1]]]])] Exp[-I (edges[[4]]-ts[[pair[[2]]]])]]},Simplify[f[t]/f[0 t]]]]/@Subsets[Range[5],{2}];
hmat={{g,I v Sin[p]},{-I v Sin[p],-g}};weyl=Factor[Tr[hmat.hmat]/2];
vel=Simplify[(weyl-(weyl/.p->0))/Sin[p]^2];
groups=Select[Tuples[Range[0,4],4],OrderedQ];rot=RotateLeft[IdentityMatrix[24]];
rows=Flatten[Table[
 onsite=Table[If[j==12,0,1/(1+Sinh[ArcSinh[3] Tan[Pi j/24]/Tan[Pi h/48]]^2/9)],{j,0,23}];
 mass=N[m-(m+11/10) onsite,40];
 pool=Flatten[Table[
  shift=Total[1-Cos[Pi kk/4]];sines=Total[Sin[Pi kk/4]^2];
  d=DiagonalMatrix[1+mass+N[shift,40]]-rot;
  ss=Sort[Sqrt[Eigenvalues[Transpose[d].d+N[sines,40] IdentityMatrix[24]]]];
  Flatten[Table[ConstantArray[N[ss[[j]],16],If[MemberQ[{0,4},kk[[1]]] && SameQ@@kk,4,8]],{j,1,2}]],
 {kk,groups}]];
 vals=Take[Sort[pool],6];<|"H"->h,"m_out"->N[m],"sigma"->vals,"difference_from_sine"->N[vals[[5]]-1/Sqrt[2]]|>,
 {h,{4,6,8}},{m,{3/10,187/100}}],1];
msg=ToString[#,InputForm]&/@$MessageList;
ans=<|"orientedPlaquetteRatios"->phase,"weylEnergySquared"->ToString[weyl,InputForm],"velocitySquared"->ToString[vel,InputForm],"free"->rows,"kernelMessages"->msg|>;
Export[out,ans,"RawJSON"];Print["Free finite-volume controls: ",Length[rows],"; kernel messages: ",Length[$MessageList]];
If[phase!=ConstantArray[1,10] || vel=!=v^2 || Length[$MessageList]!=0,Exit[1],Exit[0]]]
