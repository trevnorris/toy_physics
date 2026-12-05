(* Independently reduce immutable certificate records. Parse decimal strings exactly. *)
Module[{root=DirectoryName[$InputFileName],tab,raw,decimal,ends,upper,lower,sharp,glob,cas,pt,pairs,
 sh,ph,ng,sign,findSign,trace,count,log,nt,number,stringRat,rat,zero,counted},
tab[st_,file_]:=ImportString[#,"RawJSON"]& /@ Import[FileNameJoin[{root,"evidence",st,file<>".jsonl"}],"Lines"];
decimal[a_String]:=Module[{v=StringTrim[a],pieces,mant,exp,sgn,digits,point},
 If[v=="",Return[0]];
 pieces=StringSplit[ToLowerCase[v],"e"];mant=First[pieces];exp=If[Length[pieces]==2,ToExpression[Last[pieces]],0];
 sgn=If[StringStartsQ[mant,"-"],-1,1];mant=StringTrim[mant,StartOfString~~("+"|"-")];
 point=StringPosition[mant,"."];digits=StringReplace[mant,"."->""];
 sgn FromDigits[digits] 10^(exp-If[point=={},0,StringLength[mant]-point[[1,1]]])];
ends[a_]:=Module[{v=StringTrim[a,("["|"]")..],cut,center,rad},
 cut=StringPosition[v,"+/-"];If[cut=={},Return[{decimal[v],decimal[v]}]];
 center=decimal[StringTake[v,cut[[1,1]]-1]];rad=decimal[StringDrop[v,cut[[1,2]]]];{center-rad,center+rad}];
sharp=Import[FileNameJoin[{root,"evidence","A1","sharp_all_domains.json"}],"RawJSON"];
glob=Flatten[Lookup[Select[tab["A3a","composite_global"],decimal[#["case"]["r"]]==1/20&],"channels"],1];
cas=tab["A3a","measure"];pt=Select[cas,#["object"]=="case"&&#["case"]["group"]=="PT"&];
pairs=GatherBy[pt,{#["case"]["L"],#["case"]["nu"]}&];cas=tab["A3b","measure"];
sh=Select[cas,#["object"]=="scalar_case"&&#["case"]["model"]=="F2a1"&&#["event"]=="Tobs"&];
ph=Select[cas,#["object"]=="scalar_case"&&#["case"]["model"]=="F2a2"&];
ng=Select[cas,#["object"]=="F1_case"&&#["case"]["delta"]==-1/2&];sign=tab["A3b","signs"];
findSign[row_]:=Module[{c=row["case"],matches},matches=Select[sign,#["n"]==Round[3(1+c["w"])]&&#["eta"]==c["rate"]&&#["f"]==c["f"]&];
 Length[matches]==1&&First[matches]["nonnegative"]===row["nonnegative_lifetime"]];
trace=Select[tab["A3a","trace_bound"],KeyExistsQ[#,"upper_bound"]&];
count=<|"sharp"->Count[Values[KeySelect[sharp,StringEndsQ[#,"_uniform_bounds"]&]],r_/;decimal[First[r["margin"]]]>0],
 "global_channels"->Length[Select[glob,#["upper"]==0&&#["euclidean"]==0&& Last[ends[#["rouche_fraction"]]]<1&&
 With[{w=ends[#["winding"]]},-1<w[[1]]<=0<=w[[2]]<1]&]],
 "well_pairs"->Count[pairs,r_/;Length[r]==2&&(SameQ@@Lookup[r,"R200"])],
 "unit_slope"->Length[Select[sh,#["dH_inf2_dD"]==1&]],"phase_turns"->Count[Lookup[ph,"event"],"turnaround"],
 "negative_sign_agreement"->Length[Select[ng,findSign]],"positive_bath"->Count[Lookup[sign,"nonnegative"],True],
 "trace_gap"->Length[Select[trace,#["coefficient_sign"]=="-1"&&StringStartsQ[#["upper_bound"],"-"]&]]|>;
Export[FileNameJoin[{root,"calculations","bounds_wolfram.json"}],<|"counts"->count,"kernel_messages"->Length[$MessageList]|>,"RawJSON"];
Print[ExportString[<|"kernel_messages"->Length[$MessageList]|>,"RawJSON","Compact"->True]];
If[Length[$MessageList]>0,Exit[2]]]

