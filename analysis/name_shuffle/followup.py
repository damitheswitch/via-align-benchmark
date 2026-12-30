"""Checks added AFTER the locked result was seen (exploratory): did the names reach VIA; paired loss from hiding names; tie handling; other tools."""
import pathlib; src=(pathlib.Path(__file__).resolve().parent/"score.py").read_text(); head=src[:src.index("FP=(")]; exec(compile(head.replace("HERE=pathlib.Path(__file__).resolve().parent","HERE=pathlib.Path(__file__).resolve().parent"),__file__,"exec"))
o=V["orig"]
for a in ("perm25_s1","perm100_s1","ala"):
    b=np.isfinite(o)&np.isfinite(V[a]); print("names reach VIA?",a,"pairs in both",b.sum(),"score changed by >0.01: %.1f%%"%(100*(abs(o[b]-V[a][b])>.01).mean()),"correlation %.3f"%np.corrcoef(o[b],V[a][b])[0,1])
f3=V["Foldseek 3Di only"]
for r in (.005,.0055,.006,.0075,.01): x=rec(f3,r); print("Foldseek 3Di only, target %.2f%% realised %.3f%%: pooled %.3f group %.3f"%(100*r,100*x[2],*x[:2]))
f64=lambda m: np.where(np.isnan(m),-np.inf,m).astype(float); T={"original names":o,"all alanine":V["ala"],"Foldseek 3Di+AA":V["Foldseek 3Di+AA"],"Foldseek iterative":sy(f64(M["it"]))[I,J],"Foldseek TM":f64(fstm)[I,J],"US-align":sy(f64(M["us"]))[I,J],"DaliLite":sy(f64(M["dali"]))[I,J],"VIA aligner (no names)":sy(f64(M["al"]))[I,J]}|{a:V[a] for a in SH}
B=1000; W=np.random.default_rng(0).multinomial(nh,np.ones(nh)/nh,B).astype(float); ga,gb=H[I][neg],H[J][neg]; pr=np.bincount(ga*nh+gb); z=np.flatnonzero(pr); tot=np.concatenate([(w[:,z//nh]*w[:,z%nh])@pr[z] for w in np.array_split(W,20)]); P,Q={},{}
for k,v in T.items():
    vn,vh=v[neg],v[hard]; K9=int(.05*len(vn)); top=np.argpartition(-vn,K9)[:K9]; top=top[np.argsort(-vn[top],kind="stable")]; vt=vn[top]; a,b=ga[top],gb[top]; pg=lambda t:np.bincount(hh,vh>t,minlength=nh)/np.maximum(cnt,1); r=pg(max(vt[int(.005*len(vn))],-1e9)); P[k]=np.array([(cnt@r)/cnt.sum(),r[has].mean()]); Q[k]=np.empty((B,2))
    for i,w in enumerate(W): r=pg(max(vt[min(np.searchsorted(np.cumsum(w[a]*w[b]),.005*tot[i],side="right"),K9-1)],-1e9)); Q[k][i]=((w*cnt)@r)/(w@cnt),((w*has)@r)/(w@has)
ps,qs=np.mean([P[a] for a in SH],0),np.mean([Q[a] for a in SH],0); rows=[]
for k in T:
    if k in SH: continue
    for j,m in enumerate(("pooled","group mean")): rows.append((k,m,P[k][j],ps[j]-P[k][j],*np.percentile(qs[:,j]-Q[k][:,j],[2.5,97.5])))
d=pd.DataFrame(rows,columns="against measure recall shuffled_minus lo hi".split()); d.to_csv(OUT/"followup.csv",index=False,float_format="%.5f"); print(d.round(3).to_string())
