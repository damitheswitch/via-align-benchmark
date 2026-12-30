"""Scores the embedding tools with the code of ../analyze.py (same pairs, thresholds, resamples and stress tests), after the control of amendment 6. Usage: python -I score.py QUERIES TARGETS SCORE_DIR OUT NEW_SCORES OLD_SCORES [PLM_RECHECK.npy from plm_recheck.py]"""
import sys,os,numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); NEW,OLD=sys.argv[5:7]; a=[x.strip() for x in open(NEW+"/ids.txt")]; o={x.strip():i for i,x in enumerate(open(OLD+"/ids.txt"))}; assert len(a)==2870 and len(set(a))==2870; ix=np.array([o[x] for x in a[:800]]); E={}
for k in ("TM-Vec","FoldExplorer","Progres","pLM-BLAST"):
    f=f"{NEW}/{k}.npy"
    if not os.path.exists(f): print(k,"did not run"); continue
    m=np.load(f).astype(float); assert m.shape==(800,2870) and not np.isinf(m).any(),k; r=np.arange(0,800,4 if k=="pLM-BLAST" else 1); x,y=m[r][:,:800],np.load(f"{OLD}/{k}.npy").astype(float)[np.ix_(ix[r],ix)]; same=(np.isnan(x)==np.isnan(y)).all(); d=float(np.nanmax(np.abs(x-y))); T=m[:,800:]; miss=int(np.isnan(T).sum())
    print(k,"control pairs",x.size,"same gaps",same,"largest difference",d,"| pairs without a score",miss); assert k=="pLM-BLAST" or miss==0
    if k=="pLM-BLAST" and not (same and d<=1e-3) and len(sys.argv)>7:
        x=np.load(sys.argv[7]).astype(float); same=(np.isnan(x)==np.isnan(y)).all(); d=float(np.nanmax(np.abs(x-y))); print("  control failed; earlier batches repeated: same gaps",same,"largest difference",d)
    if same and d<=1e-3: E[k]=np.where(np.isnan(T),-1e9,T)
    else: print("  NOT REPORTED: control failed")
src=open(HERE+"/../analyze.py",encoding="utf8").read(); mark="hn=np.array(sorted("; assert src.count(mark)==1
src=src.replace(mark,'aq=pd.Series(range(800),a[:800]); at=pd.Series(range(2070),a[800:]); M.update({k:v[np.ix_(aq[qi.index].to_numpy(),at[ti.index].to_numpy())] for k,v in E.items()})\n'+mark); assert src.count("(1.0 if")==0
sys.argv=["analyze.py"]+sys.argv[1:5]; exec(compile(src,"analyze.py+embedding","exec"))
