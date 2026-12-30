"""Runs the statistics of analyze.py on made-up scores for the real design. Null: all tools equally good, so 95% intervals should hold 0 about 95 times in 100. Planted: search gains with log10(known). Usage: python -I audit_stats.py HERE QUERIES TARGETS [runs]"""
import sys,io,os,contextlib,tempfile,numpy as np,pandas as pd
H,Q,T=sys.argv[1:4]; n=int(sys.argv[4]) if len(sys.argv)>4 else 20; OFF=int(sys.argv[5]) if len(sys.argv)>5 else 0; NBB=sys.argv[6] if len(sys.argv)>6 else "250"; s=open(H+"/analyze.py",encoding="utf8").read(); a,b=s.index("us=rd("),s.index("hn=np.array("); C=s[s.index("pos=hq[:,None]"):]
C=C[:C.index("KN=((")]+'KN=(("1-36",1,36),("all",0,1e9)); TB=(("all",-1,2),("TM < 0.45",-1,.45)); rows=[]; al=np.ones(len(I),bool)\nfor kl,a,z in KN:\n    km=(kn[g]>=a)&(kn[g]<=z)\n    for tl,c,e in TB: lead(km&(TM>=c)&(TM<e),.005,dict(known=kl,similarity=tl),rows)\n'+C[C.index("L=pd.DataFrame(rows); L.to_csv"):C.index('print("queries"')].replace('L.to_csv(O+"/leads.tsv",sep="\\t",index=False,float_format="%.5f");','')
C=C.replace('T.to_csv(O+"/slopes.tsv",sep="\\t",index=False,float_format="%.3f")','pass'); names=["search","LoL-align","Foldseek","US-align","via aligner"]
fake='''G_=np.random.default_rng(SEED); m_=hq[:,None]==ht; lat=G_.normal(0,1,(len(q),len(t)))+m_*(2.2+G_.normal(0,1,len(hn))[hq]+G_.normal(0,.7,len(q)))[:,None]; tm=1/(1+np.exp(-(lat-3)*.6))
M={k_:lat+G_.normal(0,1,lat.shape)+m_*G_.normal(0,.6,len(hn))[hq][:,None] for k_ in NAMES}
if PLANT: M["search"]=M["search"]+m_*(PLANT*(np.log10(np.maximum(kn[hq],1))-1))[:,None]
'''
for plant,runs in ((0,n),(.8,max(3,n//5))):
    A=[];B=[]
    for seed in range(runs):
        sys.argv=["x",Q,T,"-",tempfile.gettempdir()+"/nvk_aud",NBB]; g_={"SEED":OFF+seed+100000*bool(plant),"PLANT":plant,"NAMES":names}
        exec(compile(s[:a]+s[b:s.index("pos=hq[:,None]")]+fake+C,"x","exec"),g_); L=g_["L"]; A.append(L[L.tool!="search"].assign(seed=seed)); B.append(g_["T"].assign(seed=seed))
    A=pd.concat(A); B=pd.concat(B); A.to_csv(tempfile.gettempdir()+f"/nvk_aud/leads_{OFF}_{bool(plant)}.tsv",sep="\t",index=False); B.to_csv(tempfile.gettempdir()+f"/nvk_aud/slopes_{OFF}_{bool(plant)}.tsv",sep="\t",index=False); print("PLANTED gain" if plant else "NULL",runs,"runs"); A["in0"]=(A.lo<=0)&(A.hi>=0); B["in0"]=(B.lo<=0)&(B.hi>=0)
    print(A.groupby(["known","similarity"],sort=False).agg(mean_lead=("lead","mean"),holds_0=("in0","mean"),n=("in0","size")).round(3).to_string()); print(B.groupby("model",sort=False).agg(mean_slope=("points_per_tenfold_known","mean"),holds_0=("in0","mean"),n=("in0","size")).round(3).to_string())
