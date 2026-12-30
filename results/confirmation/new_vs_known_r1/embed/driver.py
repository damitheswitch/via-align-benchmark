"""Runs the embedding tools on Colab and survives lost sessions, sleep of this PC, broken downloads and restarts of this program. Start it again at any time: it goes on from what is saved in work/.
work/in: input pieces + SHA list | work/got/<tool>.txz: finished, checked | work/rows/NN.npy: finished blocks of pLM-BLAST | work/session.json: current session | work/driver.log
Usage: python driver.py [--status]     Exit 0: all four tools saved and checked. 2: a tool or the setup failed three times, see the log. 3: too many lost sessions or failed setups; start again later."""
import sys,os,re,json,time,hashlib,tarfile,subprocess as sp,shlex
H=os.path.dirname(os.path.abspath(__file__)); W=os.environ.get("WORK_DIR",H+"/work"); COLAB=shlex.split(os.environ.get("COLAB_CMD","colab")); PAUSE=float(os.environ.get("PAUSE","25")); MAXS=6
NPY=dict(progres="Progres",plm="pLM-BLAST",fe="FoldExplorer",tmvec="TM-Vec"); ENV=dict(os.environ,PYTHONUTF8="1",PYTHONIOENCODING="utf-8",MSYS_NO_PATHCONV="1"); sha=lambda b:hashlib.sha256(b).hexdigest()
def say(*a):
    l=time.strftime("%m-%d %H:%M:%S ")+" ".join(map(str,a)); print(l,flush=True); open(W+"/driver.log","a",encoding="utf8").write(l+"\n")
def save(f,b): open(f+".tmp","wb").write(b); os.replace(f+".tmp",f)
def colab(*a,t=60):
    try: p=sp.run(COLAB+list(a),stdin=sp.DEVNULL,capture_output=True,timeout=t,env=ENV,cwd=W); return (p.stdout+p.stderr).decode("utf8","replace")
    except sp.TimeoutExpired: return "TIMEOUT"
def J(k):
    try: return json.load(open(W+"/session.json")).get(k)
    except Exception: return None
S=lambda:J("name"); mark=lambda n,l:save(W+"/session.json",json.dumps(dict(name=n,launched=l)).encode())
def remote(code,t=60):  # output, or None if there was no answer, or "LOST" if the session is gone
    f=W+"/remote_call.py"; open(f,"w",encoding="utf8").write(code+"\nprint('<<'+'OK'+'>>')\n"); o=colab("exec","-s",S(),"-f",f,t=t)
    return o.split("<<OK>>")[0] if "<<OK>>" in o else "LOST" if re.search(r"Session '.*' not found",o) else None
def good(k):
    f=f"{W}/got/{k}.txz"
    if not os.path.exists(f): return False
    try:
        with tarfile.open(f) as z: m={os.path.basename(n.name):z.extractfile(n).read() for n in z if n.isfile()}
        L=dict(reversed(l.split(None,1)) for l in m["SHA"].decode().splitlines()); return NPY[k]+".npy" in L and all(sha(m[n.lstrip("*")])==h for n,h in L.items())
    except Exception: return False
missing=lambda:[k for k in NPY if not good(k)]
def download(src,dst,want=None):
    if os.path.exists(dst) and want and sha(open(dst,"rb").read())==want: return True
    t=f"{dst}.part"; colab("download","-s",S(),src,t,t=100)
    if not os.path.exists(t) or (want and sha(open(t,"rb").read())!=want): return False
    os.replace(t,dst); return True
def upload(files):  # list of (local, remote); every file is checked on the other side
    want={r:sha(open(l,"rb").read()) for l,r in files}
    for k in range(5):
        o=remote("import os,hashlib\nfor f in "+repr(list(want))+":\n    print('HAVE',f,hashlib.sha256(open(f,'rb').read()).hexdigest() if os.path.exists(f) else '-')"); 
        if o=="LOST": return False
        have=dict(re.findall(r"HAVE (\S+) (\S+)",o or "")); todo=[(l,r) for l,r in files if have.get(r)!=want[r]]
        if o is not None and not todo: return True
        for i in range(0,len(todo),4): 
            P=[sp.Popen(COLAB+["upload","-s",S(),l,r],stdin=sp.DEVNULL,stdout=sp.DEVNULL,stderr=sp.DEVNULL,env=ENV,cwd=W) for l,r in todo[i:i+4]]
            for p in P:
                try: p.wait(100)
                except sp.TimeoutExpired: p.kill()
    return False
def launch(need,setup): # a repeat in a living session skips the setup
    e="bash env.sh > env.log 2>&1; tail -1 env.log | grep -q ENVDONE || { echo ENVFAIL; exit; }; cp fe_single.py FoldExplorer/;" if setup else ""
    return remote("import subprocess as sp\nsp.Popen(['bash','-c',"+repr(f"cd /content; ( {e} NEED='{' '.join(need)}' bash jobs.sh ) > jobs.log 2>&1")+"],stdin=sp.DEVNULL,stdout=sp.DEVNULL,stderr=sp.DEVNULL,start_new_session=True)")
def new_session():
    n=f"embed{int(time.time())%10**7}"; o=colab("new","-s",n,"--gpu","T4",t=150)
    if "READY" not in o: say("no new session:",o.strip()[-200:]); return False
    mark(n,False); say("session",n); return True
def setup():  # repeated until it works or the session is gone
    I=[(f"{W}/in/{f}","/content/"+f) for f in sorted(os.listdir(W+"/in"))]+[(f"{H}/{f}","/content/"+f) for f in ("env.sh","jobs.sh","progres_run.py","plmrun.py","tmvec_pack.py","fe_single.py")]; R=[(f"{W}/rows/{f}","/content/rows/"+f) for f in sorted(os.listdir(W+"/rows")) if re.fullmatch(r"\d\d\.npy",f)]
    if remote("import os\nos.makedirs('/content/rows',exist_ok=True)") in (None,"LOST") or not upload(I+R): say("upload failed"); return False
    if "TARS 1" not in (remote("import subprocess as sp\nprint(sp.run('cd /content; cat part_* > in.txz; mkdir -p in; tar xJf in.txz -C in && echo TARS 1',shell=True,capture_output=True,text=True).stdout)",90) or ""): say("inputs did not unpack"); return False
    say("inputs checked;",len(R),"pLM-BLAST blocks restored; to do:",missing()); mark(S(),True)
    if launch(missing(),True) is None: say("no answer at launch; the status will show whether it started")
    return True
STAT="""import subprocess as sp
print(sp.run('''cd /content; echo JOBS; cat jobs.log; for f in rows/*.npy; do [ -s $f ] && echo "ROW $(basename $f) $(sha256sum < $f | cut -c1-64)"; done; for l in env plmemb pg fe1 tmvec tmpack plmtest plmfull; do echo "== $l"; tr '\\\\r' '\\\\n' < $l.log 2>/dev/null | tail -n 3 | cut -c1-200; done''',shell=True,capture_output=True,text=True,errors='replace').stdout)"""
def main():
    for d in ("in","got","rows"): os.makedirs(f"{W}/{d}",exist_ok=True)
    lk=open(W+"/lock","a+")  # freed by the system when this program ends, however it ends
    try:
        if os.name=="nt": import msvcrt; lk.seek(0); msvcrt.locking(lk.fileno(),msvcrt.LK_NBLCK,1)
        else: import fcntl; fcntl.flock(lk,fcntl.LOCK_EX|fcntl.LOCK_NB)
    except OSError: print("another driver is running"); return 0
    say("start; saved:",[k for k in NPY if good(k)],"missing:",missing()); opened=0; again=0; idle=0; bad=0; quiet=time.time()
    while missing():
        if S() is None or (o:=remote(STAT))=="LOST":
            if S(): say("session lost")
            if opened>=MAXS: say("too many sessions"); return 3
            opened+=1; new_session() or time.sleep(PAUSE*2); continue
        if not J("launched"):
            if setup(): bad=0
            else:
                bad+=1; time.sleep(PAUSE)
                if bad>=30: say("setup failed 30 times"); return 3
            continue
        if o is None or "JOBS" not in o:
            if time.time()-quiet>300: say("no answer from Colab, still trying"); quiet=time.time()
            time.sleep(PAUSE); continue
        quiet=time.time()
        if not o.split("JOBS",1)[1].split("ROW ")[0].split("== env")[0].strip() and "== env\n==" in o.replace("\r",""):  # nothing was started
            idle+=1
            if idle>=4: say("nothing is running, starting again"); mark(S(),False); idle=0
        else: idle=0
        open(W+"/last_status.txt","w",encoding="utf8").write(time.strftime("%H:%M:%S\n")+o)
        for n,h in re.findall(r"^ROW (\d\d\.npy) (\w{64})",o,re.M):
            if not os.path.exists(f"{W}/rows/{n}") and download("/content/rows/"+n,f"{W}/rows/{n}",h): say("saved pLM-BLAST block",n)
        for k,n,h in re.findall(r"^READY (\w+) (\d+) (\w{64})",o,re.M):
            if k not in NPY or good(k): continue
            Q=[f"{W}/got/{k}.{h[:8]}.p{j:02d}" for j in range(int(n))]
            for j,f in enumerate(Q): os.path.exists(f) or download(f"/content/done/{k}.p_{j:02d}",f)
            if all(map(os.path.exists,Q)):
                b=b"".join(open(f,"rb").read() for f in Q)
                if sha(b)==h: save(f"{W}/got/{k}.txz",b); say("saved",k,"checked:",good(k))
                else:
                    say("damaged copy of",k,"- fetched again")
                    for f in Q: os.replace(f,f+".bad")
        if "ENVFAIL" in o or ("JOBSDONE" in o and any(f"READY {k} " not in o for k in missing())):
            say("failed:",missing()); say(o[-1800:])
            if again>=2: say("stopped after three failures"); return 2
            again+=1; launch(missing(),"ENVFAIL" in o); time.sleep(PAUSE); continue
        time.sleep(PAUSE)
    say("ALL FOUR TOOLS SAVED AND CHECKED"); return 0
if __name__=="__main__":
    sys.stdout.reconfigure(encoding="utf8",errors="replace")  # progress bars must not stop it on Windows
    if "--status" in sys.argv:
        print("saved:",[k for k in NPY if good(k)],"missing:",missing(),"blocks:",len([f for f in os.listdir(W+"/rows") if f.endswith(".npy")]),"of 16"); f=W+"/last_status.txt"; print(open(f,encoding="utf8").read()[-1500:] if os.path.exists(f) else "")
    else: sys.exit(main())
