#!/bin/bash
# Fault test of driver.py with a made-up Colab: lost sessions, damaged transfers, no answers, a crashing tool, a killed driver. Needs bash and a python with numpy. Usage: test_driver.sh PYTHON
set -u; PY=$1; export PY; H="$(cd "$(dirname "$0")" && pwd)"; T=$(mktemp -d); cd $T; mkdir -p d/work/in; cp "$H/driver.py" "$H/jobs.sh" d/
head -c 300000 /dev/urandom > a; mkdir s; mv a s/; tar cJf in.txz s; split -b 100000 -d in.txz d/work/in/part_; echo x > d/work/in/freeze.txt
cat > d/env.sh <<'X'
cd /content; mkdir -p pLM-BLAST FoldExplorer tmvec-bench/src/accuracy_benchmarks; [ -f in/s/a ] || exit 1
echo 'import time;time.sleep(1)' > pLM-BLAST/embeddings.py; echo 'print(1)' > tmvec-bench/src/accuracy_benchmarks/tmvec1.py; echo ENVDONE
X
w(){ echo "import numpy as np,time;time.sleep($3);np.save('/content/out/$1.npy',np.arange(500000)*$2);print('ok')"; }
w Progres 1 1 > d/progres_run.py; w TM-Vec 3 1 > d/tmvec_pack.py
{ echo "import os,sys"; echo "if not os.path.exists('$T/crashed'): open('$T/crashed','w'); sys.exit(1)"; w FoldExplorer 2 1; } > d/fe_single.py
cat > d/plmrun.py <<X
import numpy as np,os,sys,time
if sys.argv[1]=='full':
    for b in range(16):
        f=f'/content/rows/{b:02d}.npy'
        if os.path.exists('/content/dead'): sys.exit(1)
        if os.path.exists(f): continue
        open('$T/computed','a').write(f'{b}\n'); time.sleep(.7); np.save('/content/t.npy',np.full(1000,b)); os.replace('/content/t.npy',f)
    np.save('/content/out/pLM-BLAST.npy',np.concatenate([np.load(f'/content/rows/{b:02d}.npy') for b in range(16)]))
X
cat > colab.py <<X
import sys,os,random,shutil,subprocess as sp,time
T='$T'; a=sys.argv[1:]; n=a[a.index('-s')+1] if '-s' in a else ''; R=f'{T}/ses_{n}'; c=a[0]; bad=lambda f: open(f,'r+b').write(b'XX')
if c=='new': os.makedirs(R+'/done'); print('Session READY.'); sys.exit()
if not os.path.isdir(R) or os.path.exists(R+'/dead'): print(f"[colab] Session '{n}' not found."); sys.exit(1)
if c=='exec':
    k=int(open(R+'/n').read()) if os.path.exists(R+'/n') else 0; open(R+'/n','w').write(str(k+1)); L=len([x for x in os.listdir(T) if x.startswith('ses_')])
    saved=len([x for x in os.listdir(T+'/d/work/rows') if x.endswith('.npy')])
    if (L==1 and k==9) or (L==2 and saved>=5): open(R+'/dead','w'); sp.run(['pkill','-f',R]); print(f"[colab] Session '{n}' not found."); sys.exit(1)
    if random.random()<.15: print('Timeout'); sys.exit(1)
    s=open(a[a.index('-f')+1]).read().replace('/content',R); print(sp.run([sys.executable,'-c',s],capture_output=True,text=True).stdout.replace(R,'/content'))
else:
    x,y=a[3:5]; z=lambda p:p.replace('/content',R)
    if random.random()<.1: sys.exit(1)
    if not os.path.exists(z(x)): sys.exit(1)
    os.makedirs(os.path.dirname(z(y)),exist_ok=True); shutil.copy(z(x),z(y))
    if c=='upload' and y.endswith(('.py','.sh')): s=open(z(y)).read().replace('/content',R); 
    if random.random()<.25: bad(z(y))
X
# the made-up session holds the scripts with its own folder in place of /content; the wrapper bash does that at start
mkdir bin; cat > bin/bash <<X
#!/bin/sh
exec /bin/bash "\$@"
X
chmod +x bin/bash; export COLAB_CMD="$PY $T/colab.py" WORK_DIR=$T/d/work PAUSE=0.5
sed -i "s#^cd /content;#cd \"\$(dirname \"\$(readlink -f \"\$0\")\")\"; C=\$PWD; for f in *.py; do sed -i \"s\#/content\#\$C\#g\" \$f; done;#" d/env.sh d/jobs.sh
$PY d/driver.py > o1 2>&1 & p=$!; sleep 16; kill -9 $p; echo "driver killed at 16 s"; wait $p 2>/dev/null
timeout 75 $PY d/driver.py > o2 2>&1; rc=$?; cat o1 o2 | cut -c1-170 | grep -v "^==\|^$" | head -70; echo "exit $rc; sessions $(ls -d ses_* | wc -l); blocks computed $(wc -l < computed) for 16"
$PY - <<X
import tarfile,io,numpy as np
g=lambda k,n:np.load(io.BytesIO(tarfile.open('$T/d/work/got/'+k+'.txz').extractfile(k+'/'+n+'.npy').read()))
assert (g('progres','Progres')==np.arange(500000)).all() and (g('fe','FoldExplorer')==np.arange(500000)*2).all() and (g('tmvec','TM-Vec')==np.arange(500000)*3).all() and (g('plm','pLM-BLAST')==np.repeat(np.arange(16),1000)).all(); print('PASS: all four results are exactly right')
X
$PY d/driver.py | tail -1; echo "test folder $T"
