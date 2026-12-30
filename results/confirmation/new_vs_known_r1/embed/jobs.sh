# Usage: NEED="progres plm fe tmvec" bash jobs.sh   Only the tools in NEED run. A finished tool is packed at once. Safe to repeat.
cd /content; P=${PY:-/content/v/bin/python}; mkdir -p out plm done rows; need(){ [[ " $NEED " == *" $1 "* ]]; }
ship(){ d=done/s/$1; mkdir -p $d; cp "$2" "$3" $d/ && ( cd $d && sha256sum *.npy *.log > SHA ) && tar cJf done/$1.t -C done/s $1 && split -b 2500000 -d done/$1.t done/$1.p_ && echo "READY $1 $(ls done/$1.p_* | wc -l) $(sha256sum < done/$1.t | cut -c1-64)"; }
end(){ echo "END $1 $2"; [ $2 = 0 ] && ship $1 "$3" "$4"; }
if need progres; then ( $P progres_run.py > pg.log 2>&1; end progres $? out/Progres.npy pg.log ) & fi
if need plm; then
 [ -e plm/ok ] || { ( cd pLM-BLAST && $P embeddings.py start /content/in/b2.fasta /content/plm/b2 -embedder pt --gpu -bs 0 --asdir ) > plmemb.log 2>&1 && touch plm/ok || echo "END plm 1"; }; wait
 [ -e plm/ok ] && ( $P plmrun.py test > plmtest.log 2>&1 && $P plmrun.py full > plmfull.log 2>&1; end plm $? out/pLM-BLAST.npy plmfull.log ) & fi
if need fe; then ( cd FoldExplorer && PYTHONPATH=/content/pyg231 $P fe_single.py ) > fe1.log 2>&1; end fe $? out/FoldExplorer.npy fe1.log; fi
if need tmvec; then ( cd tmvec-bench && PYTHONPATH=/content/lt:. $P -m src.accuracy_benchmarks.tmvec1 --fasta /content/in/b2.fasta --output /content/out/tmvec.csv --batch-size 1 ) > tmvec.log 2>&1 && $P tmvec_pack.py > tmpack.log 2>&1; end tmvec $? out/TM-Vec.npy tmpack.log; fi
wait; echo JOBSDONE
