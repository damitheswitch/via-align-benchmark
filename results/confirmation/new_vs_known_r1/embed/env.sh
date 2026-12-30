set -ex
cd /content
for x in "YuanLiu-SJTU/FoldExplorer 4ca9cf5" "paarth-b/tmvec-bench eb46c8a" "labstructbioinf/pLM-BLAST 207c252" "greener-group/progres 94b2df3"; do set -- $x; d=$(basename $1); [ -d $d ] || git clone -q https://github.com/$1.git; git -C $d checkout -q $2; done
pip install -q uv; unset UV_SYSTEM_PYTHON; uv venv -q --clear --python 3.10 /content/v; I="uv pip install -q --python /content/v/bin/python"
$I "torch==2.0.1" "numpy==1.24.3"
grep -v "^torch==\|^torch-scatter\|^numpy==\|^progres==" freeze.txt > fz.txt; $I "numpy==1.24.3" -r fz.txt "torch==2.0.1"
$I --no-deps --target /content/lt lightning==2.2.5 pytorch-lightning==2.2.5 torchmetrics==1.4.3 lightning-utilities==0.11.9
$I torch_scatter==2.1.2 -f https://data.pyg.org/whl/torch-2.0.1+cu117.html
$I --no-deps progres==1.1.0
$I --no-deps --target /content/pyg231 torch_geometric==2.3.1 einops==0.6.1 biopython==1.81
v/bin/python -c "import torch,transformers,torch_scatter,esm,numba,numpy;assert torch.cuda.is_available();print(torch.__version__,transformers.__version__,numpy.__version__)"
python -c "
from huggingface_hub import snapshot_download,hf_hub_download
hf_hub_download('scikit-bio/tmvec-cath','tm_vec_cath_model.ckpt',local_dir='/content/tmvec-bench/binaries')
snapshot_download('Rostlab/prot_t5_xl_half_uniref50-enc')"
mkdir -p ~/.cache/torch/hub/checkpoints; ( cd ~/.cache/torch/hub/checkpoints; for f in models/esm2_t33_650M_UR50D regression/esm2_t33_650M_UR50D-contact-regression; do curl -sSfLO https://dl.fbaipublicfiles.com/fair-esm/$f.pt; done )
v/bin/python -c "
import progres.progres as pp
pp.pre_embedded_dbs=[]; pp.download_data_if_required()"
( cd tmvec-bench; PYTHONPATH=/content/lt:. ../v/bin/python -c "import src.accuracy_benchmarks.tmvec1" )
echo ENVDONE
