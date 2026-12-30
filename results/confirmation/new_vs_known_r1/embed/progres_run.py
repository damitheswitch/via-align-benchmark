"""Progres vectors and its own similarity for all domains, 32-bit, on the CPU, without its example databases."""
import torch,numpy as np,progres as pg,progres.progres as pp
pp.download_data_if_required=lambda *a,**k:None
if __name__=="__main__":
    ids=[l[1:].strip() for l in open("/content/in/b2.fasta") if l[0]==">"]; open("/content/files.txt","w").write("".join(f"/content/in/pdb/{d}.pdb {d}\n" for d in ids))
    pg.progres_embed("/content/files.txt","/content/out/progres32.pt",device="cpu",float_type=torch.float32); d=torch.load("/content/out/progres32.pt"); e=d["embeddings"].float(); assert list(d["ids"])==ids
    m=torch.stack([pg.embedding_similarity(x[None],e) for x in e[:800]]).numpy(); assert np.isfinite(m).all(); np.save("/content/out/Progres.npy",m.astype("float32")); print("PGDONE",m.shape)
