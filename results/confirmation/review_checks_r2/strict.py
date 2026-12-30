"""One strict reader for stored pair scores. Stops on an unknown id, a pair listed twice, a missing pair (tools that score every pair), an empty or non-finite score, and on a missing score that the table itself does not explain. Explained are: via-align writes "-" and 0 in column `aligned`; DaliLite writes NA in every column. Such pairs have no alignment and rank last.
Test: python -I strict.py"""
import numpy as np, pandas as pd
NONE = -1e9
def name(s): return s.rsplit("/", 1)[-1].split(":")[0].removesuffix(".pdb")
def place(col, names):
    look = {n: i for i, n in enumerate(names)}; assert len(look) == len(names), "names not unique"
    u, inv = np.unique(col.to_numpy(str), return_inverse=True); bad = [x for x in u if name(x) not in look]
    assert not bad, f"unknown id: {bad[:3]}"
    return np.array([look[name(x)] for x in u], int)[inv]
def read(f, header, cols, rows, columns, full, skip_self=False, ids=("query", "target"), empty=("-", "aligned", "0")):
    """header: None or 0. cols: score columns (their mean is used). full: every pair must be there. skip_self: rows of a domain with itself may be absent. empty: (mark of a missing score, column that explains it, its value)."""
    ids = [0, 1] if header is None else list(ids); mark, why, val = empty
    head = [] if header is None else pd.read_csv(f, sep="\t", nrows=0).columns
    al = [why] if why in head else []
    d = pd.read_csv(f, sep="\t", header=header, usecols=ids + list(cols) + al, dtype=str, keep_default_na=False)
    a, b = place(d[ids[0]], rows), place(d[ids[1]], columns)
    assert len(np.unique(a * len(columns) + b)) == len(d), "pair listed twice"
    if full:
        want = len(rows) * len(columns) - (len(rows) if skip_self and not (a == b).any() else 0); assert len(d) == want, f"{len(d)} pairs, expected {want}"
    v = np.zeros(len(d))
    for c in cols:
        x = d[c].to_numpy(str); dash = x == mark
        if dash.any(): assert al and (d[why].to_numpy(str)[dash] == val).all(), f"'{mark}' outside a documented empty alignment"
        if al and full: assert ((d[why].to_numpy(str) == val) == dash).all(), "empty alignment (0 aligned) but a score"
        try: y = np.where(dash, str(NONE), x).astype(float)
        except ValueError as e: raise AssertionError(f"score not a number: {e}")
        assert np.isfinite(y).all(), "score not finite"; v += y / len(cols)
    m = np.full((len(rows), len(columns)), NONE); m[a, b] = v; return m
if __name__ == "__main__":
    import os, tempfile
    R, T = ["a", "b"], ["x", "y"]; H = "query\ttarget\tz\taligned\n"; ok = "a.pdb\tx\t1.5\t9\na\t/p/y.pdb\t2\t9\nb\tx\t3\t9\nb\ty\t-\t0\n"
    cases = {"good, one empty alignment": (H + ok, None), "unknown id": (H + ok.replace("b\ty", "b\tq"), "unknown id"), "pair twice": (H + ok.replace("b\ty", "b\tx"), "twice"),
        "pair missing": (H + ok[:ok.rindex("b\ty")], "pairs, expected"), "empty score": (H + ok.replace("\t2\t", "\t\t"), "not a number"), "nan": (H + ok.replace("\t2\t", "\tnan\t"), "not finite"), "inf": (H + ok.replace("\t2\t", "\tinf\t"), "not finite"),
        "word": (H + ok.replace("\t2\t", "\tNA?\t"), "not a number"), "dash but aligned": (H + ok.replace("-\t0", "-\t7"), "outside"), "score but 0 aligned": (H + ok.replace("3\t9", "3\t0"), "0 aligned"),
        "dash without the column": ((H + ok).replace("\taligned", "").replace("\t9\n", "\n").replace("\t0\n", "\n"), "outside")}
    for k, (text, want) in cases.items():
        p = tempfile.mktemp(); open(p, "w").write(text)
        try: m = read(p, 0, ["z"], R, T, True); got = None
        except AssertionError as e: got = str(e)
        os.unlink(p); assert (got is None) == (want is None) and (want is None or want in got), (k, got)
        if want is None: assert m.tolist() == [[1.5, 2], [3, NONE]]
    print(len(cases), "reader tests passed")
