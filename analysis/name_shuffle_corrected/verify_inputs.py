"""Check all backbones and label permutations against the corrected domains."""
from pathlib import Path
from collections import Counter
from common import ids

data = Path(__import__("os").path.expanduser("~")+"/vabench/data")
source = data / "b2fix/dom"
files = {path.name for path in source.iterdir()}
assert {Path(name).stem for name in files} == set(ids)
variants = ["true", "perm", "rand", "ala"]
for variant in variants:
    assert {path.name for path in (data / "why" / variant).iterdir()} == files


def read(path):
    lines = [s for s in path.read_text().splitlines() if s[:6] in ("ATOM  ", "HETATM")
             and s[12:16] in (" N  ", " CA ", " C  ", " O  ")]
    coords = [(s[12:16], s[21:27], s[30:54]) for s in lines]
    names = [s[17:20] for s in lines if s[12:16] == " CA "]
    return coords, names


total = changed = 0
for name in sorted(files):
    coords, original = read(source / name)
    assert original, name
    for variant in variants:
        other, labels = read(data / "why" / variant / name)
        assert coords == other, (name, variant)
        if variant == "true":
            assert labels == original, name
        if variant == "perm":
            assert Counter(labels) == Counter(original), name
            changed += sum(x != y for x, y in zip(original, labels))
            total += len(original)
        if variant == "ala":
            assert set(labels) == {"ALA"}, name
print(len(files), "domains verified,", changed, "of", total, "CA names changed")
