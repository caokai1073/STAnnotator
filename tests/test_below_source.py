"""insights._Levels (type_structure's below_source): a sub-cluster whose genes of another type are detected at a
fraction of that type's counts while it keeps its own type's genes is not hidden cells of that type; a sub-cluster that
is the other type (its genes at the source's counts, its own type's genes lost) is not flagged. Synthetic counts."""
import numpy as np, pandas as pd, scipy.sparse as sp
from types import SimpleNamespace
from stagent import insights

rng = np.random.default_rng(0)
panel = ["FIB1", "FIB2", "FIB3", "PLA1", "PLA2", "PLA3"]
n_fib, n_pla = 3000, 1000
types = np.array(["Fibroblasts"] * n_fib + ["Plasma cells"] * n_pla, dtype=object)
X = np.zeros((n_fib + n_pla, len(panel)))
X[:n_fib, :3] = rng.poisson(5, (n_fib, 3))                 # fibroblast genes in fibroblasts
X[n_fib:, 3:] = rng.poisson(8, (n_pla, 3))                 # plasma genes in plasma cells
spill = np.arange(0, 600)                                  # fibroblasts with plasma transcripts at a quarter of the level
X[spill, 3:] = rng.poisson(2, (len(spill), 3))
hidden = np.arange(600, 1000)                              # plasma cells hidden in the fibroblasts: plasma level, no fibroblast genes
X[hidden, :3] = rng.poisson(0.2, (len(hidden), 3))
X[hidden, 3:] = rng.poisson(8, (len(hidden), 3))
xy = rng.uniform(0, 3000, (len(types), 2))
s = SimpleNamespace(counts=sp.csr_matrix(X), panel=panel, cells=pd.DataFrame({"x": xy[:, 0], "y": xy[:, 1]}))
rows = np.arange(n_fib)
lev = insights._Levels(s, types, ["Fibroblasts"], rows)


def verdict(cells):
    m = np.isin(rows, cells)
    genes = [{"gene": panel[i]} | lev.gene(i, m) for i in (3, 4, 5)]
    return genes, lev.verdict(genes, m)


g, v = verdict(spill)
assert all(x["source"] == "Plasma cells" for x in g), g
assert "below_source" in v, v
g, v = verdict(hidden)
assert "below_source" not in v, v
# a gene of the type itself has no source, though another type (plasma cells, 1,000 cells) has some of it: a
# fibroblast's own gene is not "from" plasma cells (Windows reviewer, 0.2.66: Tcf21 shown with source Plasma cells)
X2 = X.copy()
X2[n_fib:, 0] = rng.poisson(0.5, n_pla)                    # plasma cells with a little of FIB1
s2 = SimpleNamespace(counts=sp.csr_matrix(X2), panel=panel, cells=s.cells)
lev2 = insights._Levels(s2, types, ["Fibroblasts"], rows)
m = np.isin(rows, spill)
assert "source" not in lev2.gene(0, m), lev2.gene(0, m)
assert lev2.gene(3, m)["source"] == "Plasma cells", lev2.gene(3, m)
print("ok", v)
