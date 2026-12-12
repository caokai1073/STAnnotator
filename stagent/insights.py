"""Evidence for Claude's high-level review of an annotation (the six kinds of advice in advice.py):

  compartments    compartment(): outlines of where a lineage forms tissue (mucosa around the epithelium, the
                  muscularis where smooth muscle is dense, follicles where B cells cluster), from the cells
  taxonomy        type_confusion(): pairs of types the expression model cannot tell apart (merge candidates);
                  type_structure(): sub-clusters of one type with their genes and where they sit (split candidates)
  organization    spatial_profile(): per type, distance to the epithelium and to the muscle, regions, and the types
                  it neighbors more (or less) than expected
  context         sample_context(): what the sample is and what it is made of
  QC              qc_overview(): transcripts, cell density, Unassigned and mixed-lineage cells per tile, and marker
                  spillover next to the epithelium; registration(): offset between the nuclei on the image and the
                  cell centroids
  report          annotation_facts(): how the annotation was made, for the report
All of it reads the annotation; nothing is changed.
"""
import re
import numpy as np, pandas as pd
from scipy import ndimage
from scipy.spatial import cKDTree
from . import plausibility, markers, model, render, hetissue

FINE_UM = 10.0   # raster of compartment outlines
CLOSE_UM = 40.0  # gaps between a compartment's cells up to about this wide are closed


def _lineage(s, version=None):
    r = s.result(version)
    lut = np.array([s.lineage_of_type.get(t, t) for t in s.types], dtype=object)
    return r, np.array(s.types, dtype=object)[r["pred"]], lut[r["pred"]]


def _members(s, names, types, lineages):
    """Cells whose type, group or lineage is one of names."""
    want = set()
    for n in names:
        want |= set(s.type_groups.get(n, [n]))
    return np.isin(types, list(want)) | np.isin(lineages, list(names))


def _xy(s):
    return s.cells[["x", "y"]].to_numpy()


def _core_distance(s, mask, min_share=0.5):
    """Distance (um) of every cell to the nearest 'core' cell of mask (a member whose 15 nearest cells are mostly
    members), i.e. to where that lineage forms tissue; inf if there is none."""
    share = mask[s.knn()].mean(1)
    core = mask & (share >= min_share)
    if not core.any():
        return np.full(len(mask), np.inf)
    return cKDTree(_xy(s)[core]).query(_xy(s))[0]


# ---------------- compartments ----------------
def compartment(s, lineages, max_dist_um=30.0, min_share=0.5, min_cells=200, version=None):
    """Where the given lineages / types form tissue: cells within max_dist_um of their core, on a FINE_UM raster
    closed over CLOSE_UM gaps, hole-filled and smoothed; one polygon per piece holding >= min_cells cells (H&E
    level-0 pixels, a point every few um along the boundary)."""
    r, types, lin = _lineage(s, version)
    mask = _members(s, lineages, types, lin)
    if not mask.any():
        raise ValueError(f"no cells of {lineages}")
    inside = _core_distance(s, mask, min_share) <= max_dist_um
    px, py = s.cells.px.to_numpy(), s.cells.py.to_numpy()
    step = FINE_UM / s.he_um_per_px
    pad = int(CLOSE_UM / FINE_UM) + 3
    x0, y0 = px.min() - pad * step, py.min() - pad * step
    ix, iy = ((px - x0) / step).astype(int), ((py - y0) / step).astype(int)
    grid = np.zeros((iy.max() + pad + 1, ix.max() + pad + 1), bool)
    grid[iy[inside], ix[inside]] = True
    rad = int(round(CLOSE_UM / FINE_UM))
    yy, xx = np.mgrid[-rad:rad + 1, -rad:rad + 1]
    disk = xx ** 2 + yy ** 2 <= rad ** 2
    grid = ndimage.binary_fill_holes(ndimage.binary_closing(grid, disk))
    lab, n = ndimage.label(grid)
    cell_lab = lab[iy, ix]
    pieces, polys, area = [], [], 0
    for k in range(1, n + 1):
        cells = (cell_lab == k) & inside
        if cells.sum() < min_cells:
            continue
        poly = plausibility.smooth_outline(lab == k, x0, y0, step, sigma=1.5)
        if poly is None:
            continue
        polys.append(poly)
        pieces.append(cell_lab == k)
        area += int((lab == k).sum())
    if not polys:
        raise ValueError("no piece of that compartment holds enough cells; lower min_cells or raise max_dist_um")
    # the cells inside the outlines, as a region drawn with them holds them (session.set_region_shape), not those on
    # the raster's pixels: the smoothed outline cuts the edge a little differently (about 1% of the cells)
    from .regions import cells_in_polygon
    covered = np.zeros(len(px), bool)
    for poly in polys:
        covered[cells_in_polygon(px, py, poly)] = True
    comp = pd.Series(lin[covered]).value_counts(normalize=True).head(6).round(3)
    return {"polygons_px": polys, "n_pieces": len(polys), "n_cells": int(covered.sum()),
            "share_of_members_inside": round(float(mask[covered].sum() / mask.sum()), 3),
            "composition": comp.to_dict(), "area_mm2": round(area * (FINE_UM / 1000) ** 2, 2), "cells": covered}


def fig_compartment(s, comp, name, version=None):
    """The proposed outlines on the overview (H&E left, lineages right), for checking against the image."""
    sc = plausibility.scan(s, version)
    _, _, lin = _lineage(s, version)
    areas = [{"id": f"{name} {i + 1}" if len(comp["polygons_px"]) > 1 else name, "outline_px": p}
             for i, p in enumerate(comp["polygons_px"])]
    out = s.dir / "figures" / f"compartment_{re.sub(r'[^A-Za-z0-9]+', '_', name)}_v{sc['version']}.jpg"
    from .importer import image_of
    return render.tissue_overview(image_of(s.sample_id), s.cells.px.to_numpy(), s.cells.py.to_numpy(), lin,
                                  s.lineage_colors(), sc["grid"], areas, out, title=f"proposed {name}",
                                  image_kind=s.meta.get("image_kind", "H&E"), area_label="proposed outline")


# ---------------- taxonomy ----------------
def type_confusion(s, top=15, version=None):
    """Type pairs the expression model mixes up: for cells of type A, the mean probability of type B, both ways."""
    r = s.result(version)
    T = len(s.types)
    if T < 2 or not len(r["pred"]):
        return {"pairs": [], "note": "fewer than two cell types (or no cells): no pairs to compare"}
    P = np.exp(s.base(r["state"])["logp"].astype(np.float32))
    one = np.zeros((T, len(r["pred"])), np.float32)
    one[r["pred"], np.arange(len(r["pred"]))] = 1
    n = one.sum(1)
    M = (one @ P) / np.maximum(n, 1)[:, None]                       # M[a, b] = mean p(b) over cells labelled a
    second = np.argsort(-P, axis=1)[:, 1]
    rows = []
    for a in range(T):
        for b in range(a + 1, T):
            if n[a] < 30 or n[b] < 30:
                continue
            score = M[a, b] + M[b, a]
            rows.append({"types": [s.types[a], s.types[b]], "mutual_confusion": round(float(score), 3),
                         "a_as_b": round(float(M[a, b]), 3), "b_as_a": round(float(M[b, a]), 3),
                         "share_a_second_b": round(float(np.mean(second[r["pred"] == a] == b)), 3),
                         "same_lineage": s.lineage_of_type.get(s.types[a]) == s.lineage_of_type.get(s.types[b]),
                         "n": [int(n[a]), int(n[b])]})
    rows.sort(key=lambda x: -x["mutual_confusion"])
    return {"pairs": rows[:top], "note": "mutual_confusion = mean p(B) in A cells + mean p(A) in B cells; above "
                                         "~0.3 the panel hardly separates them (merge, or sharper markers)"}


def type_structure(s, cell_type, resolution=0.5, max_cells=30000, version=None):
    """Sub-clusters of one type: size, genes that set each apart, and where it lies (distance to the epithelium,
    regions, how strongly its cells neighbor each other)."""
    r, types, lin = _lineage(s, version)
    # a cell type as itself; a group of the list (not a type): all its types' cells
    members = [cell_type] if cell_type in set(types) else list((s.type_groups or {}).get(cell_type) or [cell_type])
    mask = np.isin(types, members)
    rows = np.where(mask)[0]
    if len(rows) < 100:
        raise ValueError(f"{cell_type}: {len(rows)} cells, too few to sub-cluster")
    if len(rows) > max_cells:
        rows = np.sort(np.random.default_rng(0).choice(rows, max_cells, replace=False))
    Xn = model.lognorm(s.counts[rows])
    g, nbr = markers._graph(Xn)
    sub = markers._leiden(g, nbr, resolution, 0)
    if len(np.unique(sub)) < 2:  # (one sub-cluster: no rest to set it against)
        return {"cell_type": cell_type, "n_cells": int(mask.sum()), "subclusters": [],
                "note": f"one sub-cluster at resolution {resolution}: the type looks uniform here; a higher "
                        "resolution may still split it"}
    det = (s.counts[rows] > 0).astype(np.float32).tocsr()
    lev = _Levels(s, types, members, rows)
    depth = s.cells.depth_um.to_numpy()[rows]
    reg = r["region"][rows]
    xy = _xy(s)[rows]
    nn = cKDTree(xy).query(xy, k=min(11, len(rows)))[1][:, 1:]
    out = []
    for c in np.unique(sub):
        m = sub == c
        if m.sum() < 0.05 * len(rows):
            continue
        a = np.asarray(det[m].mean(0)).ravel()
        b = np.asarray(det[~m].mean(0)).ravel()
        sc = (a - b) * np.log2((a + 0.02) / (b + 0.02))
        top = [i for i in np.argsort(-sc)[:6] if a[i] > b[i]]
        genes = [{"gene": s.panel[i], "in": round(float(a[i]), 2), "rest": round(float(b[i]), 2)} | lev.gene(i, m)
                 for i in top]
        coherence = float((sub[nn[m]] == c).mean() / max(m.mean(), 1e-6))
        out.append({"subcluster": f"{cell_type} /{int(c)}", "n_cells": int(m.sum()), "share": round(float(m.mean()), 3),
                    "top_genes": genes, **lev.verdict(genes, m),
                    "depth_um_median": None if np.isnan(depth[m]).all() else round(float(np.nanmedian(depth[m])), 1),
                    "regions": pd.Series(reg[m]).value_counts(normalize=True).head(3).round(2).to_dict(),
                    "spatial_clustering": round(coherence, 2)})
    return {"cell_type": cell_type, "n_cells": int(mask.sum()), "subclusters": out,
            "note": "spatial_clustering = how much more often a sub-cluster's cells neighbor each other (among this "
                    "type's cells) than chance (1 = mixed, >1.5 = sits apart: a candidate subtype). Each top gene's "
                    "counts = its mean count per cell in the sub-cluster, source = the other type of this annotation "
                    "with the most counts of it and its mean count there, given only when that type has more of it "
                    "than this whole type (no source: a gene of this type itself). below_source: the sub-cluster's genes of other "
                    "types are detected but at a fraction of those types' counts while it keeps this type's own genes: "
                    "not a hidden type (transcripts of neighboring cells, or a state of this type); a type missing from "
                    "the annotation has no source, so its genes are not compared"}


class _Levels:
    """Counts of a gene in a sub-cluster against the type of the annotation that has most of it (its source), and
    whether the sub-cluster keeps the genes of its own type: the test of a hidden type against transcripts spilled
    over from neighboring cells (detected often, but at a fraction of the source's counts)."""
    MIN_SOURCE = 50      # cells of a type to count as a source
    LOW = 0.35           # counts at most this share of the source's: below its level
    KEEPS = 0.6          # own genes at least this share of the whole type's counts: the sub-cluster keeps them

    NEAR_UM = 12         # a source cell this close: a neighbor whose transcripts can spill over
    ENRICH = 1.5         # sub-cluster cells with a source neighbor at least this many times as often as the rest

    def __init__(self, s, types, members, rows):
        self.X = s.counts.tocsc()
        self.xy = _xy(s)
        self.types = types.astype(str)
        self._tree = {}
        self.rows = rows
        names, code = np.unique(types.astype(str), return_inverse=True)
        self.names, self.code = names, code
        self.n = np.bincount(code, minlength=len(names)).astype(float)
        self.own = np.isin(names, list(members))
        self.ok = (self.n >= self.MIN_SOURCE) & ~self.own
        self.panel = list(s.panel)
        self._mean = {}
        # the type's own genes: most counts in its cells against all other cells (top 5 of those detected in >= 30%)
        inside = np.isin(types, list(members))
        tot_in = np.asarray(s.counts[inside].mean(0)).ravel()
        tot_out = np.asarray(s.counts[~inside].mean(0)).ravel()
        frac = np.asarray((s.counts[inside] > 0).mean(0)).ravel()
        score = np.where(frac >= 0.3, np.log2((tot_in + 0.05) / (tot_out + 0.05)), -np.inf)
        self.own_genes = [i for i in np.argsort(-score)[:5] if np.isfinite(score[i])]
        self.own_level = tot_in

    def mean_by_type(self, i):
        if i not in self._mean:
            col = self.X[:, i].toarray().ravel()
            self._mean[i] = np.bincount(self.code, weights=col, minlength=len(self.names)) / np.maximum(self.n, 1)
        return self._mean[i]

    def gene(self, i, m):
        lv = float(self.X[self.rows[m], i].mean())
        by = np.where(self.ok, self.mean_by_type(i), -1)
        j = int(np.argmax(by))
        if by[j] <= 0 or by[j] <= float(self.own_level[i]):  # (a gene of this type itself: no other type is its source,
            return {"counts": round(lv, 1)}                  # e.g. a fibroblast's Tcf21 is not "from" plasma cells)
        return {"counts": round(lv, 1), "source": str(self.names[j]), "source_counts": round(float(by[j]), 1)}

    def near(self, source, cells):
        """Share of cells with a cell of type source within NEAR_UM."""
        if source not in self._tree:
            self._tree[source] = cKDTree(self.xy[self.types == source])
        d, _ = self._tree[source].query(self.xy[cells], k=1, distance_upper_bound=self.NEAR_UM)
        return float(np.isfinite(d).mean())

    def verdict(self, genes, m):
        """below_source when the sub-cluster's genes of other types are mostly far below their source type's counts
        while it keeps its own type's genes (at least 2 of them at >= KEEPS of the type's counts): not hidden cells of
        that source type, but transcripts of neighboring cells or a state of this type. Reports own_genes and, per
        source, the share of cells with a source cell within NEAR_UM (sub-cluster vs rest of the type): spillover
        when the sub-cluster sits next to its source more often."""
        foreign = [g for g in genes if g.get("source_counts") and g["source_counts"] > g["counts"]]
        low = [g for g in foreign if g["counts"] <= self.LOW * g["source_counts"]]
        if not self.own_genes or not foreign:
            return {}
        keep = [float(self.X[self.rows[m], i].mean()) / max(float(self.own_level[i]), 1e-9) for i in self.own_genes]
        out = {"own_genes": ", ".join(f"{self.panel[i]} {round(k, 2)}" for i, k in zip(self.own_genes, keep))}
        if not low:
            return out
        inside, rest = self.rows[m], self.rows[~m]
        nb = {src: (self.near(src, inside), self.near(src, rest)) for src in dict.fromkeys(g["source"] for g in low)}
        out["source_neighbors"] = ", ".join(f"{k} {a:.2f} vs {b:.2f}" for k, (a, b) in nb.items())
        kept = sum(k >= self.KEEPS for k in keep) >= 2
        if kept and len(low) >= max(1, (2 * len(foreign) + 2) // 3):
            near = [k for k, (a, b) in nb.items() if a >= self.ENRICH * max(b, 0.02)]
            out["below_source"] = (
                f"{', '.join(g['gene'] for g in low)} at "
                f"{', '.join(str(round(g['counts'] / g['source_counts'], 2)) for g in low)} of the counts of "
                f"{', '.join(dict.fromkeys(g['source'] for g in low))}, while it keeps this type's own genes: not hidden "
                + ("cells of those types but their transcripts (it sits next to " + ", ".join(near) + " more often than "
                   "the rest of the type)" if near else "cells of those types (their transcripts or a state of this type)"))
        return out


# ---------------- spatial organization ----------------
def spatial_profile(s, version=None, min_cells=50):
    """Per type: distance to the epithelium and to the smooth muscle (quartiles, um), regions, and the types among
    its 15 nearest cells more / less often than expected."""
    r, types, lin = _lineage(s, version)
    depth = s.cells.depth_um.to_numpy()
    smc = _members(s, [l for l in s.lineages if "muscle" in l.lower()] or ["Smooth muscle cells"], types, lin)
    dmus = _core_distance(s, smc) if smc.any() else np.full(len(types), np.nan)
    code = r["pred"]
    T = len(s.types)
    nn = s.knn()
    counts = np.zeros((T, T))
    np.add.at(counts, (np.repeat(code, nn.shape[1]), code[nn].ravel()), 1)
    freq = np.bincount(code, minlength=T) / len(code)
    enrich = np.log2((counts / np.maximum(counts.sum(1, keepdims=True), 1) + 1e-4) / (freq[None, :] + 1e-4))
    q = lambda v: None if np.all(~np.isfinite(v)) else [round(float(x), 1) for x in np.nanpercentile(v[np.isfinite(v)], [25, 50, 75])]
    out = []
    for t in range(T):
        m = code == t
        if m.sum() < min_cells:
            continue
        order = np.argsort(-enrich[t])
        out.append({"cell_type": s.types[t], "n": int(m.sum()), "lineage": s.lineage_of_type.get(s.types[t]),
                    "dist_epithelium_um_q": q(depth[m]), "dist_muscle_um_q": q(dmus[m]),
                    "regions": pd.Series(r["region"][m]).value_counts(normalize=True).head(3).round(2).to_dict(),
                    "neighbors_more": [{"type": s.types[o], "log2": round(float(enrich[t, o]), 2)} for o in order[:4]
                                       if o != t and enrich[t, o] > 0.5][:3],
                    "neighbors_less": [{"type": s.types[o], "log2": round(float(enrich[t, o]), 2)}
                                       for o in order[::-1][:6] if freq[o] > 0.01 and enrich[t, o] < -1][:3]})
    return {"types": out, "note": "distances are from the cell to where epithelium / smooth muscle form tissue; "
                                  "log2 = neighbor share vs the type's share of all cells"}


# ---------------- context ----------------
def sample_context(s, version=None):
    r, types, lin = _lineage(s, version)
    meta = {k: v for k, v in s.meta.items() if k not in ("he_path", "bundle_dir", "source", "has_pathologist_regions")}
    return {"sample": meta, "method": s.scheme["kind"], "n_cells": len(types),
            "lineages": pd.Series(lin).value_counts(normalize=True).round(3).to_dict(),
            "top_types": pd.Series(types).value_counts(normalize=True).head(15).round(3).to_dict(),
            "regions_drawn": s.region_names(version),
            "source": s.meta.get("source", {}).get("kind"),
            "organ": hetissue.guess_organ(s)}   # for tissue_priors(organ)


# ---------------- QC ----------------
def _mixed(L):
    """Cells the model gives two lineages >= 0.3 each (L: cells x lineages); none with a single lineage (a sample not
    annotated yet, or a marker list of one lineage)."""
    if L.shape[1] < 2:
        return np.zeros(L.shape[0], bool)
    top2 = np.sort(L, 1)[:, -2:]
    return (top2[:, 0] >= 0.3) & (top2[:, 1] >= 0.3)


def qc_overview(s, version=None):
    """Per tile: median transcripts per cell, cells per mm2, Unassigned and mixed-lineage shares; hotspots; and
    epithelial-marker spillover into nearby non-epithelial cells."""
    r, types, lin = _lineage(s, version)
    g = plausibility.grid(s)
    ti, tj = plausibility.tile_index(s, g)
    key = ti * g["nx"] + tj
    P = np.exp(s.base(r["state"])["logp"].astype(np.float32))
    lut = np.array([s.lineage_of_type.get(t, t) for t in s.types], dtype=object)
    names = sorted(set(lut))
    mixed = _mixed(np.stack([P[:, lut == n].sum(1) for n in names], 1))
    df = pd.DataFrame({"tile": key, "counts": s.cells.total_counts.to_numpy(), "unassigned": np.isin(types, markers.NO_TYPE),
                       "low_conf": r["conf"] < 0.5, "mixed": mixed})
    agg = df.groupby("tile").agg(n=("counts", "size"), counts=("counts", "median"), unassigned=("unassigned", "mean"),
                                 low_conf=("low_conf", "mean"), mixed=("mixed", "mean"))
    agg = agg[agg.n >= 50]
    tile_mm2 = (g["tile_um"] / 1000) ** 2
    agg["density"] = agg.n / tile_mm2
    name = lambda k: plausibility.tile_name(g, int(k) // g["nx"], int(k) % g["nx"])
    med = agg.median()
    have = set(agg.index)  # tiles at the tissue edge are only partly covered: no density call there
    interior = np.array([all(k + d in have for d in (-1, 1, -g["nx"], g["nx"])) for k in agg.index])
    hot = {"low_transcripts": [name(k) for k in agg.index[agg.counts < 0.4 * med.counts]][:12],
           "low_density": [name(k) for k in agg.index[(agg.density < 0.35 * med.density) & interior]][:12],
           "many_unassigned": [name(k) for k in agg.index[agg.unassigned > max(3 * med.unassigned, 0.15)]][:12],
           "many_mixed": [name(k) for k in agg.index[agg.mixed > max(3 * med.mixed, 0.1)]][:12]}
    spill = None
    gi = {x.upper(): i for i, x in enumerate(s.panel)}
    idx = [gi[x] for x in ("EPCAM", "KRT8", "KRT19", "KRT20") if x in gi]
    epi = _members(s, [l for l in s.lineages if "epith" in l.lower()], types, lin)
    if idx and epi.any():
        d = s.cells.depth_um.to_numpy()
        hit = np.asarray((s.counts[:, idx] > 0).sum(1)).ravel() > 0
        bins = {"<10 um": d < 10, "10-30 um": (d >= 10) & (d < 30), ">60 um": d > 60}
        spill = {k: round(float(hit[~epi & m].mean()), 3) for k, m in bins.items() if (~epi & m).sum() > 100}
    return {"tile_um": g["tile_um"], "sample_median": {"transcripts_per_cell": float(med.counts),
                                                       "cells_per_mm2": round(float(med.density)),
                                                       "unassigned": round(float(med.unassigned), 3),
                                                       "mixed_lineage": round(float(med.mixed), 3)},
            "hotspot_tiles": hot,
            "epithelial_marker_in_non_epithelial_cells_by_distance": spill,
            "note": "mixed = the model gives two lineages >= 0.3 each (doublets, spillover or transitions); a share "
                    "of non-epithelial cells with epithelial markers that falls with distance indicates spillover"}


def fig_qc(s, version=None):
    """Four tile maps: transcripts per cell, cell density, Unassigned share, mixed-lineage share."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    r, types, lin = _lineage(s, version)
    g = plausibility.grid(s)
    ti, tj = plausibility.tile_index(s, g)
    P = np.exp(s.base(r["state"])["logp"].astype(np.float32))
    lut = np.array([s.lineage_of_type.get(t, t) for t in s.types], dtype=object)
    mixed = _mixed(np.stack([P[:, lut == n].sum(1) for n in sorted(set(lut))], 1))
    vals = {"median transcripts per cell": s.cells.total_counts.to_numpy().astype(float),
            "cells per tile": np.ones(len(types)), "Unassigned share": np.isin(types, markers.NO_TYPE).astype(float),
            "mixed-lineage share": mixed.astype(float)}
    fig, axs = plt.subplots(2, 2, figsize=(12, 12 * g["ny"] / max(g["nx"], 1) * 0.55 + 1.5))
    n = np.zeros((g["ny"], g["nx"]))
    np.add.at(n, (ti, tj), 1)
    for ax, (title, v) in zip(axs.ravel(), vals.items()):
        acc = np.zeros((g["ny"], g["nx"]))
        if title.startswith("median"):
            df = pd.DataFrame({"i": ti, "j": tj, "v": v}).groupby(["i", "j"]).v.median()
            for (i, j), x in df.items():
                acc[i, j] = x
        elif title == "cells per tile":
            acc = n.copy()
        else:
            np.add.at(acc, (ti, tj), v)
            acc = acc / np.maximum(n, 1)
        acc[n < 50] = np.nan
        im = ax.imshow(acc, cmap="viridis", interpolation="nearest")
        ax.set_title(title, fontsize=9)
        ax.set_xticks(range(g["nx"]), g["cols"], fontsize=5); ax.set_yticks(range(g["ny"]), g["rows"], fontsize=5)
        ax.xaxis.tick_top()
        plt.colorbar(im, ax=ax, fraction=0.03)
    out = s.dir / "figures" / f"qc_v{r['state']['version']}.jpg"
    plt.tight_layout(); plt.savefig(out, dpi=90, pil_kwargs={"quality": 82}); plt.close()
    return str(out)


def _nuclei(img, kind):
    """Nuclear signal of an image tile: hematoxylin optical density (Ruifrok-Johnston) of an H&E, or the DAPI."""
    if kind != "H&E":
        return img[..., 0]
    od = -np.log((img + 1) / 256.0)
    M = np.array([[0.65, 0.70, 0.29], [0.07, 0.99, 0.11], [0.27, 0.57, 0.78]])
    M = M / np.linalg.norm(M, axis=1, keepdims=True)
    return (od.reshape(-1, 3) @ np.linalg.inv(M))[:, 0].reshape(img.shape[:2])


def registration(s, n_windows=40, window_um=400.0, max_shift_um=25.0):
    """Offset between the nuclei on the image (hematoxylin of the H&E, or DAPI) and the cell centroids, from the
    cross-correlation of the two in windows spread over the tissue: the mean over windows (one window alone is noisy,
    crypts repeat), and an affine fit of the per-window offsets against position, which shows a scale or rotation
    error (offsets that grow across the section) that a single shift misses."""
    if not len(s.cells):
        raise ValueError("this sample has no cells (an H&E only): no registration to check")
    kind = s.meta.get("image_kind", "H&E")
    from .importer import image_of
    from . import visium
    if visium.is_bins(s.meta):
        return {"error": visium.NO_REGISTRATION_CHECK}
    if not image_of(s.sample_id) or kind == "none":
        return {"error": "this sample has no image"}
    sl = render.slide(image_of(s.sample_id))
    px, py = s.cells.px.to_numpy(), s.cells.py.to_numpy()
    g = plausibility.grid(s)
    ti, tj = plausibility.tile_index(s, g)
    cnt = pd.Series(ti * g["nx"] + tj).value_counts()
    tiles = cnt.index[cnt.to_numpy() >= 0.3 * cnt.iloc[0]].to_numpy()  # tissue-dense tiles all over the section
    tiles = np.random.default_rng(0).choice(tiles, min(n_windows, len(tiles)), replace=False)
    half = window_um / s.he_um_per_px / 2
    W = int(window_um)            # 1 um per pixel
    R = int(max_shift_um)
    c0 = W // 2
    total = np.zeros((2 * R + 1, 2 * R + 1))
    shifts = []
    for k in tiles:
        i, j = int(k) // g["nx"], int(k) % g["nx"]
        cx, cy = g["x0"] + (j + 0.5) * g["tile_px"], g["y0"] + (i + 0.5) * g["tile_px"]
        img = np.asarray(sl.read(cx - half, cy - half, cx + half, cy + half, W, W)).astype(np.float32)
        nuc = ndimage.gaussian_filter(_nuclei(img, kind), 2)
        m = (px > cx - half) & (px < cx + half) & (py > cy - half) & (py < cy + half)
        if m.sum() < 100:
            continue
        pts = np.zeros((W, W))
        u = ((px[m] - (cx - half)) / (2 * half) * W).astype(int).clip(0, W - 1)
        v = ((py[m] - (cy - half)) / (2 * half) * W).astype(int).clip(0, W - 1)
        np.add.at(pts, (v, u), 1)
        pts = ndimage.gaussian_filter(pts, 3)
        nuc, pts = (nuc - nuc.mean()) / (nuc.std() + 1e-9), (pts - pts.mean()) / (pts.std() + 1e-9)
        cc = np.fft.fftshift(np.real(np.fft.ifft2(np.fft.fft2(nuc) * np.conj(np.fft.fft2(pts))))) / W ** 2
        win = cc[c0 - R:c0 + R + 1, c0 - R:c0 + R + 1]
        total += win
        dy, dx = np.unravel_index(np.argmax(win), win.shape)
        shifts.append({"tile": plausibility.tile_name(g, i, j), "dx_um": int(dx - R), "dy_um": int(dy - R),
                       "n_cells": int(m.sum()), "correlation": round(float(win.max()), 3),
                       "_mm": ((cx - g["x0"]) * s.he_um_per_px / 1000, (cy - g["y0"]) * s.he_um_per_px / 1000)})
    if not shifts:
        return {"error": "no window with enough cells"}
    total /= len(shifts)
    dy, dx = np.unravel_index(np.argmax(total), total.shape)
    dx, dy = int(dx - R), int(dy - R)
    edge = abs(dx) == R or abs(dy) == R
    off = np.array([[x["dx_um"], x["dy_um"]] for x in shifts], float)
    pos = np.array([x.pop("_mm") for x in shifts])
    spread = float(np.median(np.hypot(*(off - [dx, dy]).T)))
    fit = None
    if len(shifts) >= 8:
        X = np.c_[pos, np.ones(len(pos))]
        coef = np.linalg.lstsq(X, off, rcond=None)[0]   # offset = pos_mm @ A + b
        resid = float(np.median(np.hypot(*(off - X @ coef).T)))
        A = coef[:2].T / 1000                            # um of offset per um of position
        w, h = (np.array([g["nx"], g["ny"]]) * g["tile_um"]) / 1000
        corners = np.array([[0, 0], [w, 0], [0, h], [w, h]])
        at = np.c_[corners, np.ones(4)] @ coef
        fit = {"scale_x": round(1 + float(A[0, 0]), 5), "scale_y": round(1 + float(A[1, 1]), 5),
               "rotation_deg": round(float(np.degrees((A[1, 0] - A[0, 1]) / 2)), 3),
               "median_residual_um": round(resid, 1),
               "offset_at_corners_um": {n: [round(float(a), 1) for a in v]
                                        for n, v in zip(("top left", "top right", "bottom left", "bottom right"), at)},
               "max_offset_um": round(float(np.hypot(*at.T).max()), 1),
               # moving every cell by A @ (p - origin) + b (H&E level-0 pixels) puts it on its nucleus
               "correction_px": {"origin": [g["x0"], g["y0"]], "A": A.tolist(),
                                 "b": (coef[2] / s.he_um_per_px).tolist()}}
    return {"image": kind, "offset_um": {"dx": dx, "dy": dy, "length": round(float(np.hypot(dx, dy)), 1)},
            "correlation_at_offset": round(float(total.max()), 3), "correlation_at_zero": round(float(total[R, R]), 3),
            "offset_at_search_limit": edge, "window_spread_um": round(spread, 1), "affine_fit": fit, "windows": shifts,
            "note": "offset = where the image's nuclei sit relative to the cell centroids (image minus cells, um; +dx = "
                    "right, +dy = down). Below ~5 um is normal (nucleus vs cell centroid). If the affine fit's residual is much "
                    "smaller than window_spread_um, the offset changes across the section (scale_x/scale_y != 1 or a "
                    "rotation); a max offset above ~8 um suggests redoing the registration"}


# ---------------- report ----------------
def annotation_facts(s, version=None):
    """How this annotation was made: method and its inputs, priors, corrections, regions, history."""
    st = s.state(version)
    sch = {k: v for k, v in s.scheme.items() if k in ("kind", "resolution", "reference", "existing", "n_shared_genes")}
    if s.scheme["kind"] == "markers":
        sch["marker_list"] = s.scheme.get("text")
    from . import constraints as cmod
    return {"sample": {k: v for k, v in s.meta.items() if k in ("sample_id", "description", "n_cells", "n_genes",
                                                                   "image_kind", "he_um_per_px")},
            "session": s.id, "version": st["version"], "scheme": sch, "n_types": len(s.types),
            "priors": [cmod.describe(c) + f'  ("{c.get("text", "")}")' for c in st["constraints"]],
            "corrections": [{"label": c["label"], "n_cells": len(c["cells"]), "text": c.get("text", "")}
                            for c in st.get("corrections", [])],
            "regions": s.region_names(version), "history": s.history()[-15:],
            "types_not_found": s.types_not_found(version)}
