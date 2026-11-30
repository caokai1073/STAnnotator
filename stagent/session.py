"""Annotation session with an append-only version history.

A version is fully described by (sample, region state, constraints, corrections). Corrections are cells the
user labeled by hand: they are locked to that label and also retrain the expression model, so every other
cell is re-predicted (the model iterates). Expression-model outputs are cached per set of corrections.
Session directory (work/sessions/<session_id>/):
  session.json        sample id, creation time
  versions/vNNNN.json one file per version: parent, action, message, regions, constraints, corrections
  base/<key>.npy      expression-model log-probabilities for one set of corrections ("init" = none)
  selections/         areas the user selected on the map (cell ids)
  verdicts.jsonl      reviewer verdicts on conflict cells; suggestions.jsonl rule suggestions
  figures/, exports/
"""
import hashlib, json, os, re, shutil, threading, time, uuid
from contextlib import contextmanager
from datetime import datetime
from pathlib import Path
import numpy as np, pandas as pd, scipy.sparse as sp
from scipy.spatial import cKDTree
from . import config, osutil, vocab, markers, regions as regmod, constraints as cmod, conflicts as confmod, render
from .osutil import dump_json

import weakref
_COUNTS, _COUNTS_LOCK = weakref.WeakValueDictionary(), threading.Lock()


def shared_counts(sample_dir):
    """The counts matrix of a sample, one copy in memory for every annotation open on it (the app keeps a few open,
    and the agent its own: a CosMx 6K or Visium HD matrix is gigabytes). Kept while an annotation holds it; a
    replaced counts file (re-import) is read again. Never changed in place: the annotations share it."""
    f = Path(sample_dir) / "counts.npz"
    st = f.stat()
    key = (str(f.resolve()), st.st_mtime_ns, st.st_size)
    with _COUNTS_LOCK:
        X = _COUNTS.get(key)
        if X is None:
            X = sp.load_npz(f).tocsr()
            if not X.has_canonical_format:  # sorted, no duplicates: no later operation reorders it in place
                X.sum_duplicates()
            _COUNTS[key] = X
        return X

AGENT_GAP_S = 90  # the agent's changes this close together belong to one request (one Undo)
NOT_ANNOTATED = "Not annotated"  # the one label of a sample's placeholder (method "none", see Session.create)


def _tag(s):
    return hashlib.md5(str(s).encode()).hexdigest()[:8]


# Kept in memory per open annotation (the rest is on disk and read again when needed): the results of the last
# KEEP_RESULTS versions viewed, the expression model output of the last KEEP_BASES, the marker steps of the last KEEP_MRES.
KEEP_RESULTS, KEEP_BASES, KEEP_MRES = 4, 2, 3


def _keep_last(d, n):
    """Drop the oldest entries of an insertion-ordered dict beyond n."""
    while len(d) > n:
        d.pop(next(iter(d)))


def _now():
    return datetime.now().isoformat(timespec="seconds")


def knn_mode(knn, n_cells=None, n_genes=None, tree=None, n_types=None, nnz=None):
    """The neighbor search of a marker annotation: the one asked for, else "exact", or "approx" from
    markers.KNN_APPROX_CELLS cells when the estimate of the annotation with it is at most 1 / markers.KNN_APPROX_SPEEDUP
    of the one with "exact". The estimate is timing.estimate(reference=True): from this computer's kind of exact
    search (GPU or CPU) and memory only, not from its timed runs or free memory, so the default is the same every time
    on this computer (an annotation run again gives the same labels)."""
    if knn in (None, ""):
        if (n_cells or 0) < markers.KNN_APPROX_CELLS:
            return markers.KNN
        from . import timing
        sec = {k: timing.estimate(n_cells, n_genes or 0, tree, "auto", k, n_types, nnz, reference=True)["seconds"]
               for k in ("exact", "approx")}
        return "approx" if markers.KNN_APPROX_SPEEDUP * sec["approx"] <= sec["exact"] else markers.KNN
    if knn not in ("exact", "approx"):
        raise vocab.VocabError("knn must be 'exact' or 'approx'")
    return knn


def _clean(v):
    return None if v in ("nan", "", None) else v


def panel_genes(sample_id=None):
    """Genes of a sample's panel (column order of its counts.npz). Without a sample: the first imported sample's
    panel (all samples of a dataset normally share one panel)."""
    if sample_id is None and config.SAMPLES.exists():
        sample_id = next((d.name for d in sorted(config.SAMPLES.iterdir()) if (d / "genes.txt").exists()), None)
    if sample_id is not None and (config.SAMPLES / str(sample_id) / "genes.txt").exists():
        return config.read_genes(config.SAMPLES / str(sample_id) / "genes.txt")
    return pd.read_csv(config.HOME / "genes.csv", header=None)[0].tolist()  # lab-server bundles


def filtered_genes(sample_id):
    """Genes of the panel that the sample's filter deleted (qcfilter.py)."""
    if sample_id is None or not (config.SAMPLES / str(sample_id) / "meta.json").exists():
        return []
    return (json.load(open(config.SAMPLES / str(sample_id) / "meta.json")).get("filter") or {}).get("genes_removed", [])


def sample_cell_ids(sample_id):
    """A sample's original cell ids, in its cell order."""
    c = pd.read_parquet(config.SAMPLES / str(sample_id) / "cells.parquet")
    if "cell_id" in c:
        return c.cell_id.astype(str).to_numpy()
    import pyarrow.parquet as pq  # lab-server bundles: ids from the merged obs table
    names = pq.read_table(config.WORK / "obs_all.parquet", columns=["NAME"]).column(0).to_numpy()
    return names[c.cell.to_numpy()].astype(str)


def list_samples():
    rows = []
    for d in sorted(config.SAMPLES.iterdir()) if config.SAMPLES.exists() else []:
        if (d / "meta.json").exists():
            m = json.load(open(d / "meta.json"))
            rows.append({k: _clean(m.get(k)) for k in ["sample_id", "name", "description", "disease", "location", "inflammation",
                                                         "ulceration", "n_cells", "has_pathologist_regions"]}
                        | {"has_he": m.get("he_path") is not None, "image_only": bool(m.get("image_only"))})
    return pd.DataFrame(rows)


def list_sessions():
    rows = []
    if config.SESSIONS.exists():
        for d in sorted(config.SESSIONS.iterdir()):
            if (d / "session.json").exists():
                s = json.load(open(d / "session.json"))
                rows.append({k: s[k] for k in ("session_id", "sample_id", "created_at")}
                            | {"method": s.get("method", "reference"), "n_versions": len(list((d / "versions").glob("v*.json"))),
                               "loaded": bool(s.get("loaded_from")), "name": s.get("name") or ""})
    return pd.DataFrame(rows)


def rename_session(session_id, name):
    """Name an annotation as the app lists it ("" for no name); its id, folder and versions stay."""
    f = config.SESSIONS / str(session_id) / "session.json"
    if "/" in str(session_id) or ".." in str(session_id) or not f.exists():
        raise ValueError(f"no annotation {session_id!r}")
    name = " ".join(str(name or "").split())
    if len(name) > 80:
        raise ValueError("the name is longer than 80 characters")
    info = json.load(open(f))
    if name:
        info["name"] = name
    else:
        info.pop("name", None)
    dump_json(info, f, indent=1)
    return {"session_id": session_id, "name": name}


def placeholder(sample_id):
    """The sample's placeholder session (method "none"), the latest if several, or None."""
    t = list_sessions()
    t = t[(t.sample_id == str(sample_id)) & (t.method == "none")] if len(t) else t
    return t.sort_values("created_at").session_id.iloc[-1] if len(t) else None


class Session:
    def __init__(self, session_id):
        self.id = session_id
        self.dir = config.SESSIONS / session_id
        info = json.load(open(self.dir / "session.json"))
        self.sample_id = info["sample_id"]
        sd = config.SAMPLES / self.sample_id
        self.meta = json.load(open(sd / "meta.json"))
        ds_path = config.SAMPLES / "dataset.json"  # reference taxonomy (lab server); marker sessions do not need it
        ds = json.load(open(ds_path)) if ds_path.exists() else {}
        self.scheme = info.get("scheme", {"kind": "reference"})
        if self.scheme["kind"] == "markers":
            # cell types, groups and lineages all come from the user's marker tree
            # cell types are the leaves of the marker tree (+ Unassigned); lineages and parent types are groups.
            # Sessions made before this rule ("leaf_types" missing) keep every node as a type.
            self.node_names = self.scheme.get("nodes", self.scheme["types"])
            self.types = self.scheme["types"]
            self.lineage_of_type = self.scheme["top"]
            self.type_groups = {k: [t for t in v if t in self.types]
                                for k, v in markers.descendants(self.scheme["tree"]).items()}
            self.lineages = [n["name"] for n in self.scheme["tree"]] + [markers.UNASSIGNED] + \
                ([markers.LOW_QUALITY] if markers.LOW_QUALITY in self.types else [])
        elif self.scheme["kind"] in ("scref", "existing", "none"):
            # cell types are the labels of a single-cell reference or of a loaded annotation; an optional group
            # (lineage) column gives their lineages
            self.types = self.scheme["types"]
            self.lineage_of_type = self.scheme["lineage_of_type"]
            self.lineages = list(dict.fromkeys(self.lineage_of_type[t] for t in self.types))
            self.type_groups = {l: [t for t in self.types if self.lineage_of_type[t] == l] for l in self.lineages
                                if l not in self.types}
        else:
            self.types = ds["types"]
            self.lineage_of_type = ds["lineage_of_type"]
            self.type_groups = vocab.type_groups(self.types, ds["lineage_of_type"])
            self.lineages = list(vocab.LINEAGE_GROUPS.values())
        self.sample_dir = sd
        self.panel = panel_genes(self.sample_id)
        self.he_um_per_px = float(self.meta.get("he_um_per_px", config.HE_UM_PER_PX))
        if self.scheme["kind"] != "markers":
            self.node_names = self.types
        self._cells_mtime = (sd / "cells.parquet").stat().st_mtime  # (before reading: a file replaced in between
        self.cells = pd.read_parquet(sd / "cells.parquet")              # makes stale() true, not an old read kept)
        self.actor = "viewer"  # "agent" when the agent's tools change it (mcp_server sets it)
        self._counts = None
        self._cache, self._bases, self._nbr_frac_cache = {}, {}, {}
        self._lock = threading.RLock()
        for sub in ("base", "selections"):
            (self.dir / sub).mkdir(exist_ok=True)

    def stale(self):
        """True when the sample's cell positions changed on disk since this object was made (e.g. the registration
        was corrected in the app): the caller should make a new Session."""
        try:
            return (self.sample_dir / "cells.parquet").stat().st_mtime != self._cells_mtime
        except OSError:
            return False

    @property
    def counts(self):
        X = self._counts  # (a local: the app's caches may let it go meanwhile, webapp._slim_caches)
        if X is None:
            X = self._counts = shared_counts(self.sample_dir)
        return X

    # ---------- creation / persistence ----------
    @classmethod
    def create(cls, sample_id, region_source="none", method="markers", markers_text=None, resolution=None,
               carry_from=None, reference=None, existing=None, knn=None, spillover=True, stains=True):
        """method 'markers' (default): hierarchical marker annotation (Leiden + marker scores) of this sample; the data
        is treated as having no cell type labels. markers_text: the marker list (indented text or CSV); required.
        knn: the marker step's neighbor search, "exact" (the true neighbors) or "approx" (pynndescent on 8 threads:
        the same result on any computer); None picks exact, or approx from 1M cells when it is estimated at least
        twice as fast (knn_mode).
        spillover (default on): leave out transcripts spilled over from neighboring cells (markers.spill_detected) in
        the marker step.
        The cells the marker step cannot type are typed with their neighbors' types too (markers.neighbor_rounds).
        method 'scref': a single-cell reference h5ad (reference = {"path", "label_column", optional "group_column",
        "majority_voting"}) trains a CellTypist-like classifier on the genes it shares with the panel.
        method 'existing': an annotation loaded from a CSV (existing = {"path", "id_column", "label_column",
        optional "lineage_column"}); its labels stay the labels, the expression model adds confidences.
        stains (default on): the sample's protein / immunofluorescence stains (CosMx Mean.<stain>, Xenium protein
        features), when it has them, as evidence of the types (protein.py); kept in scheme["stains"].
        method 'reference': expression model trained on the dataset's labeled slides (benchmarks only).
        method 'none': the sample's placeholder before it is annotated (the app opens it for a sample without an
        annotation): every cell is "Not annotated", nothing is computed; regions can be drawn and the registration
        checked and corrected on it. A later annotation of the sample without carry_from starts from its regions."""
        sd = config.SAMPLES / str(sample_id)
        if not (sd / "meta.json").exists():
            raise ValueError(f"unknown sample {sample_id!r}; see list_samples()")
        meta = json.load(open(sd / "meta.json"))
        if meta.get("image_only") and method != "none":
            raise ValueError(f"{sample_id} is an image only (no cells): draw regions on it, then import the data on the "
                             "same image with these regions (Import: Regions from)")
        if region_source == "auto":  # older clients
            region_source = "none"
        if region_source == "pathologist" and not meta["has_pathologist_regions"]:
            raise ValueError("this sample has no pathologist annotation")
        scheme = {"kind": "reference"}
        if method == "markers":
            if not (markers_text or "").strip():
                raise vocab.VocabError("no marker list: import one (Markers... -> Import) or ask Claude to draft one")
            parsed = markers.parse(markers_text, panel_genes(sample_id), filtered_genes(sample_id))
            if not parsed["ok"]:
                raise vocab.VocabError("marker list has errors: " + "; ".join(parsed["errors"][:8]))
            from . import timing
            scheme = {"kind": "markers", "text": parsed["canonical"], "tree": parsed["tree"], "types": parsed["leaves"],
                      "nodes": parsed["types"], "leaf_types": True,
                      "parent": parsed["parent"], "top": parsed["top"],
                      "resolution": markers.AUTO if resolution in (None, "", markers.AUTO) else float(resolution),
                      "knn": knn_mode(knn, meta.get("n_cells"), len(panel_genes(sample_id)), parsed["tree"],
                                      len(parsed["leaves"]), timing.counts_nnz(sd)),
                      "neighbors": True, "spillover": bool(spillover), "untyped_bf": True}  # (markers.LOW_QUALITY)
        elif method == "scref":
            from . import scref
            ref = dict(reference or {})
            if not ref.get("path") or not ref.get("label_column"):
                raise vocab.VocabError("a single-cell reference needs the h5ad path and its cell type column")
            info = scref.inspect(ref["path"], panel_genes(sample_id))
            if info["n_shared_genes"] < scref.MIN_SHARED:
                raise vocab.VocabError(f"the reference shares only {info['n_shared_genes']} genes with the panel")
            _, types, natural, lineage = scref.scan_labels(ref["path"], ref["label_column"], ref.get("group_column") or None)
            scheme = {"kind": "scref", "types": types, "lineage_of_type": lineage, "reference_counts": natural,
                      "reference": {"path": str(ref["path"]), "label_column": ref["label_column"],
                                    "group_column": ref.get("group_column") or None,
                                    "majority_voting": bool(ref.get("majority_voting"))},
                      "n_shared_genes": info["n_shared_genes"], "gene_names": info["gene_names"]}
        elif method == "existing":
            from . import existing as ex
            e = dict(existing or {})
            if not e.get("path") or not e.get("id_column") or not e.get("label_column"):
                raise vocab.VocabError("loading an annotation needs the CSV and its cell id and cell type columns")
            loaded = ex.load(e["path"], sample_cell_ids(sample_id), e["id_column"], e["label_column"],
                             e.get("lineage_column") or None)
            scheme = {"kind": "existing", "types": loaded["types"], "lineage_of_type": loaded["lineage_of_type"],
                      "existing": {"path": str(e["path"]), "id_column": e["id_column"], "label_column": e["label_column"],
                                   "lineage_column": e.get("lineage_column") or None, "n_matched": loaded["n_matched"]}}
        elif method == "none":
            scheme = {"kind": "none", "types": [NOT_ANNOTATED], "lineage_of_type": {NOT_ANNOTATED: NOT_ANNOTATED}}
        elif method != "reference":
            raise ValueError("method must be 'markers', 'scref', 'existing', 'none' or 'reference'")
        if method != "none":
            scheme["stains"] = bool(stains)
        if method != "none" and not carry_from:  # regions drawn before the sample was annotated come along
            ph = placeholder(sample_id)
            last = sorted((config.SESSIONS / ph / "versions").glob("v*.json"))[-1:] if ph else []
            carry_from = ph if last and json.load(open(last[0]))["regions"].get("ops") else None
        sid = f"{sample_id}_{time.strftime('%Y%m%d-%H%M%S')}_{uuid.uuid4().hex[:4]}"
        d = config.SESSIONS / sid
        (d / "versions").mkdir(parents=True)
        (d / "figures").mkdir(); (d / "exports").mkdir()
        dump_json({"session_id": sid, "sample_id": str(sample_id), "created_at": _now(), "method": method,
                   "scheme": scheme}, d / "session.json", indent=1)
        if method == "existing":
            np.save(d / "loaded_labels.npy", loaded["labels"])
        s = cls(sid)
        state = {"version": 1, "parent": None, "created_at": _now(), "action": "create",
                 "message": "not annotated yet: regions and the registration can be worked on" if method == "none" else
                            f"session created ({method} annotation); "
                            + ("no regions yet" if region_source == "none" else "regions from the pathologist annotation"),
                 "regions": regmod.default_state(region_source), "constraints": [],
                 "corrections": [], "marker_step": {"ops": []}}
        s._write(state)
        if method != "none":  # niches of NMF programs (expression only, run before annotating or in the annotation
            # carried from) come along: they do not depend on the cell types
            for src in dict.fromkeys(x for x in (carry_from, placeholder(sample_id)) if x):
                nd = config.SESSIONS / src / "niches"
                try:
                    run = json.load(open(nd / "run.json"))
                except (OSError, ValueError):
                    continue
                if run.get("identity") == "nmf":
                    shutil.copytree(nd, d / "niches", dirs_exist_ok=True)
                    break
        if carry_from:
            s._carry_over(carry_from)
        else:  # regions that came with the sample (e.g. QuPath annotations given at import) start every annotation
            from .importer import on_image
            f = config.SAMPLES / str(sample_id) / "regions.geojson"
            if f.exists() and on_image(s.meta):  # outlines drawn on the H&E need the cells on it
                try:
                    pieces, _ = regmod.parse_geojson(regmod.read_geojson(f))
                    s.import_regions(pieces, source="the sample's GeoJSON", author="import")
                except ValueError as e:
                    print(f"regions of {sample_id} not applied: {e}")
        return s

    def _carry_over(self, sid):
        """Copy regions, priors and corrections of another session of the same sample into a new version.
        Items that name cell types or regions this session does not have are dropped and listed in the message."""
        old = Session(sid)
        if old.sample_id != self.sample_id:
            raise ValueError("can only carry over from a session of the same sample")
        ost = old.state()
        regions = ost["regions"]
        names = regmod.names(regions, regmod.assign(self.cells, regions))
        kept, dropped = [], []
        for c in ost["constraints"]:
            try:
                kept.append(cmod.normalize(c, self.types, self.type_groups, names))
            except vocab.VocabError as e:
                dropped.append(f"{c['id']} ({e})")
        corr = [c for c in ost.get("corrections", []) if c["label"] in self.types]
        dropped += [f"{c['id']} (type {c['label']} not in the new list)" for c in ost.get("corrections", []) if c["label"] not in self.types]
        msg = (f"carried over from {sid}: {len(regions.get('ops', []))} region polygons, {len(kept)} priors, "
               f"{len(corr)} corrections" + (f"; dropped: {'; '.join(dropped)}" if dropped else ""))
        if old.region_colors():  # the colors the user picked come along with the regions
            dump_json(old.region_colors(), self.dir / "region_colors.json", indent=1)
        return self._commit("carry_over", msg, regions=regions, constraints=kept, corrections=corr)

    def _vpath(self, v):
        return self.dir / "versions" / f"v{v:04d}.json"

    def _write(self, state):
        """Written whole, then moved into place: a reader (the viewer asks for the latest version while one is saved)
        never sees half a file. The temporary name does not match v*.json."""
        path = self._vpath(state["version"])
        tmp = path.with_name(f".{path.name}.{osutil._unique()}.tmp")  # one per call: two threads may save at once
        with open(tmp, "w", encoding="utf-8") as f:
            json.dump(state, f, indent=1)
        os.replace(tmp, path)

    def versions(self):
        return sorted(int(p.stem[1:]) for p in (self.dir / "versions").glob("v*.json"))

    def state(self, version=None):
        v = version or self.versions()[-1]
        return json.load(open(self._vpath(v)))

    def _commit(self, action, message, regions=None, constraints=None, expected_parent=None, corrections=None,
                marker_step=None, extra=None):
        """Append a version. The lock keeps version numbers unique when the agent and the review page
        (or two reviewers) commit at the same time; expected_parent rejects edits made on a stale version."""
        with open(self.dir / "versions" / ".lock", "w") as lk, osutil.locked(lk):
            cur = self.state()
            if expected_parent is not None and cur["version"] != expected_parent:
                raise ValueError(f"session moved on to v{cur['version']} (you were on v{expected_parent}); reload and retry")
            # one user action = one group of versions: every change made in the viewer is its own group; the agent's
            # changes for one request (consecutive, less than AGENT_GAP_S apart) share one, so Undo takes them back together
            group = f"g{cur['version'] + 1}"
            if self.actor == "agent" and action != "undo" and cur.get("by") == "agent" and cur.get("group"):
                gap = time.time() - time.mktime(time.strptime(cur["created_at"], "%Y-%m-%dT%H:%M:%S"))
                if gap < AGENT_GAP_S:
                    group = cur["group"]
            new = {"version": cur["version"] + 1, "parent": cur["version"], "created_at": _now(), "action": action,
                   "by": self.actor, "group": group,
                   "message": message, "regions": regions if regions is not None else cur["regions"],
                   "constraints": constraints if constraints is not None else cur["constraints"],
                   "corrections": corrections if corrections is not None else cur.get("corrections", []),
                   "marker_step": marker_step if marker_step is not None else cur.get("marker_step", {"ops": []})}
            new.update(extra or {})
            self._write(new)
        return new["version"]

    # ---------- computation ----------
    @staticmethod
    def _mkey(ops):
        return "init" if not ops else _tag(json.dumps(ops, sort_keys=True))

    def _base_key(self, st):
        corr, ops = st.get("corrections", []), st.get("marker_step", {}).get("ops", [])
        if not corr and not ops:
            return "init"
        return _tag(json.dumps([[[c["label"], sorted(c["cells"])] for c in corr], ops], sort_keys=True))

    def _locks(self, corrections):
        """Rows and type indices of hand-labeled cells; a later correction of the same cell wins."""
        last = {}
        for c in corrections:
            for cell in c["cells"]:
                last[int(cell)] = self.types.index(c["label"])
        if not last:
            return np.array([], int), np.array([], int)
        rows = np.array([self.row_of(c) for c in last])
        return rows, np.array(list(last.values()))

    @contextmanager
    def _xlock(self, what, progress=None):
        """Across processes: the agent's tools, a batch run or a second app may open this annotation while it is being
        computed; the one that comes second waits for the first and then reads its result, instead of computing it
        again and writing the same files at once."""
        d = self.dir / "base"
        d.mkdir(parents=True, exist_ok=True)
        say = (lambda: progress(0.0, "another process is computing this annotation: waiting for it")) if progress else None
        with open(d / f".{what}.lock", "a+") as f, osutil.locked(f, wait=say):
            yield

    def base(self, version=None, progress=None):
        """Expression-model output for a version (its marker step and corrections): computed once, cached in memory
        and on disk."""
        st = version if isinstance(version, dict) else self.state(version)
        key = self._base_key(st)
        with self._lock:
            if key not in self._bases:
                f = self.dir / "base" / f"{key}.npy"
                logp = None
                if f.exists():
                    try:
                        logp = np.load(f)
                    except Exception:  # a cut file (from before files were written whole)
                        logp = None
                if logp is None:
                    with self._xlock(f"base_{key}", progress):  # another process training it: wait, then read its file
                        if f.exists():
                            try:
                                logp = np.load(f)
                            except Exception:
                                logp = None
                        if logp is None:
                            logp = self._train_base(st, progress)
                            osutil.replace_atomic(f, lambda t: np.save(t, logp))
                pred, conf = cmod.posterior(logp, [], None, self.types)
                self._bases[key] = {"key": key, "logp": logp, "pred": pred, "conf": conf}
                _keep_last(self._bases, KEEP_BASES)  # (the others are on disk)
            else:
                self._bases[key] = self._bases.pop(key)  # most recently used last
                if progress:
                    progress(1.0, "expression model ready")
            return self._bases[key]

    def _init_model(self, st, say):
        """Expression model before hand corrections: trained on the marker-step labels of this version (marker mode)
        or on the reference slides (reference mode)."""
        from . import model
        mkey = self._mkey(st.get("marker_step", {}).get("ops", []))
        f = self.dir / "base" / ("init_model.npz" if mkey == "init" else f"model_{mkey}.npz")
        if f.exists():
            try:
                return model.load(f)
            except Exception:  # a cut file (from before files were written whole): trained again
                pass
        if self.scheme["kind"] == "markers":
            lab = self.marker_labels(st, lambda fr, msg: say(0.02 + 0.6 * fr, msg))
            say(0.65, "training expression model on the marker annotation")
            m = model.train_pseudo(self.counts, lab, len(self.types), progress=lambda fr, msg: say(0.65 + 0.25 * fr, msg),
                                   keep=markers.gene_columns(self._marker_tree(st.get("marker_step", {}).get("ops", [])),
                                                             self.panel))
        elif self.scheme["kind"] == "existing":
            say(0.3, "training the expression model on the loaded labels")
            m = model.train_pseudo(self.counts, self._existing_training_labels(), len(self.types),
                                   progress=lambda fr, msg: say(0.3 + 0.6 * fr, msg))
        elif self.scheme["kind"] == "scref":
            tr = self._scref_training(say)
            say(0.6, f"training the classifier on {len(tr['y']):,} reference cells, {len(tr['panel_idx'])} shared genes")
            m = model._fit(model.lognorm(tr["X"]), tr["y"], len(self.types),
                           [self.scheme["reference_counts"][t] for t in self.types],
                           progress=lambda fr, msg: say(0.6 + 0.3 * fr, msg))
        else:
            say(0.02, "loading reference cells")
            model.reference()
            m = model.train(self.meta["slide_id"], progress=lambda fr, msg: say(0.05 + 0.85 * fr, msg))
        model.save(m, f)
        return m

    def _scref_training(self, say=None):
        """Reference training cells on the shared genes, read once and kept in the session folder (also the replay
        set when corrections fine-tune the classifier)."""
        from . import scref
        f = self.dir / "base" / "reference_cells.npz"
        if f.exists():
            z = np.load(f)
            return {"X": sp.csr_matrix((z["data"], z["indices"], z["indptr"]), shape=tuple(z["shape"])),
                    "y": z["y"], "panel_idx": z["panel_idx"]}
        ref = self.scheme["reference"]
        tr = scref.load_training(ref["path"], ref["label_column"], self.panel,
                                 progress=(lambda fr, msg: say(0.05 + 0.5 * fr, msg)) if say else None)
        if tr["types"] != self.types:
            raise ValueError("the reference's labels changed since this annotation was made")
        X = tr["X"]
        osutil.replace_atomic(f, lambda t: np.savez(t, data=X.data, indices=X.indices, indptr=X.indptr,
                                                    shape=np.array(X.shape), y=tr["y"], panel_idx=tr["panel_idx"]))
        return tr

    def loaded_labels(self):
        """Labels of an annotation loaded from a CSV (type index per cell)."""
        return np.load(self.dir / "loaded_labels.npy")

    def _existing_training_labels(self):
        lab = self.loaded_labels().copy()
        if markers.UNASSIGNED in self.types:  # cells the file has no label for do not train the model
            lab[lab == self.types.index(markers.UNASSIGNED)] = -1
        return lab

    def _model_counts(self):
        """The sample's counts as the expression model sees them (single-cell reference: the shared genes only)."""
        if self.scheme["kind"] == "scref":
            return self.counts[:, self._scref_training()["panel_idx"]]
        return self.counts

    def _overclusters(self, say):
        """Leiden over-clustering of the sample for majority voting (cached)."""
        from . import scref, model
        f = self.dir / "base" / "overclusters.npy"
        if f.exists():
            return np.load(f)
        say(0.93, "over-clustering for majority voting")
        g, nbr = markers._graph(model.lognorm(self.counts))
        cl = markers._leiden(g, nbr, scref.over_resolution(self.counts.shape[0]), 0)
        osutil.replace_atomic(f, lambda t: np.save(t, cl))
        return cl

    # ----- marker step (versioned: each local re-clustering is an op in state["marker_step"]["ops"]) -----
    def _marker_tree(self, ops):
        """The marker tree with the marker edits of `ops` applied (edits accumulate in op order)."""
        import copy
        tree = copy.deepcopy(self.scheme["tree"])
        for op in ops:
            for t, mk in (op.get("markers") or {}).items():
                node = markers._find(tree, t)
                node["markers"] = markers.parse(f"{t}: {mk}", self.panel)["tree"][0]["markers"]
        return tree

    def _save_mres(self, mkey, res):
        names = sorted(set(res["cluster_of"].tolist()))
        code = {n: i for i, n in enumerate(names)}
        ids = list(res["members"])
        rows = [res["members"][i] for i in ids]
        # the .json first, the .npz last: _load_mres reads a result only when its .npz exists, and both are whole
        arrays = dict(labels=np.array([self.node_names.index(x) for x in res["labels"]], np.int16),
                      cluster=np.array([code[c] for c in res["cluster_of"]], np.int32),
                      member_rows=np.concatenate(rows).astype(np.int32) if rows else np.zeros(0, np.int32),
                      member_offsets=np.cumsum([0] + [len(r) for r in rows]))
        dump_json({"cluster_names": names, "member_ids": ids, "records": res["records"], "nodes": res["nodes"],
                   "knn": res.get("knn"), "not_found": res.get("not_found") or []},
                  self.dir / "base" / f"markers_{mkey}.json")
        osutil.replace_atomic(self.dir / "base" / f"markers_{mkey}.npz", lambda t: np.savez(t, **arrays))

    def _load_mres(self, mkey):
        f = self.dir / "base" / f"markers_{mkey}.npz"
        if not f.exists():
            return None
        try:
            z, j = np.load(f), json.load(open(self.dir / "base" / f"markers_{mkey}.json"))
            z.files  # (a cut zip fails here)
        except Exception:  # missing or cut (written before files were whole): computed again
            return None
        off = z["member_offsets"]
        return {"labels": np.array(self.node_names, dtype=object)[z["labels"]],
                "cluster_of": np.array(j["cluster_names"], dtype=object)[z["cluster"]],
                "members": {i: z["member_rows"][off[k]:off[k + 1]] for k, i in enumerate(j["member_ids"])},
                "records": j["records"], "nodes": j["nodes"], "knn": j.get("knn"), "not_found": j.get("not_found") or []}

    def marker_result(self, st=None, progress=None):
        """Marker-step result of a version: the full annotation, then each re-clustering op applied in order.
        Every prefix of the op list is cached, so a new op only re-runs its own part."""
        st = st if isinstance(st, dict) else self.state(st)
        ops = st.get("marker_step", {}).get("ops", [])
        with self._lock:
            if not hasattr(self, "_mres"):
                self._mres = {}
            res = None
            for i in range(len(ops), -1, -1):  # longest cached prefix
                key = self._mkey(ops[:i])
                res = self._mres.get(key) or self._load_mres(key)
                if res is not None:
                    self._mres[key] = res
                    _keep_last(self._mres, KEEP_MRES)
                    break
            if res is None:
                with self._xlock("markers", progress):  # another process making it (the agent's, a batch): its result
                    res = self._load_mres("init")
                    if res is None:
                        res = markers.annotate(self.counts, self.panel, self.scheme["tree"], progress,
                                               resolution=self.scheme.get("resolution", markers.RESOLUTION),
                                               knn=self.knn_mode(), spill=self._spill())
                        self._save_mres("init", res)
                        if res.get("fingerprints"):  # checksums of this run, for telling whether two runs agree (bug reports carry it)
                            fp = {"session_id": self.id, "sample_id": self.sample_id, "time": _now(), **res["fingerprints"]}
                            (self.dir / "base" / "fingerprints.json").write_text(json.dumps(fp, indent=1), encoding="utf-8")
                            print(f"annotation {self.id}: " + json.dumps({k: fp[k] for k in fp if k != "versions"}), flush=True)
                self._mres["init"] = res
                _keep_last(self._mres, KEEP_MRES)
                i = 0
            for j in range(i, len(ops)):
                res = self._apply_recluster(res, ops[j], ops[:j + 1], progress)
                key = self._mkey(ops[:j + 1])
                self._save_mres(key, res)
                self._mres[key] = res
                _keep_last(self._mres, KEEP_MRES)
            return res

    def _apply_recluster(self, res, op, ops_so_far, progress=None):
        return markers.rerun(res, self.counts, self.panel, self._marker_tree(ops_so_far), op["target"],
                             op["resolution"], prefix=f"{op['id']}:", progress=progress, knn=self.knn_mode(),
                             spill=self._spill())

    def _xy(self):
        return self.cells[["x", "y"]].to_numpy(float)

    def _spill(self):
        """The marker step's spillover option ({"xy"} or None)."""
        return {"xy": self._xy()} if self.scheme.get("spillover") else None

    def knn_mode(self):
        """The marker step's neighbor search; annotations made before the choice existed keep the old automatic one
        (exact on a GPU, pynndescent on a CPU above 20,000 cells)."""
        return self.scheme.get("knn", "auto")

    def marker_labels(self, st=None, progress=None):
        """Marker-step label index per cell for a version."""
        return markers.training_labels(self.marker_result(st, progress), self.types)  # -1: no cell type to learn from

    def clusters(self, version=None):
        """Marker-step clusters with their assignment, marker scores and current label composition."""
        if self.scheme["kind"] != "markers":
            return []
        st = self.state(version)
        mres = self.marker_result(st)
        lab = np.array(self.types)[self.result(version)["pred"]]
        out = []
        for r in mres["records"]:
            rows = mres["members"].get(r["id"], np.zeros(0, int))
            out.append(dict(r, n_cells_now=int(len(rows)),
                            labels_now=pd.Series(lab[rows]).value_counts().head(4).to_dict() if len(rows) else {}))
        return out

    def marker_levels(self, version=None):
        """Leiden resolution chosen at every level of the marker step (with the candidates tried)."""
        return self.marker_result(self.state(version))["nodes"] if self.scheme["kind"] == "markers" else []

    def _within_parent(self, logp, st):
        """Cells the marker step left at a lineage or parent level get a cell type below that level only: the other
        types are down-weighted by 1e-4, so the expression model picks among the right subtypes."""
        lab = self.marker_result(st)["labels"]
        groups = markers.descendants(self.scheme["tree"])
        lp = logp.astype(np.float32)
        for node in set(lab.tolist()) - set(self.types):
            rows = np.where(lab == node)[0]
            allowed = np.isin(self.types, groups.get(node, []))
            lp[np.ix_(rows, np.where(~allowed)[0])] += np.float32(np.log(1e-4))
        lp -= lp.max(1, keepdims=True)
        return (lp - np.log(np.exp(lp).sum(1, keepdims=True))).astype(np.float16)

    def _train_base(self, st, progress=None):
        """Model before corrections (see _init_model); hand corrections then fine-tune it."""
        say = progress or (lambda f, m: None)
        if self.scheme["kind"] == "none":  # the placeholder: one label, nothing to compute
            return np.zeros((len(self.cells), 1), np.float32)
        from . import model
        rows, labs = self._locks(st.get("corrections", []))
        m = self._init_model(st, say if not len(rows) else (lambda f, msg: say(0.3 * f, msg)))
        counts = self._model_counts()
        if len(rows):
            if self.scheme["kind"] == "markers":
                rX, ry, _ = model.pseudo_pool(self.counts, self.marker_labels(st), len(self.types))
            elif self.scheme["kind"] == "scref":
                tr = self._scref_training()
                rX, ry = model.lognorm(tr["X"]), tr["y"]
            elif self.scheme["kind"] == "existing":
                rX, ry, _ = model.pseudo_pool(self.counts, self._existing_training_labels(), len(self.types))
            else:
                rX, ry = model.reference_replay(self.meta["slide_id"])
            m = model.finetune(m, counts[rows], labs, rX, ry, progress=lambda fr, msg: say(0.3 + 0.6 * fr, msg))
        say(0.92, "predicting all cells")
        logp = model.predict(m, counts)
        if self.scheme["kind"] == "markers":  # the marker step's levels and the types it found no cell of
            logp = markers.restrict(logp, self.marker_result(st), self._marker_tree(st.get("marker_step", {}).get("ops", [])),
                                    self.types, labs, counts=self.counts, panel=self.panel, xy=self._xy(),
                                    neighbors=bool(self.scheme.get("neighbors")), spill=bool(self.scheme.get("spillover")),
                                    legacy=self.scheme.get("neighbors") is None,  # (made before 0.2.57: its rules then)
                                    untyped_bf=bool(self.scheme.get("untyped_bf")))
        elif self.scheme.get("leaf_types"):
            logp = self._within_parent(logp, st)
        if self.scheme["kind"] == "existing":
            from . import existing as ex
            logp = ex.mix(logp, self.loaded_labels())
        if self.scheme["kind"] == "scref" and self.scheme["reference"].get("majority_voting"):
            from . import scref
            logp = scref.majority_vote(logp, self._overclusters(say))
        if self.scheme.get("stains") and not self.scheme.get("joint"):  # protein / IF stains as evidence
            from . import protein
            say(0.96, "reading the protein / IF stains")
            names, P, ok = protein.positives(self.sample_id, self.cells.cell_id.astype(str).to_numpy())
            if names:
                say(0.97, f"the stains as evidence ({', '.join(names)})")
                logp = protein.apply(logp, logp.argmax(1), P, ok)[0].astype(logp.dtype)
        say(1.0, "expression model ready")
        return logp

    def stains_used(self):
        """The stains this annotation uses as evidence ([] when off or none)."""
        if not self.scheme.get("stains") or self.scheme.get("joint"):
            return []
        from . import protein
        return protein.available(self.sample_id)

    def knn(self):
        """Row indices of every cell's K nearest neighbors (itself excluded)."""
        if not hasattr(self, "_nn"):
            xy = self.cells[["x", "y"]].to_numpy()
            self._nn = cKDTree(xy).query(xy, k=cmod.NEIGHBORS_K + 1)[1][:, 1:]
        return self._nn

    def _neighbor_frac_fn(self, base):
        def frac(type_names):
            """Fraction of each cell's K nearest neighbors whose expression-model label is in type_names."""
            key = (base["key"], tuple(sorted(type_names)))
            if key not in self._nbr_frac_cache:
                hit = np.isin(base["pred"], [self.types.index(t) for t in type_names])
                self._nbr_frac_cache[key] = hit[self.knn()].mean(1)
            return self._nbr_frac_cache[key]
        return frac

    def _ctx(self, region, base):
        return {"region": region, "depth_um": self.cells.depth_um.to_numpy(), "cell": self.cells.cell.to_numpy(),
                "neighbor_frac": self._neighbor_frac_fn(base)}

    def _compute(self, st, constraints=None):
        base = self.base(st)
        constraints = st["constraints"] if constraints is None else constraints
        region = regmod.assign(self.cells, st["regions"])
        ctx = self._ctx(region, base)
        pred, conf, top_i, top_p = cmod.posterior(base["logp"], constraints, ctx, self.types, top=3)
        rows, labs = self._locks(st.get("corrections", []))
        if len(rows):
            pred[rows], conf[rows] = labs, 1.0
            top_i[rows, 0], top_p[rows, 0] = labs, 1.0
        return {"region": region, "pred": pred, "conf": conf, "top_idx": top_i, "top_p": top_p, "ctx": ctx,
                "base": base, "locked_rows": rows}

    def result(self, version=None):
        with self._lock:
            st = self.state(version)
            v = st["version"]
            if v not in self._cache:
                c = self._compute(st)
                b = c["base"]
                cf = confmod.find(self.cells, c["region"], b["pred"], b["conf"], c["pred"], st["constraints"],
                                  self.types, c["ctx"])
                cf["cell"] = self.cells.cell.to_numpy()[cf.row.to_numpy(dtype=int)] if len(cf) else []
                self._cache[v] = {"state": st, "region": c["region"], "pred": c["pred"], "conf": c["conf"],
                                  "top_idx": c["top_idx"], "top_p": c["top_p"], "base_pred": b["pred"],
                                  "base_conf": b["conf"], "locked_rows": c["locked_rows"], "conflicts": cf}
                _keep_last(self._cache, KEEP_RESULTS)
            else:
                self._cache[v] = self._cache.pop(v)
            return self._cache[v]

    def lineage_labels(self, version=None):
        """Lineage (top-level type) of every cell's current label: the dataset's own lineage split is not used."""
        lut = np.array([self.lineage_of_type.get(t, t) for t in self.types], dtype=object)
        return lut[self.result(version)["pred"]]

    def lineage_colors(self):
        return render.lineage_palette(self.lineages)

    def labels(self, version=None):
        r = self.result(version)
        return np.array(self.types)[r["pred"]]

    # ---------- queries ----------
    def vocabulary(self):
        return {"method": self.scheme["kind"], "cell_types": self.types,
                "type_groups": {k: v for k, v in self.type_groups.items()},
                "lineages": self.lineages, "lineage_of_type": self.lineage_of_type,
                "marker_list": self.scheme.get("text"), "reference": self.scheme.get("reference"),
                "knn": self.knn_mode() if self.scheme["kind"] == "markers" else None,
                "existing": self.scheme.get("existing"), "joint": self.scheme.get("joint"),
                "stains": self.stains_used() if self.scheme["kind"] != "none" else [],
                "regions": self.region_names(), "free_regions": vocab.FREE_REGIONS, "kinds": cmod.KINDS,
                "modes": cmod.MODES, "strengths": cmod.STRENGTH, "verdicts": vocab.VERDICTS,
                "depth_note": "depth = distance to the mucosa core (epithelial-marker density); 0 inside crypts",
                "region_note": "regions are drawn and named by the user; cells outside every region are 'unknown'"}

    def region_names(self, version=None):
        reg = self.state(version)["regions"]
        return regmod.names(reg, regmod.assign(self.cells, reg))

    def summary(self, version=None):
        r = self.result(version)
        st = r["state"]
        lab = pd.Series(np.array(self.types)[r["pred"]])
        return {"session_id": self.id, "sample": {k: _clean(v) for k, v in self.meta.items() if k not in ("he_path", "has_pathologist_regions")},
                "version": st["version"], "latest_version": self.versions()[-1], "message": st["message"],
                "region_source": st["regions"]["source"],
                "region_composition": pd.Series(r["region"]).value_counts().to_dict(),
                "constraints": [{"id": c["id"], "kind": c.get("kind", "region"), "text": c["text"], "author": c.get("author"),
                                 "rule": cmod.describe(c)} for c in st["constraints"]],
                "corrections": [{"id": c["id"], "label": c["label"], "n_cells": len(c["cells"]), "text": c.get("text", ""),
                                 "author": c.get("author")} for c in st.get("corrections", [])],
                "n_changed_vs_expression_only": int((r["pred"] != r["base_pred"]).sum()),
                "n_changed_since_first": int((r["pred"] != self.result(self.versions()[0])["pred"]).sum()),
                "has_regions": bool(self.region_names(version)),
                "n_conflicts": int(len(r["conflicts"])),
                "top_labels": lab.value_counts().head(12).to_dict(),
                "not_found": self.types_not_found(version)}

    def types_not_found(self, version=None):
        """The cell types of the marker list without a cell in this version, with why (the marker step's evidence)."""
        if self.scheme["kind"] != "markers":
            return []
        r = self.result(version)
        have = set(np.unique(r["pred"]).tolist())
        why = {x["type"]: x for x in (self.marker_result(r["state"]).get("not_found") or [])}
        return [why.get(t, {"type": t, "reason": "the expression model gave it no cell"})
                for i, t in enumerate(self.types) if i not in have and t not in markers.NO_TYPE]

    def not_found_table(self, version=None):
        """types_not_found as a table (written with every export, so that a script reading only the files sees the
        types of the list that got no cell, and why): type, parent, cells of the parent, reason, and per positive
        marker the cells of the parent with 1+ and 2+ transcripts."""
        rows = [{"cell_type": x["type"], "parent": x.get("parent") or "", "n_parent_cells": x.get("n_parent_cells", ""),
                 "reason": x.get("reason", ""),
                 "marker_detection": "; ".join(f"{g}: {a} cells (2+: {b})" for g, (a, b) in (x.get("markers") or {}).items())}
                for x in self.types_not_found(version)]
        return pd.DataFrame(rows, columns=["cell_type", "parent", "n_parent_cells", "reason", "marker_detection"])

    def diff(self, a, b):
        ra, rb = self.result(a), self.result(b)
        ch = ra["pred"] != rb["pred"]
        t = np.array(self.types)
        tr = pd.DataFrame({"from": t[ra["pred"][ch]], "to": t[rb["pred"][ch]], "region": rb["region"][ch]})
        reg_changed = int((ra["region"] != rb["region"]).sum())
        return {"from_version": a, "to_version": b, "n_label_changes": int(ch.sum()), "n_region_changes": reg_changed,
                "top_transitions": tr.value_counts().head(15).reset_index().to_dict("records")}

    def history(self):
        rows = []
        for v in self.versions():
            st = self.state(v)
            rows.append({"version": v, "parent": st["parent"], "action": st["action"], "message": st["message"],
                         "n_constraints": len(st["constraints"]), "n_corrections": len(st.get("corrections", [])),
                         "created_at": st["created_at"]})
        return rows

    def conflict_summary(self, by=("constraint", "region"), version=None):
        return confmod.summarize(self.result(version)["conflicts"], by)

    # ---------- constraint actions ----------
    def _next_id(self, constraints):
        used = {c["id"] for c in constraints}
        i = 1
        while f"C{i}" in used:
            i += 1
        return f"C{i}"

    def _check_depth(self, c):
        if c.get("kind") == "depth" and not np.isfinite(self.cells.depth_um.to_numpy()).any():
            raise vocab.VocabError("depth priors need an epithelial-marker depth estimate, which this sample does not have "
                                   "(its panel lacks EPCAM / KRT8); use a region prior instead")
        return c

    def preview_constraint(self, spec):
        """Validate and show the effect of a new constraint without committing it."""
        cur = self.state()
        c = self._check_depth(cmod.normalize(dict(spec, id=spec.get("id") or self._next_id(cur["constraints"])), self.types, self.type_groups, self.region_names()))
        before = self.result()
        after = self._compute(cur, cur["constraints"] + [c])
        region, pred, ctx = after["region"], after["pred"], after["ctx"]
        ch = pred != before["pred"]
        t = np.array(self.types)
        tr = pd.DataFrame({"from": t[before["pred"][ch]], "to": t[pred[ch]], "region": region[ch]})
        affected = np.isin(before["pred"], [self.types.index(x) for x in c["types_resolved"]])
        return {"interpretation": cmod.describe(c), "based_on_version": cur["version"],
                "constraint": {k: c[k] for k in cmod.SPEC_FIELDS if k in c},
                "types_resolved": c["types_resolved"],
                "condition_true_cells": int(cmod.condition_mask(c, ctx).sum()),
                "n_cells_currently_of_these_types": int(affected.sum()),
                "n_cells_of_these_types_penalized": int((affected & cmod.penalized_cells(c, ctx)).sum()),
                "n_label_changes": int(ch.sum()), "top_transitions": tr.value_counts().head(10).reset_index().to_dict("records")}

    def add_constraint(self, spec, message=None, expected_parent=None):
        cur = self.state()
        c = self._check_depth(cmod.normalize(dict(spec, id=spec.get("id") or self._next_id(cur["constraints"])), self.types, self.type_groups, self.region_names()))
        if c["id"] in {x["id"] for x in cur["constraints"]}:
            raise ValueError(f"constraint id {c['id']} already exists; use update_constraint")
        by = f" by {c['author']}" if c.get("author") else ""
        return self._commit("add_constraint", message or f"add {c['id']}{by}: {c['text']}",
                            constraints=cur["constraints"] + [c], expected_parent=expected_parent or cur["version"])

    def update_constraint(self, cid, changes, message=None, expected_parent=None):
        cur = self.state()
        out, found = [], False
        for c in cur["constraints"]:
            if c["id"] == cid:
                found = True
                c = cmod.normalize(c | changes, self.types, self.type_groups, self.region_names())
            out.append(c)
        if not found:
            raise ValueError(f"no constraint {cid}")
        return self._commit("update_constraint", message or f"update {cid}: {changes}", constraints=out,
                            expected_parent=expected_parent or cur["version"])

    def remove_constraint(self, cid, message=None, expected_parent=None):
        cur = self.state()
        out = [c for c in cur["constraints"] if c["id"] != cid]
        if len(out) == len(cur["constraints"]):
            raise ValueError(f"no constraint {cid}")
        return self._commit("remove_constraint", message or f"remove {cid}", constraints=out,
                            expected_parent=expected_parent or cur["version"])

    # ---------- region actions (regions are drawn by the user) ----------
    def set_region_source(self, source, message=None):
        """Start from no regions ('none') or the dataset's pathologist annotation; drawn regions are kept."""
        if source == "pathologist" and not self.meta["has_pathologist_regions"]:
            raise ValueError("this sample has no pathologist annotation")
        cur = self.state()
        reg = dict(regmod.default_state(source), ops=cur["regions"].get("ops", []))
        return self._commit("set_region_source", message or f"start regions from {source}", regions=reg,
                            expected_parent=cur["version"])

    def add_region(self, name, polygon_px, author=None, expected_parent=None):
        """Save a polygon drawn on the map (H&E level-0 pixels) as (part of) region `name`."""
        return self.add_region_pieces(name, [polygon_px], author, expected_parent)

    def add_region_pieces(self, name, polygons_px, author=None, expected_parent=None):
        """Save several polygons (e.g. the pieces of an outline the agent proposed) as region `name`, in one version
        (one Undo takes them all back). Pieces without cells are left out, except on a sample of an image only
        (no cells: the outlines are what is drawn)."""
        name = regmod.validate_name(name)
        cur = self.state()
        ops = list(cur["regions"].get("ops", []))
        used, ids, n = {o.get("id") for o in ops}, [], 0
        cell_ids = self.cells.cell.to_numpy()
        keep_empty = bool(self.meta.get("image_only"))
        for poly in polygons_px:
            rows = regmod.cells_in_polygon(self.cells.px.to_numpy(), self.cells.py.to_numpy(), poly)
            if not len(rows) and not keep_empty:
                continue
            i = 1
            while f"R{i}" in used:
                i += 1
            used.add(f"R{i}")
            ids.append(f"R{i}")
            n += len(rows)
            ops.append({"op": "polygon", "id": f"R{i}", "name": name, "polygon": [[float(x), float(y)] for x, y in poly],
                        "cells": cell_ids[rows].tolist(), "author": author, "created_at": _now()})
        if not ids:
            raise vocab.VocabError("the polygon contains no cells" if len(polygons_px) == 1 else "the outline contains no cells")
        if keep_empty:
            msg = (f"{ids[0]}: region {name} drawn" if len(ids) == 1 else
                   f"{ids[0]}-{ids[-1]}: region {name} drawn in {len(ids)} pieces")
        else:
            msg = (f"{ids[0]}: {n} cells drawn as region {name}" if len(ids) == 1 else
                   f"{ids[0]}-{ids[-1]}: {n} cells in {len(ids)} pieces drawn as region {name}")
        return self._commit("add_region", msg, regions=dict(cur["regions"], ops=ops),
                            expected_parent=expected_parent or cur["version"])

    def set_region_shape(self, ids, name, pieces, author=None):
        """Replace drawn polygons `ids` (none: a new region) by `pieces` [{"outer", "holes"}] (H&E level-0 pixels), in
        one version: a shape drawn or edited with the viewer's tools (brush, pen, rectangle, ellipse, polygon; added
        or subtracted), the polygons of one region merged, an outline expanded or its holes filled. The first piece
        keeps the first id; the pieces go where the first replaced polygon was, so a later polygon still wins where
        polygons overlap. Pieces without cells are left out (except on an image only)."""
        cur = self.state()
        ops = list(cur["regions"].get("ops", []))
        old = [o for o in ops if o.get("op") == "polygon" and o.get("id") in set(ids)]
        if len(old) != len(set(ids)):
            raise ValueError(f"no region polygon {', '.join(sorted(set(ids) - {o['id'] for o in old}))}")
        if old:
            if len({o["name"] for o in old}) > 1:
                raise vocab.VocabError("these polygons belong to different regions: rename one first, then merge")
            name = old[0]["name"]
        else:
            name = regmod.validate_name(name)
        px, py, cell_ids = self.cells.px.to_numpy(), self.cells.py.to_numpy(), self.cells.cell.to_numpy()
        keep_empty = bool(self.meta.get("image_only"))
        used = {o.get("id") for o in ops} - set(ids)
        new, n = [], 0
        area = lambda r: abs(float(np.dot(np.asarray(r, float)[:, 0], np.roll(np.asarray(r, float)[:, 1], -1))
                                   - np.dot(np.asarray(r, float)[:, 1], np.roll(np.asarray(r, float)[:, 0], -1)))) / 2
        pieces = sorted(pieces, key=lambda pc: -area(pc["outer"]))  # the largest piece keeps the first id
        free = list(old)
        for k, pc in enumerate(pieces):
            outer = [[float(x), float(y)] for x, y in pc["outer"]]
            holes = [[[float(x), float(y)] for x, y in h] for h in pc.get("holes", []) if len(h) >= 3]
            rows = regmod.cells_in_polygon(px, py, outer)
            for h in holes:
                rows = np.setdiff1d(rows, regmod.cells_in_polygon(px, py, h))
            if not len(rows) and not keep_empty:
                continue
            was = free.pop(0) if free else None  # the replaced polygons' ids first (largest piece: the first id)
            if was:
                rid = was["id"]
            else:
                i = 1
                while f"R{i}" in used:
                    i += 1
                rid = f"R{i}"
            used.add(rid)
            op = {"op": "polygon", "id": rid, "name": name, "polygon": outer, "cells": cell_ids[rows].tolist(),
                  "author": author, "created_at": was.get("created_at", _now()) if was else _now()}
            if was:
                op.update(edited_by=author, edited_at=_now())
            if holes:
                op["holes"] = holes
            new.append(op)
            n += len(rows)
        if not new:
            raise vocab.VocabError("the shape contains no cells")
        at = ops.index(old[0]) if old else len(ops)
        rest = [o for o in ops if o not in old]
        at = sum(1 for o in ops[:at] if o not in old)
        ops = rest[:at] + new + rest[at:]
        what = (f"{', '.join(o['id'] for o in old)} of region {name} " + ("merged and " if len(old) > 1 else "") + "reshaped"
                if old else f"region {name} drawn")
        msg = f"{what}: {n:,} cells in {len(new)} piece{'s' if len(new) > 1 else ''} ({', '.join(o['id'] for o in new)})"
        return self._commit("region_shape", msg, regions=dict(cur["regions"], ops=ops), expected_parent=cur["version"])

    def import_regions(self, pieces, source="", author=None):
        """Regions from outlines drawn elsewhere (regions.parse_geojson: name, color, outer ring, holes; H&E level-0
        pixels), all in one version; the cells inside an outline and outside its holes. Pieces without cells are left
        out; their colors are taken where the user has not picked one."""
        cur = self.state()
        ops = list(cur["regions"].get("ops", []))
        used, ids, n, empty, per = {o.get("id") for o in ops}, [], 0, 0, {}
        cell_ids, px, py = self.cells.cell.to_numpy(), self.cells.px.to_numpy(), self.cells.py.to_numpy()
        keep_empty = bool(self.meta.get("image_only"))  # an image without cells: the outlines are the regions

        def shape(outer, holes):  # an outline by its exact coordinates (a file loaded again gives the same numbers)
            ring = lambda r: tuple(tuple(float(v) for v in pt) for pt in r)
            return ring(outer), tuple(sorted(ring(h) for h in holes or []))
        have = {shape(o.get("polygon") or [], o.get("holes")) for o in ops if o.get("op") == "polygon"}
        new = [p for p in pieces if shape(p["outer"], p.get("holes")) not in have]
        again = len(pieces) - len(new)
        if pieces and not new:
            raise vocab.VocabError(f"{'this outline was' if len(pieces) == 1 else f'these {len(pieces)} outlines were'} "
                                   "imported already (the same coordinates): nothing new to import")
        pieces = new
        for p in pieces:
            name = regmod.validate_name(p["name"])
            rows = regmod.cells_in_polygon(px, py, p["outer"])
            for h in p.get("holes", []):
                rows = np.setdiff1d(rows, regmod.cells_in_polygon(px, py, h))
            if not len(rows) and not keep_empty:
                empty += 1
                continue
            i = 1
            while f"R{i}" in used:
                i += 1
            used.add(f"R{i}"); ids.append(f"R{i}"); n += len(rows); per[name] = per.get(name, 0) + len(rows)
            op = {"op": "polygon", "id": f"R{i}", "name": name, "polygon": p["outer"], "cells": cell_ids[rows].tolist(),
                  "author": author, "created_at": _now()}
            if p.get("holes"):
                op["holes"] = p["holes"]
            ops.append(op)
        if not ids:
            raise vocab.VocabError("no outline holds any cell: were they drawn on this sample's H&E, in its full-resolution "
                                   "pixels?")
        cols = self.region_colors()
        for p in pieces:
            if p.get("color") and p["name"] in per and p["name"] not in cols:
                self.set_region_color(p["name"], p["color"]); cols[p["name"]] = p["color"]
        msg = (f"{len(ids)} outlines{f' from {source}' if source else ''} as {len(per)} region(s): "
               + ", ".join(k if keep_empty else f"{k} ({v} cells)" for k, v in per.items()) + (f"; {empty} without cells left out" if empty else "")
               + (f"; {again} imported already (the same coordinates) left out" if again else ""))
        v = self._commit("import_regions", msg, regions=dict(cur["regions"], ops=ops), expected_parent=cur["version"])
        return {"new_version": v, "regions": per, "n_outlines": len(ids), "n_empty": empty, "n_again": again, "message": msg,
                "n_smoothed": sum(1 for p in pieces if p.get("smoothed"))}

    def assign_region_cells(self, moves, author=None, text="", message=None):
        """Put cells into regions without changing any outline: moves [{"to": region, "cells": [cell ids]}], each
        one "cells_override" operation (O1, O2, ...). Overrides are applied after every outline (regions.assign), so the
        cells stay where they were moved even when an outline is drawn or edited over them later; deleting the override
        (its x in the Regions panel) gives them back to the outlines. The agent proposes these (regionfill.py); the
        user's Accept applies them."""
        cur = self.state()
        ops = list(cur["regions"].get("ops", []))
        names = self.region_names()
        known = set(self.cells.cell.to_numpy())
        used, done = {o.get("id") for o in ops}, []
        for m in moves:
            if m["to"] not in names:
                raise vocab.VocabError(f"no region {m['to']!r}; regions: {names}")
            cells = [c for c in dict.fromkeys(m["cells"]) if c in known]
            if not cells:
                continue
            i = 1
            while f"O{i}" in used:
                i += 1
            used.add(f"O{i}")
            ops.append({"op": "cells_override", "id": f"O{i}", "name": m["to"], "cells": cells, "author": author,
                        "text": text, "created_at": _now()})
            done.append(f"O{i}: {len(cells):,} cells to {m['to']}")
        if not done:
            raise vocab.VocabError("none of these cells exist in this sample")
        return self._commit("assign_region_cells", message or "cells into regions: " + "; ".join(done),
                            regions=dict(cur["regions"], ops=ops), expected_parent=cur["version"])

    def edit_region(self, rid, polygon_px, author=None, message=None):
        """Replace the outline of drawn polygon rid (points moved, added or removed by the user); its cells are
        recomputed (outside its holes, if imported with any), its id and name stay, so priors on the region keep
        applying."""
        cur = self.state()
        ops = cur["regions"].get("ops", [])
        op = next((o for o in ops if o.get("id") == rid and o.get("op") == "polygon"), None)
        if op is None:
            raise ValueError(f"no region polygon {rid}")
        if len(polygon_px) < 3:
            raise vocab.VocabError("a region needs at least 3 points")
        px, py = self.cells.px.to_numpy(), self.cells.py.to_numpy()
        rows = regmod.cells_in_polygon(px, py, polygon_px)
        for h in op.get("holes", []):  # an imported outline's holes stay out of the region
            rows = np.setdiff1d(rows, regmod.cells_in_polygon(px, py, h))
        if not len(rows) and not self.meta.get("image_only"):
            raise vocab.VocabError("the polygon contains no cells")
        new = dict(op, polygon=[[float(x), float(y)] for x, y in polygon_px], cells=self.cells.cell.to_numpy()[rows].tolist(),
                   edited_by=author, edited_at=_now())
        before = len(op["cells"])
        return self._commit("edit_region", message or f"{rid}: outline of region {op['name']} edited "
                                                      f"({before:,} -> {len(rows):,} cells)",
                            regions=dict(cur["regions"], ops=[new if o is op else o for o in ops]),
                            expected_parent=cur["version"])

    def region_colors(self):
        """Colors the user picked for regions ({name: "#rrggbb"}); a display setting of the session, not versioned."""
        p = self.dir / "region_colors.json"
        return json.load(open(p)) if p.exists() else {}

    def set_region_color(self, name, color=None):
        """Pick a region's color ("#rrggbb"), or None for the automatic one."""
        if color is not None and not re.fullmatch(r"#[0-9a-fA-F]{6}", str(color)):
            raise ValueError("color must look like #1a2b3c")
        cols = self.region_colors()
        if color is None:
            cols.pop(name, None)
        else:
            cols[name] = str(color).lower()
        dump_json(cols, self.dir / "region_colors.json", indent=1)
        return cols

    def rename_region(self, old, new, message=None):
        """Rename a region everywhere (all its polygons and every constraint that names it)."""
        new = regmod.validate_name(new)
        cols = self.region_colors()
        if old in cols:  # the picked color follows the name, and stays with the old name too: colors are not
            self.set_region_color(new, cols[old])  # versioned, so an Undo of the rename finds it again
        cur = self.state()
        ops = [dict(o, name=new) if o.get("name") == old else o for o in cur["regions"].get("ops", [])]
        if ops == cur["regions"].get("ops", []):
            raise ValueError(f"no drawn region named {old!r}")
        cons = []
        for c in cur["constraints"]:
            if old in c.get("regions_resolved", []) or old in c.get("regions", []):
                c = dict(c, regions=[new if x == old else x for x in c.get("regions", [])],
                         regions_resolved=[new if x == old else x for x in c.get("regions_resolved", [])])
            cons.append(c)
        return self._commit("rename_region", message or f"rename region {old} -> {new}",
                            regions=dict(cur["regions"], ops=ops), constraints=cons, expected_parent=cur["version"])

    def region_users(self, rid):
        """Priors that would lose their region if polygon rid were deleted (it is the region's last polygon)."""
        cur = self.state()
        ops = cur["regions"].get("ops", [])
        op = next((o for o in ops if o.get("id") == rid), None)
        if op is None:
            raise ValueError(f"no region polygon {rid}")
        still = any(o.get("name") == op["name"] for o in ops if o.get("id") != rid) or op["name"] in regmod.assign(
            self.cells, dict(cur["regions"], ops=[])).tolist()
        users = [] if still else [c for c in cur["constraints"] if op["name"] in c.get("regions_resolved", [])]
        return op, users

    def delete_region(self, rid, message=None):
        """Delete one drawn polygon. If it is the last polygon of a region that priors use, the priors are kept and keep
        applying to the region's cells (frozen into the prior), so deleting the drawing never undoes a prior."""
        cur = self.state()
        op, users = self.region_users(rid)
        keep = {}
        if users:
            reg = regmod.assign(self.cells, cur["regions"])
            keep = {op["name"]: self.cells.cell.to_numpy()[reg == op["name"]].tolist()}
        ids = {c["id"] for c in users}
        cons = [c if c["id"] not in ids else
                dict(c, regions=[r for r in c.get("regions", []) if r != op["name"]],
                     regions_resolved=[r for r in c.get("regions_resolved", []) if r != op["name"]],
                     cells_of={**c.get("cells_of", {}), **keep})
                for c in cur["constraints"]]
        msg = f"delete {rid} (region {op['name']})" + (
            f"; {', '.join(sorted(ids))} keep applying to its {len(keep[op['name']]):,} cells" if ids else "")
        return self._commit("delete_region", message or msg,
                            regions=dict(cur["regions"], ops=[o for o in cur["regions"]["ops"] if o.get("id") != rid]),
                            constraints=cons, expected_parent=cur["version"])

    def delete_region_named(self, name, message=None):
        """Delete a whole region: all its drawn polygons and the cells put into it without an outline, in one version
        (one Undo brings it back). Priors that use it keep applying to its cells (frozen into the prior), as when its
        last polygon is deleted."""
        cur = self.state()
        ops = cur["regions"].get("ops", [])
        mine = [o for o in ops if o.get("name") == name and o.get("op") in ("polygon", "cells_override")]
        if not mine:
            raise ValueError(f"no drawn region named {name!r}")
        rest = [o for o in ops if o not in mine]
        still = name in regmod.assign(self.cells, dict(cur["regions"], ops=[])).tolist()  # (from the data itself)
        users = [] if still else [c for c in cur["constraints"] if name in c.get("regions_resolved", [])]
        keep = {}
        if users:
            reg = regmod.assign(self.cells, cur["regions"])
            keep = {name: self.cells.cell.to_numpy()[reg == name].tolist()}
        ids = {c["id"] for c in users}
        cons = [c if c["id"] not in ids else
                dict(c, regions=[r for r in c.get("regions", []) if r != name],
                     regions_resolved=[r for r in c.get("regions_resolved", []) if r != name],
                     cells_of={**c.get("cells_of", {}), **keep})
                for c in cur["constraints"]]
        n_poly = sum(o["op"] == "polygon" for o in mine)
        msg = f"delete region {name} ({n_poly} polygon{'s' if n_poly != 1 else ''}" + (
            f", {len(mine) - n_poly} assignment{'s' if len(mine) - n_poly != 1 else ''}" if len(mine) > n_poly else "") + ")" + (
            f"; {', '.join(sorted(ids))} keep applying to its {len(keep[name]):,} cells" if ids else "")
        return self._commit("delete_region", message or msg, regions=dict(cur["regions"], ops=rest), constraints=cons,
                            expected_parent=cur["version"])

    def regions_info(self, version=None):
        """Drawn polygons, cells put into regions without an outline (assigned), and per-region cell counts."""
        r = self.result(version)
        counts = pd.Series(r["region"]).value_counts().to_dict()
        polys = [{k: o[k] for k in ("id", "name", "polygon", "holes", "author", "created_at") if k in o} | {"n_cells_drawn": len(o["cells"])}
                 for o in r["state"]["regions"].get("ops", []) if o["op"] == "polygon"]
        assigned = [{k: o[k] for k in ("id", "name", "author", "text", "created_at") if k in o} | {"n_cells": len(o["cells"])}
                    for o in r["state"]["regions"].get("ops", []) if o["op"] == "cells_override"]
        return {"source": r["state"]["regions"].get("source", "none"), "polygons": polys, "assigned": assigned,
                "regions": [{"name": n, "n_cells": int(counts.get(n, 0))} for n in self.region_names(version)],
                "n_unknown": int(counts.get("unknown", 0))}

    def revert(self, version, message=None):
        cur = self.state()
        old = self.state(version)
        return self._commit("revert", message or f"revert to v{version}", regions=old["regions"],
                            constraints=old["constraints"], corrections=old.get("corrections", []),
                            marker_step=old.get("marker_step", {"ops": []}), expected_parent=cur["version"])

    def apply_state(self, state, message="replayed"):
        """Commit the regions, priors, corrections and marker-step operations of a saved state (e.g. the one an
        exported notebook carries) as a new version. Polygons without their cell list get it from the polygon."""
        regions = dict(state["regions"])
        ops = []
        for o in regions.get("ops", []):
            if o.get("op") == "polygon" and not o.get("cells"):
                rows = regmod.cells_in_polygon(self.cells.px.to_numpy(), self.cells.py.to_numpy(), o["polygon"])
                o = dict(o, cells=self.cells.cell.to_numpy()[rows].tolist())
            ops.append(o)
        return self._commit("replay", message, regions=dict(regions, ops=ops), constraints=state.get("constraints", []),
                            corrections=state.get("corrections", []), marker_step=state.get("marker_step", {"ops": []}))

    def labels_hash(self, version=None):
        """Fingerprint of a version's labels (cell type per cell), to check a replay gives the same annotation."""
        return hashlib.sha1("\n".join(self.labels(version)).encode()).hexdigest()[:16]

    def undo(self):
        """Undo the last change. An undo restores the state before the change and remembers which version it restored
        ("restores"), so the next undo steps back further instead of undoing the undo."""
        cur = self.state()
        eff = cur.get("restores", cur["version"])  # the version whose content is current
        done = self.state(eff)
        if done["parent"] is None:
            raise ValueError("nothing to undo")
        first = done  # the first version of the same user action (group)
        while done.get("group") and first["parent"] is not None:
            prev = self.state(first["parent"])
            if prev.get("group") != done["group"] or prev["action"] == "undo" or prev["parent"] is None:
                break
            first = prev
        target = self.state(first["parent"]).get("restores", first["parent"])
        old = self.state(target)
        n = eff - first["version"] + 1
        what = (f"undo v{eff} ({done['message'][:60]})" if n == 1 else
                f"undo v{first['version']}-v{eff}: {n} changes" + (" by the agent" if done.get("by") == "agent" else "")
                + f" ({first['message'][:40]} ... {done['message'][:40]})")
        return self._commit("undo", what, regions=old["regions"],
                            constraints=old["constraints"], corrections=old.get("corrections", []),
                            marker_step=old.get("marker_step", {"ops": []}), expected_parent=cur["version"],
                            extra={"restores": target})

    # ---------- hand corrections ----------
    def _cells_for(self, region, cells, only_types, version=None):
        r = self.result(version)
        if region:
            if region not in self.region_names(version):
                raise vocab.VocabError(f"no region named {region!r}; regions: {self.region_names(version)}")
            cells = self.cells.cell.to_numpy()[r["region"] == region].tolist()
        cells = [int(c) for c in cells or []]
        if only_types:
            keep = vocab.resolve(only_types, self.types, self.type_groups, "cell type")
            lab = np.array(self.types)[r["pred"][[self.row_of(c) for c in cells]]]
            cells = [c for c, l in zip(cells, lab) if l in keep]
        if not cells:
            raise ValueError("no cells match")
        return cells

    def label_cells(self, cell_type, region=None, cells=None, only_types=None, text="", author=None):
        """Hand-label cells. They are locked to cell_type and retrain the expression model for all other cells."""
        if self.scheme["kind"] == "markers" and cell_type in self.type_groups and cell_type not in self.types:
            raise vocab.VocabError(f"{cell_type} is a lineage / parent type; label the cells with one of its cell types: "
                                   + ", ".join(self.type_groups[cell_type]))
        label = vocab.resolve([cell_type], self.types, {}, "cell type")[0]
        cur = self.state()
        cells = self._cells_for(region, cells, only_types)
        corr = cur.get("corrections", [])
        i = 1
        while f"L{i}" in {c["id"] for c in corr}:
            i += 1
        new = {"id": f"L{i}", "cells": cells, "label": label, "text": text, "author": author, "region": region,
               "only_types": only_types}
        return self._commit("label_cells", f"L{i}: {len(cells)} cells labeled {label}" + (f" ({text})" if text else ""),
                            corrections=corr + [new], expected_parent=cur["version"])

    def remove_correction(self, cid, message=None):
        cur = self.state()
        corr = [c for c in cur.get("corrections", []) if c["id"] != cid]
        if len(corr) == len(cur.get("corrections", [])):
            raise ValueError(f"no correction {cid}")
        return self._commit("remove_correction", message or f"remove {cid}", corrections=corr, expected_parent=cur["version"])

    # ---------- local re-clustering of the marker step ----------
    def _recluster_op(self, target, resolution, marker_edits, text, author, cur):
        if self.scheme["kind"] != "markers":
            raise ValueError("re-clustering needs a marker-based annotation")
        if resolution not in (markers.AUTO, None):
            resolution = float(resolution)
            if not 0.1 <= resolution <= 10:
                raise vocab.VocabError("resolution must be 'auto' or a number between 0.1 and 10")
        resolution = resolution if resolution is not None else markers.AUTO
        ops = cur.get("marker_step", {}).get("ops", [])
        mres = self.marker_result(cur)
        valid = {"root"} | {r["id"] for r in mres["records"]} | set(self.node_names)
        if target not in valid:
            raise vocab.VocabError(f"unknown target {target!r}: use 'root', a cell type, or a cluster id from list_clusters")
        edits = {}
        for t, mk in (marker_edits or {}).items():
            t = vocab.resolve([t], self.node_names, {}, "cell type")[0]
            p = markers.parse(f"{t}: {mk}", self.panel)
            if not p["ok"]:
                raise vocab.VocabError("; ".join(p["errors"]))
            edits[t] = markers.to_text(p["tree"]).split(":", 1)[1].strip()
        i = 1
        while f"K{i}" in {o["id"] for o in ops}:
            i += 1
        return {"op": "recluster", "id": f"K{i}", "target": target, "resolution": resolution, "markers": edits,
                "text": text, "author": author}

    @staticmethod
    def _op_sig(op):
        return json.dumps({k: op[k] for k in ("id", "target", "resolution", "markers")}, sort_keys=True)

    def preview_recluster(self, target, resolution=markers.AUTO, marker_edits=None):
        """Re-cluster one level ('root' or a type) or one cluster without committing; report what would change in the
        marker step (the expression model is retrained only on commit)."""
        cur = self.state()
        op = self._recluster_op(target, resolution, marker_edits, "", None, cur)
        ops = cur.get("marker_step", {}).get("ops", [])
        before = self.marker_result(cur)
        after = self._apply_recluster(before, op, ops + [op])
        # the commit reuses exactly this result: Leiden on a GPU-built graph is not bit-reproducible, and the
        # automatic resolution choice can flip between near-equal candidates
        self._previews = {(cur["version"], self._op_sig(op)): after}
        new_recs = [r for r in after["records"] if r["id"].startswith(op["id"] + ":")]
        rows = np.unique(np.concatenate([after["members"][r["id"]] for r in new_recs])) if new_recs else np.zeros(0, int)
        tr = pd.DataFrame({"from": before["labels"][rows], "to": after["labels"][rows]})
        tr = tr[tr["from"] != tr["to"]]
        levels = [n for n in after["nodes"] if n.get("prefix") == op["id"] + ":"]
        return {"based_on_version": cur["version"], "target": target, "n_cells": int(len(rows)),
                "n_marker_labels_changed": int(len(tr)),
                "transitions": tr.value_counts().head(10).reset_index().to_dict("records"),
                "levels": [{k: n[k] for k in ("node", "n_cells", "resolution", "tried", "assigned_frac")} for n in levels],
                "new_clusters": [{k: r[k] for k in ("id", "parent", "n_cells", "assigned", "margin")}
                                 for r in sorted(new_recs, key=lambda r: -r["n_cells"])[:12]],
                "marker_edits": op["markers"]}

    def recluster(self, target, resolution=markers.AUTO, marker_edits=None, text="", author=None):
        """Commit a local re-clustering. Priors, regions and corrections are kept; the expression model is retrained
        on the new marker-step labels (and corrections re-applied) the next time the version is computed."""
        cur = self.state()
        op = self._recluster_op(target, resolution, marker_edits, text, author, cur)
        ms = {"ops": cur.get("marker_step", {}).get("ops", []) + [op]}
        previewed = getattr(self, "_previews", {}).get((cur["version"], self._op_sig(op)))
        if previewed is not None:
            with self._lock:
                key = self._mkey(ms["ops"])
                self._save_mres(key, previewed)
                if not hasattr(self, "_mres"):
                    self._mres = {}
                self._mres[key] = previewed
        res = "auto" if op["resolution"] == markers.AUTO else f"{op['resolution']:g}"
        return self._commit("recluster", f"{op['id']}: re-clustered {target} (resolution {res})"
                            + (f", markers edited for {', '.join(op['markers'])}" if op["markers"] else "")
                            + (f" ({text})" if text else ""), marker_step=ms, expected_parent=cur["version"])

    def cell_info(self, row, version=None):
        r = self.result(version)
        t = np.array(self.types)
        c = self.cells.iloc[row]
        hand = bool(np.isin(row, r["locked_rows"]))
        if hand:  # show what the expression model itself thinks of a hand-labeled cell
            lp = self.base(r["state"])["logp"][row].astype(float)
            idx = np.argsort(-lp)[:3]
            top = [{"type": t[i], "p": float(np.exp(lp[i]))} for i in idx]
        else:
            top = [{"type": t[i], "p": float(p)} for i, p in zip(r["top_idx"][row], r["top_p"][row])]
        return {"cell": int(c.cell), "label": str(t[r["pred"][row]]), "confidence": float(r["conf"][row]), "top": top,
                "expression_label": str(t[r["base_pred"][row]]), "expression_conf": float(r["base_conf"][row]),
                "hand_labeled": hand, "region": str(r["region"][row]),
                "depth_um": round(float(c.depth_um), 1),
                "total_counts": int(c.total_counts), "x_um": round(float(c.x), 1), "y_um": round(float(c.y), 1)} \
            | self._cluster_info(row, r["state"])

    def _cluster_info(self, row, st):
        if self.scheme["kind"] != "markers":
            return {}
        mres = self.marker_result(st)
        cid = str(mres["cluster_of"][row])
        r = next((x for x in mres["records"] if x["id"] == cid), {})
        return {"cluster": cid, "marker_label": str(mres["labels"][row]), "cluster_scores": r.get("scores", {}),
                "cluster_assigned": r.get("assigned"), "cluster_resolution": r.get("resolution")}

    # ---------- rule suggestions (free text from reviewers, turned into constraints by the agent) ----------
    def add_suggestion(self, text, author, cell=None, group=None, version=None):
        if not text.strip():
            raise ValueError("suggestion text is empty")
        sid = f"S{uuid.uuid4().hex[:6]}"
        rec = {"id": sid, "event": "created", "text": text.strip(), "author": author, "cell": cell, "group": group,
               "version": version or self.versions()[-1], "time": _now()}
        self._append("suggestions.jsonl", rec)
        return sid

    def resolve_suggestion(self, sid, status, note="", resolved_by="agent"):
        if status not in ("accepted", "rejected", "open"):
            raise ValueError("status must be accepted, rejected or open")
        if sid not in {s["id"] for s in self.suggestions()}:
            raise ValueError(f"no suggestion {sid}")
        self._append("suggestions.jsonl", {"id": sid, "event": status, "note": note, "author": resolved_by, "time": _now()})

    def suggestions(self, status=None):
        p = self.dir / "suggestions.jsonl"
        if not p.exists():
            return []
        out = {}
        for line in open(p):
            e = json.loads(line)
            if e["event"] == "created":
                out[e["id"]] = e | {"status": "open", "resolution_note": ""}
            elif e["id"] in out:
                out[e["id"]].update(status=e["event"], resolution_note=e.get("note", ""), resolved_by=e["author"])
        rows = list(out.values())
        return [r for r in rows if status is None or r["status"] == status]

    def _append(self, name, rec):
        with open(self.dir / name, "a") as f, osutil.locked(f):
            f.write(json.dumps(rec) + "\n")

    # ---------- review ----------
    def review_list(self, gid, version=None):
        """All conflict cells of a group in a fixed random order, identical for every reviewer."""
        sel = confmod.select(self.result(version)["conflicts"], gid)
        return sel.sample(frac=1, random_state=0) if len(sel) else sel

    def review_queue(self, gid, n=8, version=None):
        sel = self.review_list(gid, version).head(n)
        done = self.verdicts()
        reviewed = set(done.cell) if len(done) else set()
        return [r | {"already_reviewed": r["cell"] in reviewed} for r in sel.to_dict("records")]

    def row_of(self, cell):
        if not hasattr(self, "_row_of"):
            self._row_of = pd.Series(np.arange(len(self.cells)), index=self.cells.cell.to_numpy())
        return int(self._row_of[int(cell)])

    def record_verdicts(self, cells, verdict, note="", reviewer="agent", version=None, group=None):
        if verdict not in vocab.VERDICTS:
            raise vocab.VocabError(f"verdict must be one of {list(vocab.VERDICTS)}")
        v = version or self.versions()[-1]
        with open(self.dir / "verdicts.jsonl", "a") as f, osutil.locked(f):  # several reviewers may write at once
            for c in cells:
                f.write(json.dumps({"cell": int(c), "verdict": verdict, "note": note, "reviewer": reviewer,
                                    "version": v, "group": group, "time": _now()}) + "\n")
        return len(cells)

    def verdicts(self, latest=False):
        """All verdict records; latest=True keeps only the last verdict per (cell, reviewer)."""
        p = self.dir / "verdicts.jsonl"
        if not p.exists() or p.stat().st_size == 0:
            return pd.DataFrame(columns=["cell", "verdict", "note", "reviewer", "version", "group", "time"])
        v = pd.read_json(p, lines=True)
        return v.drop_duplicates(["cell", "reviewer"], keep="last") if latest else v

    # ---------- figures ----------
    def fig_region_map(self, version=None, conflict_group=None):
        r = self.result(version)
        hl = None
        if conflict_group is not None:
            hl = confmod.select(r["conflicts"], conflict_group).row.to_numpy(dtype=int) if conflict_group else r["conflicts"].row.to_numpy(dtype=int)
        out = self.dir / "figures" / f"map_v{r['state']['version']}_{_tag(conflict_group)}.png"
        return render.region_map(self.cells, r["region"], out, title=f"sample {self.sample_id} v{r['state']['version']} "
                                 f"regions ({r['state']['regions']['source']})", highlight=hl,
                                 highlight_label=conflict_group or "conflicts", chosen=self.region_colors())

    def fig_conflicts(self, gid, n=6, version=None):
        q = self.review_queue(gid, n, version)
        if not q:
            raise ValueError(f"no conflicts in group {gid!r}")
        labels = self.labels(version)
        out = self.dir / "figures" / f"conflicts_{_tag(gid)}.jpg"
        from .importer import image_of
        return render.conflict_sheet(self.cells, q, image_of(self.sample_id), labels, out, title=gid,
                                     lineage=self.lineage_labels(version), palette=self.lineage_colors(),
                                     um_per_px=self.he_um_per_px), q

    # ---------- export ----------
    def cell_ids(self):
        """Original Xenium cell ids (obs names of the source h5ad files), one per row of self.cells."""
        if not hasattr(self, "_cell_ids"):
            self._cell_ids = sample_cell_ids(self.sample_id)
        return self._cell_ids

    def type_path(self, t):
        """Types from the top level down to t (marker tree), or [lineage, t] for the reference taxonomy."""
        if self.scheme["kind"] == "markers":
            path = [t]
            while self.scheme["parent"].get(path[0]):
                path.insert(0, self.scheme["parent"][path[0]])
            return path
        lin = self.lineage_of_type.get(t, t)
        return [t] if lin == t else [lin, t]

    def export_table(self, version=None):
        """One row per cell: original cell id first, then region, cell type, lineage, the full type path, confidence,
        expression-only label, marker cluster, whether it was hand-labeled, and coordinates."""
        r = self.result(version)
        types = np.array(self.types, dtype=object)
        lab = types[r["pred"]]
        paths = {t: self.type_path(t) for t in self.types}
        depth = max(len(p) for p in paths.values())
        df = pd.DataFrame({"cell_id": self.cell_ids(),
                           "region": np.where(r["region"] == "unknown", "", r["region"]).astype(object),
                           "cell_type": lab,
                           "lineage": np.array([paths[t][0] for t in self.types], dtype=object)[r["pred"]]})
        for k in range(depth):
            lut = np.array([paths[t][k] if k < len(paths[t]) else "" for t in self.types], dtype=object)
            df[f"level_{k + 1}"] = lut[r["pred"]]
        df["confidence"] = r["conf"].round(4)
        df["expression_label"] = types[r["base_pred"]]
        if self.scheme["kind"] == "markers":
            df["marker_cluster"] = self.marker_result(r["state"])["cluster_of"]
        df["hand_labeled"] = np.isin(np.arange(len(self.cells)), r["locked_rows"])
        from . import niches, embedding
        meta, lab = niches.current(self)
        if meta is not None:  # the current niche result, by name
            df["niche"] = np.array(niches.niche_names(self), dtype=object)[lab]
        if embedding.current(self.sample_id):  # Leiden clusters and UMAP of the sample
            df["leiden"] = np.char.add("L", (embedding.leiden(self.sample_id) + 1).astype(str))
            um = embedding.coords(self.sample_id, "umap")
            df["umap_1"], df["umap_2"] = um[:, 0].round(4), um[:, 1].round(4)
        df["x_um"], df["y_um"] = self.cells.x.round(2).to_numpy(), self.cells.y.round(2).to_numpy()
        return df

    def export(self, version=None):
        r = self.result(version)
        v = r["state"]["version"]
        d = self.dir / "exports" / f"v{v:04d}"
        d.mkdir(parents=True, exist_ok=True)
        self.export_table(version).to_csv(d / "cells.csv", index=False)
        dump_json(r["state"], d / "state.json", indent=1)
        r["conflicts"].to_csv(d / "conflicts.csv", index=False)
        nf = self.not_found_table(v)  # (always written, empty when every type has cells)
        nf.to_csv(d / "types_not_found.csv", index=False)
        lines = [f"# Session {self.id}, sample {self.sample_id}, version {v}", ""]
        for h in self.history():
            if h["version"] <= v:
                lines.append(f"- v{h['version']} ({h['created_at']}, {h['action']}): {h['message']}")
        lines += ["", "## Constraints"] + [f"- {cmod.describe(c)}  (\"{c['text']}\")" for c in r["state"]["constraints"]]
        if len(nf):  # the list's types without a cell: not silently gone (types_not_found.csv has the evidence)
            lines += ["", "## Cell types of the list without cells"] + [f"- {t}: {why}" for t, why in zip(nf.cell_type, nf.reason)]
        (d / "CHANGELOG.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
        return str(d)
