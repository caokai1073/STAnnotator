"""The agent's tools take the argument forms agents were seen to send (usage report dadbc40e, 0.2.65): show_area
tile ranges "H12-J16" and "F-K 12-16"; highlight as one name or a JSON list in a string (show_area,
show_tissue_overview); type_structure on a group of the marker list (its types' cells) and, without cell_type, a
message listing the types; propose_marker_list without summary; propose_refinement with "op" for "kind", questions
as {"question": ...} and prior findings without "cells" (the type or title used); an argument a tool does not have
(color_by, tile) refused with the tool's own. Calls go through the MCP server's own argument validation. Runs in a temporary data folder (the example sample)."""
import asyncio, json, os, shutil, tempfile
EX = os.path.join(os.path.dirname(__file__), "..", "examples", "cadinu_merfish")
home = tempfile.mkdtemp(prefix="stagent_lenient_")
os.environ["STAGENT_HOME"] = home
os.environ["STAGENT_SETTINGS_DIR"] = os.path.join(home, "cfg")
from stagent import importer, iterate, mcp_server, plausibility
from stagent.session import Session


def call(tool, args):
    async def go():
        return await mcp_server.mcp.call_tool(tool, args)
    try:
        return asyncio.run(go()), None
    except Exception as e:
        return None, str(e)


try:
    importer.import_sample("s1", os.path.join(EX, "cadinu_merfish_D0_m3a_1_slice_2.h5ad"), progress=lambda *a: None)
    s = Session.create("s1", "none", method="markers", markers_text=open(os.path.join(EX, "mouse_colon_merfish_markers.txt")).read())
    s.base(progress=lambda *a: None)
    s.result()
    mcp_server._active["session"] = s
    g = plausibility.scan(s)["grid"]
    r0, r1, c1 = g["rows"][1], g["rows"][3], min(4, g["nx"])
    # tile ranges
    a = plausibility.parse_tiles(g, f"{r0}2:{r1}{c1}")
    assert plausibility.parse_tiles(g, f"{r0}2-{r1}{c1}") == a == plausibility.parse_tiles(g, f"{r0}-{r1} 2-{c1}")
    try:
        plausibility.parse_tiles(g, "ZZ99")
        raise AssertionError("an unknown tile was accepted")
    except ValueError:
        pass
    out, err = call("show_area", {"area": f"{r0}-{r1} 2-{c1}", "highlight": '["Epithelial", "Fibroblasts"]'})
    assert err is None, err
    out, err = call("show_tissue_overview", {"highlight": "Epithelial"})
    assert err is None, err
    print("show_area: tile ranges 'B2-D4' and 'B-D 2-4'; highlight as one name or a JSON list in a string")
    # type_structure: a group; and no cell_type
    groups = {k: v for k, v in (s.type_groups or {}).items() if v}
    grp = max(groups, key=lambda k: len(groups[k]))
    out, err = call("type_structure", {"cell_type": grp})
    assert err is None, err
    res = json.loads(out[0].text if isinstance(out, list) else out[0][0].text)
    assert res["n_cells"] >= 100, res.get("n_cells")
    out, err = call("type_structure", {})
    assert err and "give cell_type" in err, err
    print(f"type_structure: the group {grp!r} ({res['n_cells']} cells); without cell_type a list of the types")
    # propose_marker_list without summary
    out, err = call("propose_marker_list", {"text": s.scheme["text"]})
    assert err is None or "summary" not in err, err
    # propose_refinement: op, question dicts, findings without cells
    iterate.start_round(s)
    iterate.mark_asked(s)
    t = list(s.types)[1]
    rec = iterate.propose(s, "x", [{"op": "add_marker", "type": t, "marker": f"{s.panel[0]}+", "reason": "r"}],
                          questions=[{"question": "Is this tissue healthy?"}],
                          findings=[{"title": f"{t} in the wrong place", "rule": "R1", "evidence": "e"}])
    assert rec["edits"][0]["kind"] == "add_marker" and rec["questions"] == ["Is this tissue healthy?"]
    rec2 = iterate.propose(s, "y", [{"op": "add_marker", "kind": None, "type": t, "marker": f"{s.panel[0]}+"}])
    assert rec2["edits"][0]["kind"] == "add_marker", rec2["edits"]  # ("op" with an empty "kind")
    assert rec["findings"][0]["cells"] == f"{t} in the wrong place", rec["findings"]
    print("propose_refinement: 'op' for 'kind', questions as objects, findings without 'cells'")
    # an argument a tool does not have: told with the tool's own (FastMCP dropped it silently: the default ran)
    out, err = call("show_embedding", {"color_by": "leiden"})
    assert err and "has no argument 'color_by'" in err and "color, scope" in err, err
    out, err = call("show_area", {"tile": "B2"})
    assert err and "has no argument 'tile'" in err and "area" in err, err
    out, err = call("list_samples", {"session_id": "x"})  # (a tool without arguments: it runs and says what it left out)
    assert err is None, err
    blocks, structured = (out if isinstance(out, tuple) else (out, None))
    assert "'session_id' was ignored" in blocks[0].text, blocks[0].text
    assert structured is None or "'session_id' was ignored" in str(structured.get("result", "")), structured
    print("an unknown argument (color_by, tile): refused with the tool's own arguments; added to a tool without any: ignored")
    # usage report 0.2.66 (de5c52f7): agents name the open annotation on every call; markers_text for text; by="cell_type"
    out, err = call("type_confusion", {"session_id": s.id})
    assert err is None, err
    out, err = call("type_confusion", {"session_id": "another_annotation"})
    assert err and "works on the open annotation" in err and "resume_session" in err, err
    out, err = call("qc_overview", {"session_id": "another_annotation"})  # (a tool without arguments about the annotation)
    assert err and "works on the open annotation" in err, err
    out, err = call("qc_overview", {"session_id": s.id})
    assert err is None, err
    blocks = out[0] if isinstance(out, tuple) else out
    assert "was ignored" not in blocks[0].text, blocks[0].text
    out, err = call("check_marker_list", {"markers_text": s.scheme["text"]})
    assert err is None, err
    big = __import__("collections").Counter(s.labels()).most_common(1)[0][0]
    out, err = call("de_genes", {"by": "cell_type", "group": big, "top": 5})
    assert err is None, err
    print("session_id of the open annotation ignored (another one: told to switch); markers_text read as text; "
          "by='cell_type' as 'cell type'")
    # rename_type with the renamed type's markers: both applied (the markers were dropped before)
    g = s.panel[:2]
    text, problems = iterate.apply_edits(s.scheme["text"], [{"kind": "rename_type", "type": t, "new_name": "Renamed X",
                                                            "markers": f"{g[0]}+ {g[1]}+"}], s.panel)
    line = next(l for l in text.splitlines() if l.strip().startswith("Renamed X:"))
    assert f"{g[0]}+" in line and f"{g[1]}+" in line and len(line.split(":", 1)[1].split()) == 2, line
    print("rename_type with markers: the new name and its markers")
    # a finding written as {"rule", "finding"} only
    rec3 = iterate.propose(s, "z", [], findings=[{"rule": "SI-01", "finding": "Epithelial cells lie in the mucosa. No conflict."}])
    f0 = rec3["findings"][0]
    assert f0["cells"].startswith("Epithelial cells lie") and f0["evidence"].startswith("Epithelial"), f0
    print("a finding given as rule + finding: taken (its text as cells and evidence)")
    print("ok")
finally:
    shutil.rmtree(home, ignore_errors=True)
