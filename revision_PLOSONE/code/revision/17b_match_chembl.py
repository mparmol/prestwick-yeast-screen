"""17b_match_chembl.py - PLOS ONE revision R2

Maps the 1,512 compound names of the screened Prestwick library to the ChEMBL molecules with
growth-inhibition data against S. cerevisiae (17a_fetch_chembl.py) and summarizes, per library
compound, the reported potencies in micromolar.

Matching: names are lower-cased, salt and hydrate words removed and non-alphanumeric
characters dropped; a library name matches a ChEMBL molecule when it equals its preferred
name or one of its synonyms after the same normalization (salt and parent forms are pooled
through the ChEMBL parent identifier). Units: ug/mL converted with the molecular weight of the
tested form; nM and uM converted directly; other units ignored.

Per compound: n_records, median_uM (censored values '>' / '>=' taken at their bound),
min_uM and the classification
  active_le10   median reported value <= 10 uM (the concentration screened here)
  inactive_gt10 median reported value > 10 uM
Output: data/external/prestwick_chembl_summary.csv, data/external/prestwick_chembl_records.csv
"""
import csv, re, statistics
from collections import defaultdict
from pathlib import Path

ROOT = Path("Continuacion_2026/Revision_PLOSONE")
EXT = ROOT / "data" / "external"
SALTS = r"\b(hydrochloride|dihydrochloride|trihydrochloride|hydrobromide|hydrobromid|hydroiodide|sulfate|sulphate|bisulfate|" \
        r"hemisulfate|nitrate|mesylate|mesilate|dimesylate|maleate|dimaleate|fumarate|hemifumarate|tartrate|bitartrate|" \
        r"citrate|dicitrate|succinate|acetate|diacetate|phosphate|diphosphate|lactate|tosylate|besylate|bromide|chloride|" \
        r"dichloride|iodide|sodium|disodium|potassium|calcium|magnesium|lithium|hydrate|monohydrate|dihydrate|trihydrate|" \
        r"hemihydrate|sesquihydrate|salt|ethanolamine|meglumine|hyclate|pamoate|oxalate|malate|gluconate|napadisylate|" \
        r"napsylate|methylsulfate|methylbromide|methylsulphate|hydrogen|anhydrous|base|free|dl|l|d|s|r)\b"


def norm(x):
    x = x.lower().replace("&", " ")
    x = re.sub(r"\(.*?\)", " ", x)                      # drop parenthesized qualifiers, e.g. (Z,E), (+/-)
    x = re.sub(SALTS, " ", x)
    return re.sub(r"[^a-z0-9]", "", x)


lib = {}
with open(ROOT / "data" / "library_map.csv", encoding="utf-8") as f:
    for r in csv.DictReader(f):
        c = (r["compound"] or "").strip()
        if c and c.upper() != "CONTROL":
            lib[c] = norm(c)
mols = {}
with open(EXT / "chembl_scerevisiae_molecules.csv", encoding="utf-8") as f:
    for r in csv.DictReader(f):
        mols[r["molecule_chembl_id"]] = r
key2parent = defaultdict(set)
for m in mols.values():
    names = [m["pref_name"]] + [s for s in m["synonyms"].split(" | ") if s]
    for n in names:
        k = norm(n)
        if len(k) >= 4:
            key2parent[k].add(m["parent_chembl_id"])
acts = list(csv.DictReader(open(EXT / "chembl_scerevisiae_activities.csv", encoding="utf-8")))
# records obtained with genetically modified or drug-hypersensitive strains are excluded, so that the
# external potencies refer to wild-type or reference strains (assay description keywords)
ENGINEERED = re.compile(r"delet|deficien|knock-?out|mutant|over-?expres|over express|expressing|harbo|carrying|plasmid|"
                        r"hypersens|lacking|null|disrupt|pdr\d|pdr5|erg\d|cdr\d|mdr\d|\bdelta\b|Δ|recombinant|"
                        r"heterologous|reporter|engineered|transformant", re.I)
n_eng = sum(1 for a in acts if ENGINEERED.search(a["assay_description"] or ""))
print("records from engineered or hypersensitive strains excluded:", n_eng, "of", len(acts))
acts = [a for a in acts if not ENGINEERED.search(a["assay_description"] or "")]
by_parent = defaultdict(list)
for a in acts:
    if a["data_validity_comment"]:
        continue
    try:
        v = float(a["standard_value"])
    except (TypeError, ValueError):
        continue
    u = a["standard_units"]; mw = mols.get(a["molecule_chembl_id"], {}).get("full_mwt", "")
    if u == "nM":
        uM = v / 1000
    elif u in ("uM", "µM"):
        uM = v
    elif u == "ug.mL-1" and mw:
        uM = v / float(mw) * 1000
    else:
        continue
    par = mols.get(a["molecule_chembl_id"], {}).get("parent_chembl_id") or a["parent_molecule_chembl_id"] or a["molecule_chembl_id"]
    by_parent[par].append(dict(a, value_uM=uM))

rows, recs = [], []
for c, k in sorted(lib.items()):
    pars = key2parent.get(k, set())
    rr = [x for p in pars for x in by_parent.get(p, [])]
    if not rr:
        rows.append({"compound": c, "chembl_parent": ";".join(sorted(pars)), "n_records": 0, "n_documents": 0,
                     "median_uM": "", "min_uM": "", "max_uM": "", "types": "", "class": "no_data"})
        continue
    vals = [x["value_uM"] for x in rr]
    med = statistics.median(vals)
    rows.append({"compound": c, "chembl_parent": ";".join(sorted(pars)), "n_records": len(rr),
                 "n_documents": len({x["document_chembl_id"] for x in rr}),
                 "median_uM": round(med, 4), "min_uM": round(min(vals), 4), "max_uM": round(max(vals), 4),
                 "types": ";".join(sorted({x["standard_type"] for x in rr})),
                 "class": "active_le10" if med <= 10 else "inactive_gt10"})
    for x in rr:
        recs.append({"compound": c, "molecule_chembl_id": x["molecule_chembl_id"], "standard_type": x["standard_type"],
                     "relation": x["standard_relation"], "value": x["standard_value"], "units": x["standard_units"],
                     "value_uM": round(x["value_uM"], 4), "document_chembl_id": x["document_chembl_id"],
                     "document_year": x["document_year"], "assay_chembl_id": x["assay_chembl_id"],
                     "assay_description": x["assay_description"]})
with open(EXT / "prestwick_chembl_summary.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
with open(EXT / "prestwick_chembl_records.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=list(recs[0].keys())); w.writeheader(); w.writerows(recs)
n = defaultdict(int)
for r in rows:
    n[r["class"]] += 1
print("library compounds:", len(rows), dict(n))
