"""17a_fetch_chembl.py - PLOS ONE revision R2 (PONE-D-26-39244R1)

External yeast data for the reference-set analysis (editor, major comment 6; reviewer 3).
Downloads from ChEMBL every growth-inhibition measurement (MIC, MIC50, MIC80, IC50, IC80,
GI50) recorded against the organism target Saccharomyces cerevisiae (CHEMBL361), together
with the names, synonyms and molecular weights of the molecules, and writes them to
data/external/. ChEMBL data are released under CC BY-SA 3.0 (Zdrazil et al. 2024).

Run from the project root:  python -I Continuacion_2026/Revision_PLOSONE/R/17a_fetch_chembl.py
"""
import csv, json, sys, time, urllib.request, urllib.parse
from pathlib import Path

OUT = Path("Continuacion_2026/Revision_PLOSONE/data/external"); OUT.mkdir(parents=True, exist_ok=True)
API = "https://www.ebi.ac.uk/chembl/api/data"
TYPES = ["MIC", "MIC50", "MIC80", "IC50", "IC80", "GI50"]


def get(url, tries=5):
    for k in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=120) as r:
                return json.loads(r.read().decode("utf-8"))
        except Exception as e:  # transient network errors
            print("retry", k + 1, e, file=sys.stderr); time.sleep(5 * (k + 1))
    raise RuntimeError("failed: " + url)


acts = []
for st in TYPES:
    off = 0
    while True:
        q = urllib.parse.urlencode({"target_chembl_id": "CHEMBL361", "standard_type": st, "limit": 1000, "offset": off})
        d = get(f"{API}/activity.json?{q}")
        for a in d["activities"]:
            acts.append({k: a.get(k) for k in ["activity_id", "molecule_chembl_id", "parent_molecule_chembl_id", "molecule_pref_name",
                                               "standard_type", "standard_relation", "standard_value", "standard_units",
                                               "assay_chembl_id", "assay_description", "document_chembl_id", "document_year",
                                               "data_validity_comment"]})
        off += 1000
        if not d["page_meta"]["next"]:
            break
    print(st, "records so far", len(acts))

with open(OUT / "chembl_scerevisiae_activities.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=list(acts[0].keys())); w.writeheader(); w.writerows(acts)

ids = sorted({a["molecule_chembl_id"] for a in acts} | {a["parent_molecule_chembl_id"] for a in acts if a["parent_molecule_chembl_id"]})
mols = []
for i in range(0, len(ids), 50):
    q = urllib.parse.urlencode({"molecule_chembl_id__in": ",".join(ids[i:i + 50]), "limit": 50})
    d = get(f"{API}/molecule.json?{q}")
    for m in d["molecules"]:
        syn = [s["molecule_synonym"] for s in (m.get("molecule_synonyms") or [])]
        props = m.get("molecule_properties") or {}
        hier = m.get("molecule_hierarchy") or {}
        mols.append({"molecule_chembl_id": m["molecule_chembl_id"], "pref_name": m.get("pref_name") or "",
                     "parent_chembl_id": hier.get("parent_chembl_id") or m["molecule_chembl_id"],
                     "full_mwt": props.get("full_mwt") or "", "max_phase": m.get("max_phase") or "",
                     "synonyms": " | ".join(sorted(set(syn)))})
    print("molecules", len(mols))
with open(OUT / "chembl_scerevisiae_molecules.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=list(mols[0].keys())); w.writeheader(); w.writerows(mols)
json.dump({"retrieved": time.strftime("%Y-%m-%d"), "target": "CHEMBL361 (Saccharomyces cerevisiae, organism)",
           "standard_types": TYPES, "n_activities": len(acts), "n_molecules": len(mols),
           "chembl_release": get(f"{API}/status.json").get("chembl_db_version")},
          open(OUT / "chembl_retrieval_info.json", "w"), indent=1)
print("done", len(acts), len(mols))
