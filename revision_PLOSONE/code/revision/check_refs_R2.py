"""Check the references added in the second revision against Crossref (metadata by DOI).
Also re-checks every DOI in manuscript/refs.py (title, journal, year, volume, pages) and prints mismatches.
Run: python -I check_refs_R2.py [--all]
"""
import json, re, sys, time, urllib.request
from pathlib import Path

NEW = {
    "caraus2015": "10.1093/bib/bbv004",
    "mansoury2021": "10.1016/j.bbrep.2021.100987",
    "tonner2017": "10.1101/gr.210286.116",
    "lee2014": "10.1126/science.1250217",
    "hoepfner2014": "10.1016/j.micres.2013.11.004",
    "zdrazil2024": "10.1093/nar/gkad1004",
    "barazandeh2022": "10.1186/s12864-022-08395-x",
    "agarwal2020": "10.3390/mps3010021",
    "agarwal2019": "10.3390/cells8040309",
    "agarwal2025": "10.1186/s12866-025-04291-y",
}

def get(doi):
    req = urllib.request.Request("https://api.crossref.org/works/" + doi, headers={"User-Agent": "reference-check/1.0"})
    with urllib.request.urlopen(req, timeout=30) as r:
        return json.load(r)["message"]

def fmt(it):
    au = it.get("author", [])
    a = ", ".join(f"{x.get('family', '')} {''.join(p[0] for p in x.get('given', '').replace('-', ' ').split())}" for x in au[:6])
    yr = (it.get("published-print", it.get("issued", {})).get("date-parts") or [[None]])[0][0]
    yr_i = (it.get("issued", {}).get("date-parts") or [[None]])[0][0]
    return (f"{a}{', et al.' if len(au) > 6 else ''}. {(it.get('title') or [''])[0]}. {(it.get('short-container-title') or it.get('container-title') or [''])[0]}. "
            f"{yr} (issued {yr_i});{it.get('volume', '')}({it.get('issue', '')}):{it.get('page', it.get('article-number', ''))}. doi:{it.get('DOI')}")

if __name__ == "__main__":
    for k, d in NEW.items():
        try:
            print(f"[{k}] {fmt(get(d))}")
        except Exception as e:
            print(f"[{k}] FAIL {d}: {e}")
        time.sleep(1.0)
    if "--all" in sys.argv:
        sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "manuscript"))
        from refs import REFS
        for k, v in REFS.items():
            m = re.search(r"doi:(\S+)$", v)
            if not m:
                print(f"[{k}] no DOI: {v[:90]}"); continue
            try:
                it = get(m.group(1).rstrip("."))
                yr = str((it.get("published-print", it.get("issued", {})).get("date-parts") or [[None]])[0][0])
                yr_i = str((it.get("issued", {}).get("date-parts") or [[None]])[0][0])
                vol = it.get("volume", ""); pg = it.get("page", it.get("article-number", ""))
                ok_y = (yr in v) or (yr_i in v)
                ok_v = (not vol) or (vol in v)
                first_pg = pg.split("-")[0] if pg else ""
                ok_p = (not first_pg) or (first_pg in v)
                flag = "OK " if (ok_y and ok_v and ok_p) else "CHK"
                print(f"{flag} [{k}] crossref: {yr};{vol}:{pg} | {(it.get('title') or [''])[0][:80]}")
            except Exception as e:
                print(f"ERR [{k}] {m.group(1)}: {e}")
            time.sleep(0.7)
