"""Assemble the revised manuscript and the response letter (PLOS ONE, PONE-D-26-39244).

1. fills {{TOKENS}} from the analysis outputs (no manual transcription of numbers)
2. builds Tables 1-3 from the result tables
3. numbers the references in order of first citation ([R:key,key] -> [n,m-p])
4. converts to .docx with pandoc, using the submitted manuscript as style reference
5. formats for PLOS ONE: double spacing, continuous line numbers, page numbers
Run:  python -I build_docs.py [R1|R2]   (default R2; from any directory)

Second revision (R2): the supporting items keep the article numbers of the first revision and the new items are
numbered S13 onwards, so the markdown sources use the final numbers directly (no renumbering); a check reports
items cited without caption or captioned without citation. References are written as literal numbered paragraphs
(not as a Word list), so that Word Compare does not renumber them in the tracked-changes copy.
Author-supplied values (Zenodo version DOI, CRediT, AI statement) are read from author_inputs_R2.json.
"""
import csv, json, os, re, subprocess, sys, shutil
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent                      # Revision_PLOSONE
TAB = ROOT / "output" / "tables"
BUILD = HERE / "build"; BUILD.mkdir(exist_ok=True)
PANDOC = r"C:\Program Files\Quarto\bin\tools\pandoc.exe"
REFDOC = ROOT.parent / "Versiones_y_figs_draft" / "3-7-26" / "Parras-Molto_et_al_2026_v3_MPM.docx"
sys.path.insert(0, str(HERE))
from refs import REFS
VERSION = (sys.argv[1] if len(sys.argv) > 1 else "R2").upper()

def rcsv(name):
    with open(TAB / name, encoding="utf-8") as f:
        return list(csv.DictReader(f))

def f2(x, d=2):
    return f"{float(x):.{d}f}"

def pct(x, d=1):
    return f"{100 * float(x):.{d}f}%"

def fdrf(x):
    x = float(x)
    return "< 0.001" if x < 0.0005 else f"{x:.3f}"

T = {}
# ---------------------------------------------------------------- simulation
sim = {r["method"]: r for r in rcsv("simulation_summary.csv")} if (TAB / "simulation_summary.csv").exists() else {}
if sim:
    T["SIM_REV_SENS"] = f2(sim["revised"]["sensitivity"])
    T["SIM_REV_FDR"] = fdrf(sim["revised"]["fdr_strict"])
    T["SIM_LEG_SENS"] = f2(sim["legacy_both"]["sensitivity"])
    T["SIM_LEG_FDR"] = fdrf(sim["legacy_both"]["fdr_strict"])
    T["SIM_BS_FDR"] = f2(sim["bscore_classic"]["fdr_strict"])
    T["SIM_SSMD_FDR"] = f2(sim["ssmd"]["fdr_strict"])
    simraw = json.load(open(BUILD / "sim_extra.json")) if (BUILD / "sim_extra.json").exists() else {}
    T["SIM_MOCK_P05"] = simraw.get("mock_p05", "n/a")
# ---------------------------------------------------------------- spike-in / Bayes extras (computed in R)
extra = json.load(open(BUILD / "extra_numbers.json", encoding="utf-8")) if (BUILD / "extra_numbers.json").exists() else {}
T.update({k: v for k, v in extra.items() if isinstance(v, str)})

# ---------------------------------------------------------------- tables
def md_table(header, rows, align=None, widths=None):
    n = len(header); align = align or ["l"] * n; widths = widths or [10] * n
    sep = "|" + "|".join((":" + "-" * (w * 3) if a == "l" else "-" * (w * 3) + ":") for a, w in zip(align, widths)) + "|"
    out = ["| " + " | ".join(header) + " |", sep]
    for r in rows:
        out.append("| " + " | ".join(str(c) for c in r) + " |")
    return "\n".join(out)

vr = rcsv("S_variance_components_raw.csv"); vn = rcsv("S_variance_components_normalized.csv")
def vget(rows, model, comp, key="pct"):
    for r in rows:
        if r["model"] == model and r["component"] == comp:
            return float(r[key])
    return float("nan")
m_ctrl = "Control wells, raw AUC, all 60 runs"
rows = [["Control wells, raw AUC (60 plate-runs)", f2(vget(vr, m_ctrl, "layout_f"), 1), f2(vget(vr, m_ctrl, "run_f"), 1), "-", f2(vget(vr, m_ctrl, "Residual"), 1)]]
for lab, mod in [("Inactive library wells, raw AUC", "raw"),
                 ("Inactive library wells, control-median normalization", "ctrl_median"),
                 ("Inactive library wells, normalization of the first analysis", "bscore10_ctrl"),
                 ("Inactive library wells, revised correction", "bscore12_wc")]:
    rows.append([lab] + [f2(vget(vn, mod, c), 1) for c in ["layout_f", "run_f", "unit_f", "Residual"]])
T["TABLE_VAR"] = md_table(["Data and normalization", "Layout (%)", "Plate-run (%)", "Library well (%)", "Residual (%)"], rows,
                          ["l", "r", "r", "r", "r"], [30, 10, 10, 10, 10]) + \
    "\n\nPercentages of variance from random-intercept models fitted by restricted maximum likelihood. Library wells: units within the 2nd-98th percentile in all plate-runs; the library-well component is reproducible variation of individual wells (positional and compound-specific). First analysis: B-score of the 8 × 10 library block divided by the control median. Full results in S" + ("6" if VERSION == "R2" else "3") + " Table."

calls = {r["method"]: r for r in rcsv("real_calls_by_method.csv")}
spk = rcsv("spikein_summary.csv") if (TAB / "spikein_summary.csv").exists() else []
spk_sens40 = extra.get("spk_sens2040", {})
spk_bg = extra.get("spk_bg", {})
bm = {r["method"]: r for r in rcsv("normalization_benchmark_partA.csv")}
lm = rcsv("legacy_mock_pvalues.csv")
lm_a = 100 * sum(float(r["p_anova"]) < 0.05 for r in lm) / len(lm)
lm_l = 100 * sum(float(r["p_lmm"]) < 0.05 for r in lm) / len(lm)
def bmp(k):
    v = bm.get(k, {}).get("mock_p05_pct", "NA")
    return "-" if v in ("", "NA") else f"{float(v):.1f}"
mockp = {"revised": bmp("bscore12_wc"), "revised_noWC": bmp("bscore12_plate"), "revised_noDelta": bmp("bscore12_wc"),
         "legacy_both": "-", "legacy_anova": f"{lm_a:.1f}", "legacy_lmm": f"{lm_l:.1f}", "preliminary": "-",
         "bscore_classic": "-", "robust_z": "-", "ssmd": "-",
         "ctrl_median_mt": bmp("ctrl_median"), "bscore_mt": "-", "robust_z_mt": bmp("rz_plate")}
labels = [("revised", "Revised: full-plate and well-position correction, moderated t, FDR < 0.05 and effect ≥ 20%"),
          ("revised_noWC", "Revised without well-position correction"),
          ("revised_noDelta", "Revised without effect-size threshold"),
          ("ctrl_median_mt", "Control-median normalization, same test and threshold"),
          ("bscore_mt", "B-score, same test and threshold"),
          ("robust_z_mt", "Plate robust z-score, same test and threshold"),
          ("legacy_both", "First analysis: ANOVA and mixed model both FDR < 0.05"),
          ("legacy_anova", "First analysis: per-layout ANOVA, FDR < 0.05"),
          ("legacy_lmm", "First analysis: per-compound mixed model, FDR < 0.05"),
          ("preliminary", "Single reference control well, ANOVA, P < 0.05"),
          ("bscore_classic", r"Classical B-score, mean \|B\| ≥ 3"),
          ("robust_z", r"Plate robust z-score, mean \|z\| ≥ 3"),
          ("ssmd", r"SSMD, \|SSMD\| ≥ 3")]
if VERSION != "R2":
    labels = [x for x in labels if not x[0].endswith("_mt")]
rows = []
for k, lab in labels:
    s_ = sim.get(k, {})
    mf = s_.get("sens_matched_fdr05", "") if s_ else ""
    rows.append([lab,
                 f2(s_["sensitivity"]) if s_ else "n/a", fdrf(s_["fdr_strict"]) if s_ else "n/a",
                 (f2(mf) if mf not in ("", "NA") else "n/a"),
                 spk_sens40.get(k, "n/a"), spk_bg.get(k, "n/a"),
                 mockp[k], calls[k]["calls"] if k in calls else "n/a"])
SI_SIM, SI_SPK = ("S8 Table", "S9 Table") if VERSION == "R2" else ("S5 Table", "S6 Table")
T["TABLE_METHODS"] = md_table(["Method", "Sim. sens.", "Sim. FDR", "Sim. sens. at FDR 5%", "Spike-in sens.",
                               "Spike-in false calls", "Mock P<0.05 (%)", "Screen calls"], rows,
                              ["l", "r", "r", "r", "r", "r", "r", "r"], [26, 8, 8, 8, 8, 9, 8, 7]) + \
    "\n\nSim. sens. and Sim. FDR: data-calibrated simulation, mean over 1,000 screens, at each method's own calling rule; sensitivity for true inhibitions of at least 20%; FDR, calls on wells without a planted effect divided by all calls. Sim. sens. at FDR 5%: sensitivity when, in each simulated screen, units are called in order of the method's score down to the largest number of calls with an empirical FDR of at most 5% (a cut-off that uses the known truth; it compares methods at equal FDR). Same test and threshold: the normalization followed by the moderated t-test, Benjamini-Hochberg FDR < 0.05 and an effect of at least 20% on its relative scale. Spike-in sens.: sensitivity for amplitude spikes that reduced the AUC by 20-40%; spike-in false calls: mean number of calls among un-spiked background units per iteration (120 iterations, 40 per effect type, 20 spiked units each). Mock: percentage of the DMSO mock compounds with nominal P < 0.05, for methods that produce P-values and test control positions (304 mock compounds on 60 plate-runs; for the first-analysis models, 272 on their 51 plate-runs). Screen calls: candidate hits in the real screen (60 plate-runs, 1,520 library units). Details in " + SI_SIM + " and " + SI_SPK + "."

CLASS = {
 "Thonzonium bromide": "Cationic surfactant", "Alexidine dihydrochloride": "Bisbiguanide antiseptic",
 "Cycloheximide": "Eukaryotic translation inhibitor", "Ciclopirox ethanolamine": "Hydroxypyridone antifungal",
 "Nitroxoline": "8-Hydroxyquinoline antibacterial", "Dequalinium dichloride": "Quaternary ammonium antiseptic",
 "Chlorquinaldol": "8-Hydroxyquinoline antiseptic", "Thimerosal": "Organomercurial preservative",
 "Oxiconazole Nitrate": "Imidazole antifungal", "Lanoconazole": "Imidazole antifungal",
 "Clioquinol": "8-Hydroxyquinoline antimicrobial", "Amiodarone hydrochloride": "Antiarrhythmic",
 "Merbromin": "Organomercurial antiseptic", "Amorolfine hydrochloride": "Morpholine antifungal",
 "Doxorubicin hydrochloride": "Anthracycline", "Butoconazole nitrate": "Imidazole antifungal",
 "Clomiphene citrate (Z,E)": "Oestrogen-receptor modulator", "Hexachlorophene": "Chlorinated bisphenol antiseptic",
 "Chicago sky blue 6B": "Azo dye", "Tolcapone": "Catechol-O-methyltransferase inhibitor",
 "Tiratricol, 3,3',5-triiodothyroacetic acid": "Thyroid-hormone analogue", "Ethacridine lactate": "Acridine antiseptic",
 "Flucytosine": "Pyrimidine-analogue antifungal", "Methotrexate": "Antifolate",
 "Zaltoprofen": "Non-steroidal anti-inflammatory", "1,8-Dihydroxyanthraquinone": "Anthraquinone laxative",
}
SHORT = {"Tiratricol, 3,3',5-triiodothyroacetic acid": "Tiratricol", "1,8-Dihydroxyanthraquinone": "Danthron (1,8-dihydroxyanthraquinone)",
         "Clomiphene citrate (Z,E)": "Clomiphene citrate", "Oxiconazole Nitrate": "Oxiconazole nitrate"}
KCL = {"growth arrest (no growth by 100 h)": "Arrest",
       "persistent partial inhibition (reduced yield at 100 h)": "Partial",
       "delayed or slower growth, full yield recovered by 100 h": "Delayed, recovered"}
hits = rcsv("main_table_hits.csv")
prev18 = {r["compound"] for r in rcsv("S11_core18.csv")} if (TAB / "S11_core18.csv").exists() else set()
rows = []
for h in hits:
    rel = [float(x) for x in h["rel_by_run"].split(";")]
    note = []
    if h.get("first_analysis_hit", h.get("submitted_core_hit")) == "TRUE": note.append("Previous hit")
    elif h["layout"] in ("1", "18"): note.append("Layout excluded previously")
    elif h["compound"] in ("Chicago sky blue 6B", "Tiratricol, 3,3',5-triiodothyroacetic acid"): note.append("Removed manually previously")
    else: note.append("Not called previously")
    if h["reference_set"]: note.append(h["reference_set"])
    if VERSION == "R2":
        fl = []
        if h.get("optical_flag") == "TRUE": fl.append("t = 0 absorbance")
        if h.get("flag_early") == "TRUE": fl.append("early excess")
        if h.get("flag_decline") == "TRUE": fl.append("post-peak decline")
        if fl: note.append("Artefact flag: " + ", ".join(fl))
        if h.get("position_dependent") == "TRUE": note.append("Not called without positional correction")
    else:
        if h["optical_flag"] == "TRUE": note.append("t = 0 absorbance flag; signal declines after 50 h")
        if h["compound"] == "Zaltoprofen": note.append("edge well; call depends on the positional correction")
    pb = h.get("p_inhib20", "")
    rows.append([h["no"], SHORT.get(h["compound"], h["compound"]), CLASS.get(h["compound"], ""),
                 f"{h['layout']} ({h['position'][2:]})",
                 f"{float(h['mean_rel']):.2f} ({min(rel):.2f}-{max(rel):.2f})",
                 f"{float(h['fdr']):.1e}".replace("e-0", "e-"), (f"{float(pb):.2f}" if pb not in ("", "NA") else "n/a"),
                 KCL.get(h["kinetic_class"], h["kinetic_class"]), "; ".join(note)])
T["TABLE_HITS"] = md_table(["No.", "Compound", "Class", "Layout (well)", "AUC~rel~ mean (range)", "FDR",
                            "P(≥20%)", "Kinetics (0-100 h)", "Notes"], rows,
                           ["r", "l", "l", "l", "r", "r", "r", "l", "l"], [5, 14, 13, 9, 10, 7, 6, 9, 11]) + \
    "\n\nAUC~rel~: revised relative AUC over 0-60 h (1 = no effect); range over plate-runs. FDR: Benjamini-Hochberg over 1,520 library units. P(≥20%): posterior probability of an inhibition of at least 20% in the full-library Bayesian model. Kinetics: growth arrest, persistent partial inhibition, or delayed growth with full yield by 100 h. R1, R2: pharmacological reference sets of antifungal agents and antiseptics. Previous hit: one of the 18 hits of our first analysis. " + \
    ("Artefact flags (S12 Fig, S16 Table): t = 0 absorbance more than 0.05 above the controls; early excess, signal above the plate median during the first 10 h; post-peak decline, fall of the signal after its maximum. Not called without positional correction: not called after normalization to the plate median of library wells. Full results in S10 Table." if VERSION == "R2" else "Full results in S9 Table.")

# duplicated compounds (R2, Table 4)
if (TAB / "r2_F_duplicate_pairs.csv").exists():
    rows = []
    for r in sorted(rcsv("r2_F_duplicate_pairs.csv"), key=lambda r: min(float(r["mean_rel_1"]), float(r["mean_rel_2"]))):
        def cp(i):
            return (f"{r['layout_' + i]} ({r['position_' + i][2:]})", f"{float(r['mean_rel_' + i]):.2f} ({r['rel_by_run_' + i].replace('; ', ', ')})",
                    fdrf(r["fdr_" + i]) if float(r["fdr_" + i]) >= 0.001 else "< 0.001", "Yes" if r["call_" + i] == "TRUE" else "No")
        a, b = cp("1"), cp("2")
        rows.append([SHORT.get(r["compound"], r["compound"]), *a, *b, f"{float(r['abs_difference']):.3f}"])
    T["TABLE_DUP"] = md_table(["Compound", "Layout (well)", "AUC~rel~ mean (per run)", "FDR", "Called",
                               "Layout (well)", "AUC~rel~ mean (per run)", "FDR", "Called", "Difference"], rows,
                              ["l", "l", "l", "r", "l", "l", "l", "r", "l", "r"], [12, 6, 12, 6, 4, 6, 12, 6, 4, 6]) + \
        "\n\nThe eight compounds present on two layouts; the two copies always occupy different wells. AUC~rel~: revised relative AUC over 0-60 h, mean and value in each plate-run. Difference: absolute difference between the mean AUC~rel~ of the two copies. Same-drug pairs (enantiomers, salts, synonyms) in S14 Table."

# corrections log (appendix of the response letter; not a supporting table)
if (TAB / "corrections_log.csv").exists():
    rows = [[r["item"], r["finding"].replace("|", "/"), r["action"].replace("|", "/")] for r in rcsv("corrections_log.csv")]
    T["TABLE_AUDIT"] = md_table(["Item", "Finding", "Correction"], rows, ["l", "l", "l"], [10, 40, 24])

# ---------------------------------------------------------------- reference numbering
def number_refs(text):
    order = []
    def collect(m):
        for k in m.group(1).split(","):
            k = k.strip()
            if k not in REFS:
                raise KeyError(f"unknown reference key {k}")
            if k not in order:
                order.append(k)
        return m.group(0)
    re.sub(r"\[R:([^\]]+)\]", collect, text)
    num = {k: i + 1 for i, k in enumerate(order)}
    def fmt(m):
        ns = sorted({num[k.strip()] for k in m.group(1).split(",")})
        parts, i = [], 0
        while i < len(ns):
            j = i
            while j + 1 < len(ns) and ns[j + 1] == ns[j] + 1:
                j += 1
            parts.append(f"{ns[i]}" if i == j else (f"{ns[i]},{ns[j]}" if j == i + 1 else f"{ns[i]}-{ns[j]}"))
            i = j + 1
        return "[" + ",".join(parts) + "]"
    text = re.sub(r"\[R:([^\]]+)\]", fmt, text)
    # "n\. text" is a literal paragraph in pandoc markdown (not an ordered list); blank lines separate paragraphs
    reflist = "\n\n".join(f"{i + 1}\\. {REFS[k]}" for i, k in enumerate(order))
    return text, reflist, order

def fill(text, extra_tokens=None):
    toks = dict(T); toks.update(extra_tokens or {})
    def rep(m):
        k = m.group(1)
        return toks.get(k, "{{" + k + "}}")
    return re.sub(r"\{\{([A-Z0-9_]+)\}\}", rep, text)

def run_pandoc(md, out):
    subprocess.run([PANDOC, str(md), "-o", str(out), "--reference-doc", str(REFDOC), "-f", "markdown+superscript+subscript+pipe_tables"],
                   check=True)

def format_docx(path, line_numbers=True, spacing=2.0):
    import docx
    from docx.shared import Pt
    from docx.oxml.ns import qn
    from docx.oxml import OxmlElement
    d = docx.Document(str(path))
    for st in d.styles:
        try:
            pf = st.paragraph_format
        except Exception:
            continue
        if st.type == 1:  # paragraph styles
            if st.name in ("Table", "Compact") or st.name.startswith("Table"):
                pf.line_spacing = 1.0
            else:
                pf.line_spacing = spacing
    try:
        tst = d.styles["Title"]; tst.font.size = Pt(16); tst.font.bold = True
        tst.paragraph_format.alignment = 0; tst.paragraph_format.line_spacing = 1.5
    except KeyError:
        pass
    for t in d.tables:
        for row in t.rows:
            for cell in row.cells:
                for p in cell.paragraphs:
                    p.paragraph_format.line_spacing = 1.0
                    p.paragraph_format.space_after = Pt(0)
                    for r in p.runs:
                        r.font.size = Pt(9)
    for s in d.sections:
        sp = s._sectPr
        for e in sp.findall(qn("w:lnNumType")):
            sp.remove(e)
        if line_numbers:
            ln = OxmlElement("w:lnNumType"); ln.set(qn("w:countBy"), "1"); ln.set(qn("w:restart"), "continuous")
            # schema order: lnNumType must precede pgNumType/cols/... ; insert after pgMar if present
            pgmar = sp.find(qn("w:pgMar"))
            if pgmar is not None:
                pgmar.addnext(ln)
            else:
                sp.insert(0, ln)
        ft = s.footer; ft.is_linked_to_previous = False
        p = ft.paragraphs[0] if ft.paragraphs else ft.add_paragraph()
        for r in list(p.runs):
            r._r.getparent().remove(r._r)
        p.alignment = 1
        run = p.add_run()
        for tag, txt in (("begin", None), (None, " PAGE "), ("end", None)):
            if tag:
                fc = OxmlElement("w:fldChar"); fc.set(qn("w:fldCharType"), tag); run._r.append(fc)
            else:
                it = OxmlElement("w:instrText"); it.set(qn("xml:space"), "preserve"); it.text = txt; run._r.append(it)
    d.save(str(path))

SI_RE = re.compile(r"\bS(\d+) (Fig|Table)\b")

def si_mapping(text):
    """Number supporting items in order of first citation in the body of the manuscript."""
    body, _, captions = text.partition("# Supporting information")
    mp = {"Fig": {}, "Table": {}}
    for m in SI_RE.finditer(body):
        kind, old = m.group(2), int(m.group(1))
        if old not in mp[kind]:
            mp[kind][old] = len(mp[kind]) + 1
    for m in SI_RE.finditer(captions):           # items never cited in the body go last (and are reported)
        kind, old = m.group(2), int(m.group(1))
        if old not in mp[kind]:
            print(f"WARNING S{old} {kind} is not cited in the body")
            mp[kind][old] = len(mp[kind]) + 1
    return mp

def apply_si_mapping(text, mp):
    return SI_RE.sub(lambda m: f"S{mp[m.group(2)].get(int(m.group(1)), int(m.group(1)))} {m.group(2)}", text)

def reorder_si_captions(text):
    head, sep, caps = text.partition("# Supporting information")
    blocks = [b for b in caps.strip().split("\n\n") if b.strip()]
    def key(b):
        m = re.match(r"\*\*S(\d+) (Fig|Table)\.", b)
        return (0 if m and m.group(2) == "Fig" else 1, int(m.group(1)) if m else 999)
    return head + sep + "\n\n" + "\n\n".join(sorted(blocks, key=key)) + "\n"

SI_ANY = re.compile(r"\bS(\d+) (Fig|Table|Dataset|File)\b")

def check_si(text):
    """R2: report supporting items cited without caption, captioned without citation, and gaps in the numbering."""
    body, _, captions = text.partition("# Supporting information")
    cited = {(m.group(2), int(m.group(1))) for m in SI_ANY.finditer(body)}
    capd = {(m.group(2), int(m.group(1))) for m in re.finditer(r"\*\*S(\d+) (Fig|Table|Dataset|File)\.", captions)}
    for k in sorted(cited - capd): print("WARNING cited without caption:", k)
    for k in sorted(capd - cited): print("WARNING caption without citation:", k)
    for kind in ("Fig", "Table", "Dataset", "File"):
        nums = sorted(n for k, n in capd if k == kind)
        if nums and nums != list(range(1, len(nums) + 1)): print("WARNING numbering gap:", kind, nums)
    json.dump(sorted([list(k) for k in capd]), open(BUILD / "si_items_R2.json", "w"))

# R2: status of every supporting item relative to the first revision (article numbers)
SI_STATUS = {("Fig", 1): "revised: labels", ("Fig", 3): "revised: labels", ("Fig", 4): "revised: labels",
             ("Fig", 5): "revised: hybrid methods, matched FDR", ("Fig", 6): "revised: hybrid methods",
             ("Fig", 7): "revised: labels", ("Fig", 12): "revised: curve-shape flags added; previously \"Optical interference\"",
             ("Table", 1): "revised: artefact flags, leave-one-out, DMSO-reference and 0-100-hour results added",
             ("Table", 2): "revised: column names", ("Table", 4): "revised: column names",
             ("Table", 8): "revised: hybrid methods, matched FDR, 14 scenarios", ("Table", 9): "revised: hybrid methods",
             ("Table", 10): "revised: artefact flags, 0-100-hour results"}
SI_NEW = {("Fig", n) for n in range(13, 18)} | {("Table", n) for n in range(13, 17)} | {("Dataset", 1), ("File", 1)}

def si_list(text):
    caps = text.partition("# Supporting information")[2]
    out = []
    for m in re.finditer(r"\*\*S(\d+) (Fig|Table|Dataset|File)\. (.+?)\*\*(?=\s|$)", caps):
        k = (m.group(2), int(m.group(1)))
        st = "new" if k in SI_NEW else SI_STATUS.get(k, "unchanged")
        out.append(f"- S{m.group(1)} {m.group(2)}. {m.group(3).strip()} ({st})")
    return "\n".join(out)

def deposit_nfiles():
    d = ROOT / "deposit"
    return str(sum(1 for f in d.rglob("*") if f.is_file())) if d.exists() else "{{DEP_NFILES}}"

def build(src_md, out_docx, line_numbers=True, with_refs=True):
    text = Path(src_md).read_text(encoding="utf-8")
    text = fill(text)
    mp_file = BUILD / "si_mapping.json"
    if VERSION == "R2":
        if with_refs:
            check_si(text)
        mp_file = None
    if mp_file is None:
        pass
    elif with_refs:                                  # the manuscript defines the supporting-item numbering
        mp = si_mapping(text)
        json.dump({k: {str(o): n for o, n in v.items()} for k, v in mp.items()}, open(mp_file, "w"), indent=1)
        text = reorder_si_captions(apply_si_mapping(text, mp))
    elif mp_file.exists():
        raw = json.load(open(mp_file))
        text = apply_si_mapping(text, {k: {int(o): n for o, n in v.items()} for k, v in raw.items()})
    if with_refs:
        text, reflist, order = number_refs(text)
        T["N_REFS"] = str(len(order))
        text = text.replace("{{REFERENCES}}", reflist)
        text = fill(text)
    left = re.findall(r"\{\{[A-Z0-9_]+\}\}", text)
    if left:
        print("WARNING unresolved tokens in", src_md.name, sorted(set(left)))
    md = BUILD / (Path(out_docx).stem + ".md")
    md.write_text(text, encoding="utf-8")
    run_pandoc(md, out_docx)
    format_docx(out_docx, line_numbers=line_numbers, spacing=2.0 if line_numbers else 1.15)
    words = len(re.split(r"\n# Introduction", re.split(r"# Abstract\n", text)[1])[0].split()) if "# Abstract" in text else None
    print(f"built {out_docx}  (abstract words: {words})")
    return text

if __name__ == "__main__":
    if VERSION == "R2":
        ai = json.load(open(HERE / "author_inputs_R2.json", encoding="utf-8"))
        for k, v in ai.items():
            if not k.startswith("_"):
                T[k] = v
        if "XXXX" in T.get("ZENODO_VERSION_DOI", "XXXX"):
            print("WARNING Zenodo version DOI not set in author_inputs_R2.json")
        mtext = build(HERE / "manuscript_R2.md", BUILD / "Manuscript.docx")
        T["SI_LIST"] = si_list(mtext)
        T["DEP_NFILES"] = deposit_nfiles()
        for src, out in (("response_R2.md", "Response_to_Reviewers.docx"), ("cover_letter_R2.md", "Cover_letter.docx")):
            if (HERE / src).exists():                # letters are not part of the public deposit
                build(HERE / src, BUILD / out, line_numbers=False, with_refs=False)
    else:
        build(HERE / "manuscript_R1.md", BUILD / "Manuscript.docx")
        build(HERE / "response_R1.md", BUILD / "Response_to_Reviewers.docx", line_numbers=False, with_refs=False)
        build(HERE / "cover_letter_R1.md", BUILD / "Cover_letter.docx", line_numbers=False, with_refs=False)
