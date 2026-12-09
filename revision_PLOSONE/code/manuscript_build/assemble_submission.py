"""Copy the final files of the second revision (R2) into Versiones_y_figs_draft/8-12-26_PLOSONE_R2/.

Article numbers of the supporting items are fixed since the first revision. The R scripts still write
S1-S12 Fig/Table with their internal numbers; the mapping internal -> article is the one of the first
revision (SI_MAP below). Items added in R2 (S13-S17 Fig, S13-S16 Table) have internal = article numbers.
Also writes S1 Dataset (raw OD600 + plate map) and S1 File (code), and the Zenodo deposit archive with the
supporting tables under their article numbers.
"""
import json, re, shutil, zipfile, io
from pathlib import Path
import openpyxl

HERE = Path(__file__).resolve().parent
REV = HERE.parent
DEST = REV.parent / "Versiones_y_figs_draft" / "8-12-26_PLOSONE_R2"
ZEN = REV.parent / "Versiones_y_figs_draft" / "8-12-26_PLOSONE_R2_Zenodo"
B = HERE / "build"
FIG = REV / "output" / "figs"
SI = REV / "output" / "si_tables"
DEP = REV / "deposit"
AI = json.load(open(HERE / "author_inputs_R2.json", encoding="utf-8"))

SI_MAP = {"Fig": {4: 1, 2: 2, 3: 3, 1: 4, 5: 5, 6: 6, 12: 7, 9: 8, 8: 9, 7: 10, 10: 11, 11: 12},
          "Table": {8: 1, 11: 2, 10: 3, 1: 4, 2: 5, 3: 6, 4: 7, 5: 8, 6: 9, 9: 10, 12: 11, 7: 12}}
SI_MAP["Fig"].update({n: n for n in range(13, 18)})
SI_MAP["Table"].update({n: n for n in range(13, 17)})

def fill(t):
    for k in ("ZENODO_VERSION", "ZENODO_VERSION_DOI"):
        t = t.replace("{{" + k + "}}", AI[k])
    return t

def fix_author(path, old="Marcos Parras-Molto", new="Marcos Parras-Moltó"):
    """Word COM was given an ASCII author name; restore the accent in every revision mark."""
    tmp = path.with_suffix(".tmp.docx")
    with zipfile.ZipFile(path) as zin, zipfile.ZipFile(tmp, "w", zipfile.ZIP_DEFLATED) as zout:
        for item in zin.infolist():
            data = zin.read(item.filename)
            if item.filename.endswith(".xml"):
                data = data.decode("utf-8").replace(f'w:author="{old}"', f'w:author="{new}"').encode("utf-8")
            zout.writestr(item, data)
    tmp.replace(path)

def xlsx_renumbered(src, new_no):
    """Bytes of an S-table workbook whose 'S<internal>_Table' sheet is renamed to the article number."""
    wb = openpyxl.load_workbook(src)
    for ws in wb.worksheets:
        if re.fullmatch(r"S\d+_Table", ws.title):
            ws.title = f"S{new_no}_Table"
    bio = io.BytesIO(); wb.save(bio); return bio.getvalue()

def zip_dir(zp, root_name, parts):
    """parts: list of (path in deposit, name in archive)."""
    with zipfile.ZipFile(zp, "w", zipfile.ZIP_DEFLATED) as z:
        for src, arc in parts:
            src = DEP / src
            files = [src] if src.is_file() else sorted(p for p in src.rglob("*") if p.is_file())
            for p in files:
                rel = p.name if src.is_file() else p.relative_to(src)
                z.write(p, str(Path(root_name) / arc / rel))

if __name__ == "__main__":
    tc = B / "Revised_Manuscript_with_Track_Changes.docx"
    fix_author(tc)
    if DEST.exists():
        shutil.rmtree(DEST)
    (DEST / "_para_el_formulario").mkdir(parents=True)
    doc = DEST / "_documentacion"
    for sub in ("scripts/analysis_R", "scripts/manuscript_build", "figuras_pdf", "markdown"):
        (doc / sub).mkdir(parents=True)
    for f in ("Manuscript.docx", "Revised_Manuscript_with_Track_Changes.docx", "Response_to_Reviewers.docx", "Cover_letter.docx"):
        shutil.copy2(B / f, DEST / f)
    for i in range(1, 7):
        shutil.copy2(FIG / f"Fig{i}.tif", DEST / f"Fig{i}.tif")
        shutil.copy2(FIG / f"Fig{i}.pdf", doc / "figuras_pdf" / f"Fig{i}.pdf")
    for old, new in SI_MAP["Fig"].items():
        shutil.copy2(FIG / f"S{old}_Fig.tif", DEST / f"S{new}_Fig.tif")
        shutil.copy2(FIG / f"S{old}_Fig.pdf", doc / "figuras_pdf" / f"S{new}_Fig.pdf")
    for old, new in SI_MAP["Table"].items():
        (DEST / f"S{new}_Table.xlsx").write_bytes(xlsx_renumbered(SI / f"S{old}_Table.xlsx", new))
    # S1 Dataset and S1 File (copies of the deposited data and code, so that the article is self-contained)
    zip_dir(DEST / "S1_Dataset.zip", "S1_Dataset", [("raw_OD600", "raw_OD600"), ("design", "design")])
    with zipfile.ZipFile(DEST / "S1_Dataset.zip", "a", zipfile.ZIP_DEFLATED) as z:
        z.writestr("S1_Dataset/README.txt", (
            "S1 Dataset. Raw OD600 recordings and plate map of the screen.\n"
            "raw_OD600/: one CSV per plate-run (60 plate-runs; column 'hours' followed by 96 well columns in reading order A1, A2, ..., H12);\n"
            "duplicate_file/ holds the 180-degree-rotated copy of plate 1 run 1, which is not analysed; filename_mapping.csv gives the laboratory\n"
            "file of origin and the use of each file in the first and revised analyses.\n"
            "design/plate_map.csv: layout, well, row, column, Prestwick position code and compound of every well (controls: 0.1% DMSO).\n"
            f"Identical to the corresponding folders of Zenodo version {AI['ZENODO_VERSION']} (https://doi.org/{AI['ZENODO_VERSION_DOI']}).\n"))
    zip_dir(DEST / "S1_File.zip", "S1_File", [("code", "code"), ("README.md", "")])
    for f in (HERE / "para_el_formulario").iterdir():
        (DEST / "_para_el_formulario" / f.name).write_text(fill(f.read_text(encoding="utf-8")), encoding="utf-8")
    (DEST / "LEEME.md").write_text(fill((HERE / "LEEME_envio.md").read_text(encoding="utf-8")), encoding="utf-8")
    (doc / "Email_para_Fani.md").write_text(fill((HERE / "Email_para_Fani.md").read_text(encoding="utf-8")), encoding="utf-8")
    shutil.copy2(REV / "output" / "key_numbers.txt", doc / "key_numbers.txt")
    (doc / "si_numbering_internal_to_article.json").write_text(json.dumps(SI_MAP, indent=1), encoding="utf-8")
    for f in (REV / "R").iterdir():
        if f.is_file():
            shutil.copy2(f, doc / "scripts" / "analysis_R" / f.name)
    for f in ("build_docs.py", "refs.py", "assemble_submission.py", "author_inputs_R2.json", "wordcompare.ps1"):
        shutil.copy2(HERE / f, doc / "scripts" / "manuscript_build" / f)
    for f in ("manuscript_R2.md", "response_R2.md", "cover_letter_R2.md"):
        shutil.copy2(HERE / f, doc / "markdown" / f)
    # Zenodo deposit archive (supporting tables renamed to the article numbers)
    ZEN.mkdir(parents=True, exist_ok=True)
    zp = ZEN / "deposit_PLOSONE_R2.zip"
    root = Path(f"prestwick-yeast-screen_v{AI['ZENODO_VERSION']}")
    import hashlib
    man = []
    with zipfile.ZipFile(zp, "w", zipfile.ZIP_DEFLATED) as z:
        for p in sorted(DEP.rglob("*")):
            if not p.is_file() or p.name == "MANIFEST.md5":   # the manifest is rewritten for the renamed tables
                continue
            rel = p.relative_to(DEP)
            m = re.fullmatch(r"S(\d+)_Table\.xlsx", p.name)
            if rel.parts[0] == "results" and m:
                new = SI_MAP["Table"][int(m.group(1))]
                rel = Path("results") / f"S{new}_Table.xlsx"
                data = xlsx_renumbered(p, new)
            else:
                data = p.read_bytes()
            z.writestr(str(root / rel), data)
            man.append(f"{hashlib.md5(data).hexdigest()}  {rel.as_posix()}")
        z.writestr(str(root / "MANIFEST.md5"), "\n".join(man) + "\n")
    # GitHub: the same content, to be added to the repository as revision_PLOSONE/ (see LEEME)
    GH = REV.parent / "Versiones_y_figs_draft" / "8-12-26_PLOSONE_R2_GitHub"
    if GH.exists():
        shutil.rmtree(GH)
    with zipfile.ZipFile(zp) as z:
        for info in z.infolist():
            out = GH / "revision_PLOSONE" / Path(info.filename).relative_to(root)
            out.parent.mkdir(parents=True, exist_ok=True)
            out.write_bytes(z.read(info.filename))
    (GH / "README_section_to_add.md").write_text(fill((HERE / "github_README_section.md").read_text(encoding="utf-8")), encoding="utf-8")
    shutil.copy2(HERE / "descripcion_Zenodo_R2.txt", ZEN / "descripcion_Zenodo.txt")
    # ZIP for the co-author: what to read first, and the complete upload folder
    fz = REV.parent / "Versiones_y_figs_draft" / "8-12-26_PLOSONE_R2_para_Fani.zip"
    with zipfile.ZipFile(fz, "w", zipfile.ZIP_DEFLATED) as z:
        for f, arc in (("Response_to_Reviewers.docx", "1_LEER_Response_to_Reviewers.docx"),
                       ("Revised_Manuscript_with_Track_Changes.docx", "2_LEER_Manuscript_con_cambios_frente_a_R1.docx"),
                       ("Cover_letter.docx", "3_LEER_Cover_letter.docx"), ("LEEME.md", "LEEME.md")):
            z.write(DEST / f, arc)
        for p in sorted(DEST.rglob("*")):
            if p.is_file() and "_documentacion" not in p.parts:
                z.write(p, str(Path("Para_subir_a_Editorial_Manager") / p.relative_to(DEST)))
    print(f"ZIP for Fani: {fz}")
    n = sum(1 for _ in DEST.iterdir() if _.is_file())
    print(f"submission folder: {DEST}  ({n} files at top level)")
    print(f"Zenodo archive: {zp}  ({len(man) + 1} files)")
