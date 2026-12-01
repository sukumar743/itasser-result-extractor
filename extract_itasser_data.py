#!/usr/bin/env python3
"""
Extract data from saved I-TASSER server result pages into an Excel workbook.

Reads .html/.htm result pages and writes one sheet per section:

  Summary            one row per job (sequence, length, model 1 C-score/TM-score/RMSD)
  Models             C-score of models 1-5 (estimated TM-score and RMSD for model 1)
  Templates          top threading templates (Iden1, Iden2, Cov, Norm. Z-score, program)
  Structural_analogs top PDB structural analogs (TM-score, RMSD, IDEN, Cov)
  Ligand_binding     COACH ligand-binding site predictions
  EC_prediction      COFACTOR enzyme commission predictions
  GO_templates       homologous GO templates and their GO terms
  GO_consensus       consensus GO terms (MF / BP / CC) with GO-Score
  Sec_structure      per-residue secondary structure and solvent accessibility

Values missing from the page are left blank. Tables are reported as found, even
if shorter than the page header says (e.g. "Top 10" with 7 rows). C-score,
TM-score and RMSD are I-TASSER estimates, not experimental validation.
"""
from __future__ import annotations

import argparse
import re
from pathlib import Path

import pandas as pd
from bs4 import BeautifulSoup

FLOAT = re.compile(r"^-?\d+\.\d+$")
INT = re.compile(r"^\d+$")
PDB = re.compile(r"^(?=.*[A-Za-z])[0-9][A-Za-z0-9]{3}[A-Za-z0-9]{1,2}$")
EC = re.compile(r"^\d+\.(?:\d+|-)\.(?:\d+|-|n\d+)\.(?:\d+|-|n\d+)$")
GO = re.compile(r"^GO:\d{7}$")
RESIDUES = re.compile(r"^\d+(?:,\d+)*$")


# helpers
def read_text(path: Path) -> str:
    for enc in ("utf-8", "utf-8-sig", "latin-1"):
        try:
            return path.read_text(encoding=enc)
        except UnicodeDecodeError:
            continue
    return path.read_text(encoding="utf-8", errors="replace")


def num(x):
    """Return int or float if x is numeric, otherwise an empty string."""
    try:
        f = float(x)
        return int(f) if INT.match(str(x)) else f
    except (TypeError, ValueError):
        return ""


def find(lines, marker, start=0, exact=False):
    for i in range(start, len(lines)):
        if (lines[i] == marker) if exact else lines[i].startswith(marker):
            return i
    return -1


def segment(lines, start_marker, end_marker, exact_start=False):
    s = find(lines, start_marker, exact=exact_start)
    if s < 0:
        return []
    e = find(lines, end_marker, s + 1)
    return lines[s + 1: e if e > 0 else len(lines)]


def is_floats(seg, i, n):
    return i + n <= len(seg) and all(FLOAT.match(seg[i + k]) for k in range(n))


# section parsers
def parse_job_and_sequence(lines, text, fallback):
    m = re.search(r"job id\s+(\S+)", text)
    job = m.group(1) if m else fallback
    s = find(lines, ">")
    e = find(lines, "Predicted Secondary Structure", s + 1) if s >= 0 else -1
    seq = ""
    if s >= 0 and e > s:
        seq = re.sub(r"[^A-Z]", "", "".join(lines[s + 1:e]).upper())
    return job, seq


def parse_sec_structure(lines, seq):
    """Per-residue secondary structure, confidence and solvent accessibility.
    Returns nothing unless all strings match the sequence length."""
    ss = conf = sa = ""
    i = find(lines, "Predicted Secondary Structure")
    if i >= 0:
        p = find(lines, "Prediction", i)
        c = find(lines, "Conf.Score", p)
        if p >= 0 and c > p:
            ss = "".join(lines[p + 1:c])
            conf = lines[c + 1] if c + 1 < len(lines) else ""
    j = find(lines, "Predicted Solvent Accessibility")
    if j >= 0:
        p = find(lines, "Prediction", j)
        if p >= 0 and p + 1 < len(lines):
            sa = lines[p + 1]
    rows = []
    if seq and len(ss) == len(conf) == len(sa) == len(seq):
        for k, aa in enumerate(seq):
            rows.append({"Residue_no": k + 1, "Residue": aa, "Pred_SS": ss[k],
                         "SS_conf_0-9": int(conf[k]), "Solvent_access_0-9": int(sa[k])})
    return rows


def parse_models(lines):
    """C-score of models 1-5. The page gives estimated TM-score/RMSD for model 1 only."""
    s = find(lines, "Top 5 final models")
    e = find(lines, "Proteins structurally close", s + 1)
    if s < 0:
        return []
    blocks = {}
    cur = None
    for ln in lines[s:e if e > 0 else len(lines)]:
        m = re.match(r"Download Model\s*(\d)", ln)
        if m:
            cur = int(m.group(1))
            blocks[cur] = []
        elif cur is not None:
            blocks[cur].append(ln)
    out = []
    for n in sorted(blocks):
        t = " ".join(blocks[n])
        c = re.search(r"C-score\s*=\s*(-?\d+(?:\.\d+)?)", t)
        tm = re.search(r"Estimated TM-score\s*=\s*([\d.]+)\s*±\s*([\d.]+)", t)
        rm = re.search(r"Estimated RMSD\s*=\s*([\d.]+)\s*±\s*([\d.]+)", t)
        out.append({
            "Model": n,
            "C-score": num(c.group(1)) if c else "",
            "Est_TM-score": num(tm.group(1)) if tm else "",
            "Est_TM-score_±": num(tm.group(2)) if tm else "",
            "Est_RMSD_A": num(rm.group(1)) if rm else "",
            "Est_RMSD_±_A": num(rm.group(2)) if rm else "",
        })
    return out


def parse_rank_pdb_rows(seg, tail="Download"):
    """Rows of the form: rank, PDB hit, 4 floats, 'Download' (templates and analogs)."""
    rows = []
    for i in range(len(seg) - 6):
        if INT.match(seg[i]) and PDB.match(seg[i + 1]) and is_floats(seg, i + 2, 4) \
                and seg[i + 6] == tail:
            rows.append((int(seg[i]), seg[i + 1], *[float(seg[i + 2 + k]) for k in range(4)]))
    return rows


def parse_templates(lines):
    seg = segment(lines, "Top 10 threading templates", "(a)")
    prog = {}
    for ln in lines:                       # footnote (h) maps program numbers to names, e.g. "1: Neff-PPAS  2: HHSEARCH"
        if re.match(r"^1:\s*\S+", ln):
            prog = {int(a): b for a, b in re.findall(r"(\d+):\s*(\S+)", ln)}
            break
    return [{"Rank": r, "PDB_hit": p, "Iden1": a, "Iden2": b, "Cov": c, "Norm_Z-score": z,
             "Threading_program": prog.get(r, "")}
            for r, p, a, b, c, z in parse_rank_pdb_rows(seg)]


def parse_analogs(lines):
    seg = segment(lines, "Top 10 Identified", "(a)")
    return [{"Rank": r, "PDB_hit": p, "TM-score": a, "RMSD_A": b, "IDEN": c, "Cov": d}
            for r, p, a, b, c, d in parse_rank_pdb_rows(seg)]


def parse_ligands(lines):
    s = find(lines, "Ligand Binding Site Residues", exact=True)
    e = find(lines, "(a)", s + 1)
    seg = lines[s + 1: e if e > 0 else len(lines)] if s >= 0 else []
    rows = []
    for i in range(len(seg) - 4):
        if INT.match(seg[i]) and FLOAT.match(seg[i + 1]) and INT.match(seg[i + 2]) \
                and PDB.match(seg[i + 3]):
            res = ""
            for t in seg[i + 5:i + 12]:       # skip Rep, Mult and N/A tokens
                if RESIDUES.match(t):
                    res = t
                    break
                if t == "Download":
                    break
            rows.append({"Rank": int(seg[i]), "C-score": float(seg[i + 1]),
                         "Cluster_size": int(seg[i + 2]), "PDB_hit": seg[i + 3],
                         "Ligand": seg[i + 4], "Binding_site_residues": res})
    return rows


def parse_ec(lines):
    s = find(lines, "Active Site Residues", exact=True)
    e = find(lines, "Click on the radio", s + 1)
    seg = lines[s + 1: e if e > 0 else len(lines)] if s >= 0 else []

    def row_start(j):
        return j + 2 < len(seg) and INT.match(seg[j]) and FLOAT.match(seg[j + 1]) \
            and PDB.match(seg[j + 2])

    rows = []
    for i in range(len(seg)):
        if row_start(i) and is_floats(seg, i + 3, 4) and i + 7 < len(seg) \
                and EC.match(seg[i + 7]):
            site = seg[i + 8] if i + 8 < len(seg) and not row_start(i + 8) else ""
            rows.append({"Rank": int(seg[i]), "Cscore_EC": float(seg[i + 1]),
                         "PDB_hit": seg[i + 2], "TM-score": float(seg[i + 3]),
                         "RMSD_A": float(seg[i + 4]), "IDEN": float(seg[i + 5]),
                         "Cov": float(seg[i + 6]), "EC_number": seg[i + 7],
                         "Active_site_residues": "" if site == "NA" else site})
    return rows


def parse_go_templates(lines):
    s = find(lines, "Associated GO Terms", exact=True)
    e = find(lines, "Consensus prediction of GO", s + 1)
    seg = lines[s + 1: e if e > 0 else len(lines)] if s >= 0 else []
    starts = [i for i in range(len(seg) - 6)
              if INT.match(seg[i]) and is_floats(seg, i + 1, 5) and PDB.match(seg[i + 6])]
    rows = []
    for k, i in enumerate(starts):
        end = starts[k + 1] if k + 1 < len(starts) else len(seg)
        terms = [t for t in seg[i + 7:end] if GO.match(t)]
        rows.append({"Rank": int(seg[i]), "Cscore_GO": float(seg[i + 1]),
                     "TM-score": float(seg[i + 2]), "RMSD_A": float(seg[i + 3]),
                     "IDEN": float(seg[i + 4]), "Cov": float(seg[i + 5]),
                     "PDB_hit": seg[i + 6], "GO_terms": "; ".join(terms)})
    return rows


def parse_go_consensus(lines):
    s = find(lines, "Consensus prediction of GO")
    e = find(lines, "(a)", s + 1)
    seg = lines[s + 1: e if e > 0 else len(lines)] if s >= 0 else []
    aspects = {"Molecular Function", "Biological Process", "Cellular Component"}
    data, cur, mode = {}, None, None
    for t in seg:
        if t in aspects:
            cur, mode = t, "terms"
            data[cur] = {"terms": [], "scores": []}
        elif t == "GO-Score":
            mode = "scores"
        elif cur and mode == "terms" and GO.match(t):
            data[cur]["terms"].append(t)
        elif cur and mode == "scores" and FLOAT.match(t):
            data[cur]["scores"].append(float(t))
    rows = []
    for asp, d in data.items():
        ok = len(d["terms"]) == len(d["scores"])      # only pair terms and scores when the counts match
        for k, term in enumerate(d["terms"]):
            rows.append({"Aspect": asp, "GO_term": term,
                         "GO-Score": d["scores"][k] if ok else ""})
    return rows


# main
def process(path: Path):
    soup = BeautifulSoup(read_text(path), "html.parser")
    text = soup.get_text("\n", strip=True)
    lines = [ln.strip() for ln in text.splitlines() if ln.strip()]
    if "I-TASSER results" not in text:
        return None

    job, seq = parse_job_and_sequence(lines, text, path.stem)
    models = parse_models(lines)
    d = {
        "models": models,
        "templates": parse_templates(lines),
        "analogs": parse_analogs(lines),
        "ligands": parse_ligands(lines),
        "ec": parse_ec(lines),
        "go_t": parse_go_templates(lines),
        "go_c": parse_go_consensus(lines),
        "ss": parse_sec_structure(lines, seq),
    }
    m1 = next((m for m in models if m["Model"] == 1), {})
    scored = [m for m in models if m["C-score"] != ""]
    best = max(scored, key=lambda m: m["C-score"])["Model"] if scored else ""
    summary = {
        "Job": job, "Source_file": path.name, "Sequence": seq,
        "Length_aa": len(seq) if seq else "",
        "Model1_C-score": m1.get("C-score", ""),
        "Model1_Est_TM-score": m1.get("Est_TM-score", ""),
        "Model1_Est_TM-score_±": m1.get("Est_TM-score_±", ""),
        "Model1_Est_RMSD_A": m1.get("Est_RMSD_A", ""),
        "Model1_Est_RMSD_±_A": m1.get("Est_RMSD_±_A", ""),
        "Highest_C-score_model": best,
        "N_models": len(models), "N_templates": len(d["templates"]),
        "N_structural_analogs": len(d["analogs"]), "N_ligand_sites": len(d["ligands"]),
        "N_EC": len(d["ec"]), "N_GO_templates": len(d["go_t"]),
    }
    return job, summary, d


def main():
    ap = argparse.ArgumentParser(description="Extract data from saved I-TASSER result pages into an Excel file.")
    ap.add_argument("-i", "--input", default=".", help="Folder with saved I-TASSER .html result pages")
    ap.add_argument("-o", "--output", default="iTASSER_thesis_data.xlsx")
    ap.add_argument("--recursive", action="store_true")
    a = ap.parse_args()

    root = Path(a.input).expanduser().resolve()
    if not root.is_dir():
        raise SystemExit(f"Input folder not found: {root}")
    it = root.rglob("*") if a.recursive else root.glob("*")
    files = sorted(p for p in it if p.suffix.lower() in {".html", ".htm"})

    sheets = {k: [] for k in ["Summary", "Models", "Templates", "Structural_analogs",
                              "Ligand_binding", "EC_prediction", "GO_templates",
                              "GO_consensus", "Sec_structure"]}
    key = {"models": "Models", "templates": "Templates", "analogs": "Structural_analogs",
           "ligands": "Ligand_binding", "ec": "EC_prediction", "go_t": "GO_templates",
           "go_c": "GO_consensus", "ss": "Sec_structure"}
    for p in files:
        res = process(p)
        if res is None:
            print(f"Skipped (not an I-TASSER result page): {p.name}")
            continue
        job, summary, d = res
        sheets["Summary"].append(summary)
        for k, rows in d.items():
            sheets[key[k]].extend({"Job": job, **r} for r in rows)
        empty = [key[k] for k, rows in d.items() if not rows]
        print(f"Processed {p.name} (job {job})" + (f" - nothing found for: {', '.join(empty)}" if empty else ""))
    if not sheets["Summary"]:
        raise SystemExit("No I-TASSER result pages found.")

    out = Path(a.output).expanduser().resolve()
    with pd.ExcelWriter(out, engine="openpyxl") as w:
        for name, rows in sheets.items():
            pd.DataFrame(rows).to_excel(w, sheet_name=name, index=False)
        for ws in w.book.worksheets:
            ws.freeze_panes = "A2"
            for col in ws.columns:
                width = max((len(str(c.value or "")) for c in col), default=8) + 2
                ws.column_dimensions[col[0].column_letter].width = min(max(width, 10), 60)
    print(f"\nSaved: {out}")
    print("C-score, TM-score and RMSD are I-TASSER estimates. Check values against the result page.")


if __name__ == "__main__":
    main()
