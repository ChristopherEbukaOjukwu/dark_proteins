#!/usr/bin/env python3
"""Supplementary tables for the paper, written as one Excel workbook.

Run from the dark_proteins folder, after scripts 02 and 03:
    python3 scripts/18_supplementary_tables.py

Sheets
    About      what each sheet holds and what each column means
    Table S1   all genes named on the five IDG R03 eligibility lists (2018-2022), one row per gene.
               Sorted by family, then gene. Funding comes from gene_summary.tsv (script 03),
               which includes the corrected NPY5R award.
    Table S2   all 98 IDG R03 awards, one row per award, with the genes tied to each and how they were decided.
               Uses the mapping rules in script 03 (loaded from scripts/03_map_funded_genes.py), so the two
               cannot drift apart.
    Table S3   the outcome label of every funded gene (107; the analysis uses the 98 on the 2018 list),
               with the label codes on the About sheet.
    Table S4   the ten measures: what each counts, its source and version, and the years used.
               Years come from script 14 (loaded from scripts/14_what_changed.py); versions and dates are read
               from the downloaded files where they record them.
    Table S5   every statistical test in the paper, one row per test, from the test files of scripts 12, 14,
               15, 17 and 17c, with the group of tests each adjusted p was corrected within.
To add a table later, write a function that returns (sheet name, legend, columns, rows) or
(sheet name, legend, columns, rows, codes) and add it to TABLES.

Inputs
    data/processed/foa_genes/foa_gene_history.tsv         (script 02: lists, family, locus type, printed name)
    data/processed/r03_awards/gene_summary.tsv            (script 03: funded rounds)
    data/processed/r03_awards/foa_genes_with_awards.tsv   (script 03: award numbers per gene and round)
    data/raw/r03_awards/R03_Award_List.csv                (IDG award list: names as printed)
    data/raw/r03_awards/r03_unclear_genes_manual.csv      (the 11 awards checked by hand)
    data/raw/hgnc/hgnc_complete_set.txt                   (approved symbols)
    scripts/03_map_funded_genes.py                        (mapping rules)
    data/raw/r03_awards/r03_outcome_genes.csv             (outcome labels, one row per funded gene, by hand)
    scripts/14_what_changed.py                            (years used for each measure)
    data/raw/*/downloaded_on.txt, data/raw/chembl/release.txt, data/raw/go/goa_human.gaf.gz,
    data/raw/biogrid/BIOGRID-ALL-LATEST.tab3.zip          (versions and download dates)
    data/processed/analysis/*_tests.tsv, gene_change_ancova.tsv  (scripts 12, 14, 15, 17, 17c: test results)
Output
    results/tables/supplementary_tables.xlsx
Needs openpyxl (pip install openpyxl).
"""
import csv
import gzip
import importlib.util
import re
import zipfile
from collections import Counter, defaultdict
from pathlib import Path

try:
    from openpyxl import Workbook
    from openpyxl.styles import Alignment, Border, Font, PatternFill, Side
    from openpyxl.utils import get_column_letter
except ImportError:
    raise SystemExit("openpyxl is needed: pip install openpyxl")

HISTORY = Path("data/processed/foa_genes/foa_gene_history.tsv")
SUMMARY = Path("data/processed/r03_awards/gene_summary.tsv")
AWARDS = Path("data/processed/r03_awards/foa_genes_with_awards.tsv")
HGNC_SYMBOLS = Path("data/raw/hgnc/hgnc_complete_set.txt")
AWARD_LIST = Path("data/raw/r03_awards/R03_Award_List.csv")
MANUAL = Path("data/raw/r03_awards/r03_unclear_genes_manual.csv")
SCRIPT03 = Path("scripts/03_map_funded_genes.py")
OUTCOME_GENES = Path("data/raw/r03_awards/r03_outcome_genes.csv")
SCRIPT14 = Path("scripts/14_what_changed.py")
SCRIPT06 = Path("scripts/06_gene_grants.py")
RAW = Path("data/raw")
# Dates not recorded in any downloaded file; they come from the README's data sources.
JENSEN_FILE_DATE = "2026-10-26"
HCOP_DATE = "2026-10-01"
PDB_ACCESSED = "2026-11-03"
OUT = Path("results/tables/supplementary_tables.xlsx")
PAPER = "Outcomes of targeted funding for understudied genes"
YEARS = ["2018", "2019", "2020", "2021", "2022"]
FAMILY_ORDER = {"GPCR": 0, "Ion channel": 1, "Kinase": 2}
ROUND_YEAR = {"1": "2018", "2": "2019", "3": "2020", "4": "2021", "5": "2022"}
# Why script 03 replaced the listed genes of these awards (its AWARD_FIX). Checked against script 03 below.
AWARD_FIX_NOTE = {
    "MH122261": "The title names the BAI (ADGRB) receptors. ADGRB4 on the list is not a gene.",
    "TR004471": "Blank on the list. The title names KCNN1.",
    "TR004452": "Listed as MAP3K. The title names MLK2, which is MAP3K10.",
    "TR004204": "Blank on the list. No gene is named, and CLCC1 is only inferred.",
    "TR003700": "Listed as PKA-C. The isoforms are never named.",
    "TR003313": "Listed as HCAR3. The title, abstract, outcome statement and papers are all about HCAR1.",
    "TR002929": "The list gives NPY2R and NPY4R. The abstract names the Y2 and Y5 receptors, NPY2R and NPY5R.",
}

FONT = "Arial"
HEAD_FILL = PatternFill("solid", fgColor="E6E5E0")
LINE = Side(style="thin", color="A0A09A")
WRAP = {"Title", "Institution", "Note", "What is counted", "Source", "Version or date", "First-ever milestone",
        "Comparison", "Measure", "Effect", "First group", "Second group", "Adjusted within"}          # long text columns wrap so rows stay readable

# What the hand check found, for the 11 awards in r03_unclear_genes_manual.csv. Checked against that file below.
MANUAL_NOTE = {
    "DK124904": "The abstract describes two genes without naming them, an ER-resident protein and a Gq-coupled GPCR. "
                "The only linked paper (PMC9425558) is a biosensor study that names CLCC1 as background. No outcome "
                "statement was posted. CLCC1 was not counted because it is only inferred.",
    "TR002940": "The abstract describes 18 orphan GPCRs without naming them. The outcome statement names 11 of them. "
                "Its main finding is a ligand for GPR83, which was not on the 2018 list. For the others it reports "
                "knockdown lines only.",
    "TR003368": "The abstract describes three orphan GPCRs in lymphatics without naming them. A paper citing the award "
                "(PMID 35628521) names GPRC5B as the main finding, and ADGRF5, FZD8 and GPR61 from an expression "
                "screen. FZD8 was not on the 2020 list.",
    "TR003619": "The abstract describes four CACNG genes without naming them. The outcome statement reports libraries "
                "for four unnamed CACNG genes, one of them screened. A 2025 paper (PMID 40316023) tests CACNG genes "
                "as AMPA receptor modifiers, with findings for the group rather than for each gene. CACNG2 was not "
                "on the 2020 list.",
    "TR003660": "The abstract describes PIP5K isoforms without naming them. The outcome statement names PIP5K1A "
                "and PIP5K1C as essential for integrin recycling.",
    "TR003694": "The abstract and the outcome statement describe understudied kinases studied in zebrafish without "
                "naming any. No linked paper was found.",
    "TR004206": "The abstract describes 17 adhesion GPCRs without naming them. The outcome statement reports tools for "
                "four and a possible ligand for one, none named. The linked paper (PMID 38937710) is a review.",
    "TR004114": "The abstract and the outcome statement describe four kinases linked to sleep, studied in zebrafish, "
                "without naming them. No linked paper was found.",
    "TR003626": "The award studies the TSSK family in Drosophila. Neither the abstract nor the outcome statement names "
                "a human TSSK gene. No linked paper was found.",
    "TR003344": "The award made mouse knockouts of bitter taste receptor genes. Neither the abstract nor the outcome "
                "statement names a gene. The only linked paper (PMID 37014740) is about a Down syndrome mouse model.",
    "TR004480": "The award studies PPK-1, the single C. elegans ortholog of PIP5K1A, PIP5K1B and PIP5K1C. Its finding "
                "(PMID 39975196) concerns PI(4,5)P2 and the shedding of vesicles from cilia. No human gene was tested.",
}


def read_tsv(path):
    if not path.is_file():
        raise SystemExit(f"Missing {path}; run the earlier scripts first")
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def core(project):
    """1R03TR002929-01 -> R03TR002929"""
    return project.strip().split("-")[0].lstrip("0123456789")


def table_s1():
    history = read_tsv(HISTORY)
    summary = {r["hgnc_id"]: r for r in read_tsv(SUMMARY)}
    awards = defaultdict(set)
    for r in read_tsv(AWARDS):
        for p in r["project_number"].split(";"):
            if p.strip():
                awards[r["hgnc_id"]].add(core(p))

    rows = []
    for h in history:
        s = summary.get(h["hgnc_id"])
        if s is None:
            raise SystemExit(f"{h['gene']} ({h['hgnc_id']}) is missing from {SUMMARY}")
        rows.append({
            "Gene": h["gene"],
            "HGNC ID": h["hgnc_id"],
            "Family": h["family"],
            "Type": "pseudogene" if h["locus_type"] == "pseudogene" else "protein-coding",
            "Name on list": h["printed_as"] if h["printed_as"] != h["gene"] else "",
            **{y: "yes" if h[f"on_{y}"] == "1" else "" for y in YEARS},
            "Funded rounds": ", ".join(sorted(y for y in s["funded_years"].split(";") if y)),
            "IDG R03 awards": ", ".join(sorted(awards[h["hgnc_id"]])),
        })
    rows.sort(key=lambda r: (FAMILY_ORDER.get(r["Family"], 9), r["Gene"]))

    # checks against the numbers in the paper
    funded = [r for r in rows if r["Funded rounds"]]
    no_award = [r["Gene"] for r in funded if not r["IDG R03 awards"]]
    if no_award:
        raise SystemExit(f"Funded genes without an award number: {', '.join(no_award)}")
    print(f"Table S1: {len(rows)} genes | {len(funded)} funded | "
          f"{sum(r['2018'] == 'yes' for r in rows)} on the 2018 list "
          f"({sum(r['2018'] == 'yes' and bool(r['Funded rounds']) for r in rows)} funded) | "
          f"{sum(bool(r['Name on list']) for r in rows)} under another name | "
          f"{sum(r['Type'] == 'pseudogene' for r in rows)} pseudogenes")

    legend = ("All genes named on the five IDG R03 eligibility lists (2018 to 2022), one row per gene, "
              "sorted by family and then by gene.")
    columns = [
        ("Gene", "Approved HGNC symbol", 12, True),
        ("HGNC ID", "HGNC identifier", 12),
        ("Family", "GPCR, ion channel or kinase, as grouped on the lists", 11),
        ("Type", "Protein-coding gene or pseudogene (HGNC locus type)", 14),
        ("Name on list", "The name printed on the list, where it differed from the approved symbol", 15),
        *[(y, f"yes = on the {y} list", 6) for y in YEARS],
        ("Funded rounds", "Funding rounds in which the gene received an IDG R03 award, "
                          "named by the year of the funding announcement", 14),
        ("IDG R03 awards", "NIH core project numbers of the IDG R03 awards that named the gene", 30),
    ]
    return "Table S1", legend, columns, rows


def load_script03():
    if not SCRIPT03.is_file():
        raise SystemExit(f"Missing {SCRIPT03}")
    spec = importlib.util.spec_from_file_location("map_funded_genes", SCRIPT03)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    if set(mod.AWARD_FIX) != set(AWARD_FIX_NOTE):
        raise SystemExit("AWARD_FIX in script 03 and AWARD_FIX_NOTE here list different awards")
    return mod


def table_s2():
    m03 = load_script03()
    current, previous, alias = m03.load_hgnc()
    symbol = {gid: sym for sym, gid in current.items()}
    with HGNC_SYMBOLS.open(encoding="utf-8") as f:          # approved symbols in their proper case
        symbol.update({r["hgnc_id"]: r["symbol"] for r in csv.DictReader(f, delimiter="\t")})
    manual = {m03.core_of(r["project_number"]): r for r in m03.read(MANUAL)}
    if set(manual) != set(MANUAL_NOTE):
        raise SystemExit(f"{MANUAL} and MANUAL_NOTE here list different awards")

    tied = defaultdict(set)                                  # project number -> genes tied (script 03 output)
    for r in read_tsv(AWARDS):
        if r["project_number"]:
            tied[r["project_number"]].add(r["gene"])

    rows = []
    for a in m03.read(AWARD_LIST):
        pnum, core = a["Project number"], m03.core_of(a["Project number"])
        listed = a["Specific Protein (if listed)"].strip()
        named = m03.award_genes(core, listed, manual)
        named_ids = [m03.map_symbol(g, current, previous, alias) for g in named]
        unmapped = [g for g, gid in zip(named, named_ids) if not gid]
        tied_here = sorted(tied[pnum])
        left_out = sorted({symbol[gid] for gid in named_ids if gid} - set(tied_here))

        if core in manual:
            decision = "Checked by hand"
            note = MANUAL_NOTE[core]
        elif core in m03.AWARD_FIX:
            decision = "Taken from the title or abstract"
            note = AWARD_FIX_NOTE[core]
        else:
            fixed = [t.strip() for t in listed.split(",") if t.strip().upper() in m03.TOKEN_FIX]
            via_hgnc = [t.strip() for t in listed.split(",") if t.strip()
                        and t.strip().upper() not in m03.TOKEN_FIX and t.strip().upper() not in current]
            parts = []
            for t in fixed:
                to = m03.TOKEN_FIX[t.upper()]
                parts.append(f"{t} read as {', '.join(to)}." if to else f"{t} is a family, not a gene.")
            for t in via_hgnc:
                gid = m03.map_symbol(t, current, previous, alias)
                if gid:
                    kind = "former symbol" if gid in previous.get(t.upper(), ()) else "alias"
                    parts.append(f"{t} is a {kind} of {symbol[gid]}.")
            decision = "Name on list corrected" if fixed else "Matched through HGNC" if via_hgnc else "As listed"
            note = " ".join(parts)
        if unmapped:
            note = (note + " " if note else "") + f"No gene matched {', '.join(unmapped)}."
        if not tied_here and decision != "Checked by hand":
            decision = "No gene confirmed" if not named else decision
        rows.append({
            "Round": ROUND_YEAR[a["Round of R03"]],
            "Project number": pnum,
            "PI": a["PI Name (Last name, First name)"],
            "Institution": a["Institution Name"],
            "Title": a["R03 Title"],
            "Family": a["IDG Protein Family"].replace("Ion Channel", "Ion channel").replace(",", ", "),
            "Name on IDG award list": listed,
            "Genes tied to the award": ", ".join(tied_here),
            "Named but not on that year's list": ", ".join(left_out),
            "How the genes were decided": decision,
            "Note": note,
        })
    rows.sort(key=lambda r: (r["Round"], r["Project number"]))

    n_tied = sum(bool(r["Genes tied to the award"]) for r in rows)
    n_left = sum(bool(r["Named but not on that year's list"]) for r in rows)
    print(f"Table S2: {len(rows)} awards | {n_tied} tied to at least one gene | {len(rows) - n_tied} with none | "
          f"{n_left} naming a gene not on that year's list")
    for k, v in sorted(Counter(r["How the genes were decided"] for r in rows).items()):
        print(f"   {k}: {v}")

    legend = ("All 98 IDG R03 awards, one row per award, sorted by round and project number. An award is tied to "
              "a gene only if the gene is named for the award and was on that round's eligibility list.")
    columns = [
        ("Round", "Funding round, named by the year of the funding announcement and its eligibility list", 7),
        ("Project number", "NIH project number", 18),
        ("PI", "Principal investigator, as on the IDG award list", 22),
        ("Institution", "Institution, as on the IDG award list", 28),
        ("Title", "Award title", 45),
        ("Family", "Protein family, as on the IDG award list", 10),
        ("Name on IDG award list", "The protein(s) named for the award on the IDG award list, as printed", 22),
        ("Genes tied to the award", "Approved symbols of the genes tied to the award", 24, True),
        ("Named but not on that year's list", "Genes named for the award that were not on that round's list, "
                                              "and so were not counted as funded by it", 18, True),
        ("How the genes were decided", "As listed = the listed names are approved symbols. Matched through HGNC = "
                                       "a listed name is a former symbol or alias of exactly one gene. Name on list "
                                       "corrected = a misspelled or protein name was read as its gene. Taken from "
                                       "the title or abstract = the list was blank, vague or wrong, and the title "
                                       "or abstract named the genes. Checked by hand = the list named no clear gene, "
                                       "so the abstract, outcome statement and linked papers were read. "
                                       "No gene confirmed = no gene could be named.", 22),
        ("Note", "What was done for awards not taken as listed", 60),
    ]
    return "Table S2", legend, columns, rows


WHAT_CODES = [
    ("role", "what the gene does in cells or animals"),
    ("disease link", "the gene is tied to a disease"),
    ("mechanism", "how the gene works or is controlled"),
    ("location", "where the gene or protein is found"),
    ("binding partners", "what the gene's protein binds"),
    ("new ligand", "a new compound that acts on the gene's protein"),
    ("structure", "the protein's 3D structure"),
]
WHY_CODES = [
    ("tools only", "made tools, but no finding"),
    ("no finding stated", "the report gives no finding"),
    ("result on another gene of the award", "the finding is on another gene the same award was tied to"),
    ("other gene", "the finding is on a gene the award was not tied to"),
    ("experiments failed", "the main experiments did not work"),
    ("negative result", "tested it and saw no effect"),
    ("stopped early", "work halted before the grant ended"),
    ("covid19", "COVID-19 stopped the work"),
    ("delayed due to covid19", "COVID-19 delayed the work"),
    ("plans only", "only future plans reported"),
]


def table_s3():
    with OUTCOME_GENES.open(encoding="utf-8-sig", newline="") as f:
        labels = {r["gene"].strip(): r for r in csv.DictReader(f)}
    summary = {r["gene"]: r for r in read_tsv(SUMMARY)}
    funded = {g for g, r in summary.items() if r["funded_years"]}
    if set(labels) != funded:
        raise SystemExit(f"{OUTCOME_GENES} and gene_summary.tsv list different funded genes: "
                         f"{sorted(set(labels) ^ funded)}")
    codes = {c for c, _ in WHAT_CODES} | {c for c, _ in WHY_CODES}

    def split(value):
        parts = [x.strip() for x in value.split(";") if x.strip()]
        unknown = [x for x in parts if x not in codes]
        if unknown:
            raise SystemExit(f"{OUTCOME_GENES}: unknown label {unknown}")
        return ", ".join(parts)

    rows = []
    for g, lab in labels.items():
        s = summary[g]
        found = lab["found_something"].strip().lower()
        if found not in ("yes", "no"):
            raise SystemExit(f"{OUTCOME_GENES}: {g} has found_something = {found!r}")
        rows.append({
            "Gene": g,
            "Family": s["family"],
            "On 2018 list": "yes" if "2018" in s["listed_years"].split(";") else "no",
            "Funded rounds": ", ".join(y for y in s["funded_years"].split(";") if y),
            "IDG R03 awards": ", ".join(sorted(x.strip() for x in lab["awards"].split(";") if x.strip())),
            "Finding": found,
            "What was found": split(lab["if_yes_what"]),
            "Why no finding": split(lab["if_no_why"]),
            "Award with the finding": ", ".join(sorted(x.strip() for x in lab["yes_award"].split(";") if x.strip())),
            "Note": lab["notes"].strip(),
        })
    rows.sort(key=lambda r: (FAMILY_ORDER.get(r["Family"], 9), r["Gene"]))

    on18 = [r for r in rows if r["On 2018 list"] == "yes"]
    print(f"Table S3: {len(rows)} funded genes | {sum(r['Finding'] == 'yes' for r in rows)} with a finding | "
          f"2018 list {len(on18)} ({sum(r['Finding'] == 'yes' for r in on18)} with a finding, "
          f"{sum(r['Finding'] == 'no' for r in on18)} without)")

    legend = ("The outcome label of every gene funded by an IDG R03, one row per gene, sorted by family and then "
              "by gene. Labels were set by hand from each award's outcome statement in NIH RePORTER and its entry "
              "on the IDG award list. A gene counts as having a finding if any of its awards reported something "
              "new about that gene. The analysis of findings uses the genes on the 2018 list.")
    columns = [
        ("Gene", "Approved HGNC symbol", 12, True),
        ("Family", "GPCR, ion channel or kinase", 11),
        ("On 2018 list", "yes = on the 2018 list, and so in the analysis of findings", 10),
        ("Funded rounds", "Funding rounds with an IDG R03 award for the gene, named by the year of the "
                          "funding announcement", 12),
        ("IDG R03 awards", "Core project numbers of the gene's IDG R03 awards", 26),
        ("Finding", "yes = an award reported something new about this gene. On awards tied to several genes, "
                    "only the genes the finding was about", 8),
        ("What was found", "Kind of finding (codes below)", 24),
        ("Why no finding", "Reason when there was no finding (codes below)", 28),
        ("Award with the finding", "The award or awards that reported the finding", 22),
        ("Note", "Comment made while labelling", 40),
    ]
    codes_out = [("What was found", None)] + WHAT_CODES + [("Why no finding", None)] + WHY_CODES
    return "Table S3", legend, columns, rows, codes_out


def load_script(path, name):
    if not path.is_file():
        raise SystemExit(f"Missing {path}")
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def first_line(path):
    if not path.is_file():
        raise SystemExit(f"Missing {path}")
    return path.read_text(encoding="utf-8").strip().splitlines()[0].strip()


def download_date(folder):
    """downloaded_on.txt holds 2026-11-03 or a full `date` line such as Wed Oct 28 10:54:32 MDT 2026."""
    text = first_line(RAW / folder / "downloaded_on.txt")
    m = re.match(r"\d{4}-\d{2}-\d{2}", text)
    if m:
        return m.group(0)
    from datetime import datetime
    parts = text.split()
    return datetime.strptime(f"{parts[1]} {parts[2]} {parts[-1]}", "%b %d %Y").strftime("%Y-%m-%d")


def biogrid_release():
    path = RAW / "biogrid/BIOGRID-ALL-LATEST.tab3.zip"
    if not path.is_file():
        raise SystemExit(f"Missing {path}")
    for name in zipfile.ZipFile(path).namelist():
        m = re.search(r"BIOGRID-ALL-([\d.]+)\.tab3", name)
        if m:
            return m.group(1)
    raise SystemExit(f"No release number inside {path}")


def gaf_date():
    path = RAW / "go/goa_human.gaf.gz"
    if not path.is_file():
        raise SystemExit(f"Missing {path}")
    with gzip.open(path, "rt", encoding="utf-8") as f:
        for line in f:
            if not line.startswith("!"):
                break
            if line.startswith("!date-generated:"):
                return line.split(":", 1)[1].strip()[:10]
    raise SystemExit(f"No date-generated line in {path}")


def table_s4():
    m14 = load_script(SCRIPT14, "what_changed")
    last, mlast, before, start = m14.LAST, m14.MILESTONE_LAST, m14.BEFORE, m14.AFTER_START
    m = re.search(r"^LAST_FY = (\d{4})", SCRIPT06.read_text(encoding="utf-8"), re.M) if SCRIPT06.is_file() else None
    if not m:
        raise SystemExit(f"No LAST_FY in {SCRIPT06}")
    last_fy = m.group(1)
    jensen_dl, gencc_dl = download_date("jensenlab"), download_date("gencc")
    biogrid_dl, go_dl = download_date("biogrid"), download_date("go")
    chembl = first_line(RAW / "chembl/release.txt").replace("ChEMBL_", "ChEMBL ")
    reporter = f"RePORTER API, fiscal years to {last_fy}"

    def yrs(key):
        return f"{start} to {last[key]}"

    rows = [
        ("Jensen score", "IDG's text-mining score of PubMed papers per year. Each paper's credit is split "
         "across the genes it mentions", "JensenLab protein counts (download.jensenlab.org), matched to genes "
         "through STRING v12.0 aliases", f"File dated {JENSEN_FILE_DATE}, downloaded {jensen_dl}",
         yrs("jensen"), "", "04"),
        ("PubTator score", "IDG's second literature score per year, human papers only",
         "JensenLab PubTator counts (download.jensenlab.org)", f"Downloaded {jensen_dl}", yrs("pubtator"),
         "", "04"),
        ("R01 grants", "New R01, R37 or RF1 grants naming the gene in the title or abstract", "NIH RePORTER",
         reporter, yrs("r01"), f"First R01 (2018 to {mlast['first_r01']})", "06"),
        ("Papers", "New focused papers, mentioning at most 10 genes, in human or a one-to-one animal "
         "ortholog", "JensenLab mention files for 8 species, STRING v12.0 aliases, HCOP orthologs and PubMed "
         "publication years", f"Mention files Oct 2026, downloaded {jensen_dl}. HCOP {HCOP_DATE}",
         yrs("papers"), "", "05"),
        ("NIH grants", "New NIH grants of any kind naming the gene in the title or abstract, IDG R03s and "
         "family-level matches left out", "NIH RePORTER", reporter, yrs("grants"), "", "06"),
        ("Interaction partners", "New human interaction partners from small-scale (low-throughput) studies",
         "BioGRID", f"Release {biogrid_release()}, downloaded {biogrid_dl}", yrs("partners"),
         f"First small-scale partner (2018 to {mlast['first_partner']})", "07"),
        ("Compounds", "New compounds tested on the protein, single-protein targets and valid activities only",
         "ChEMBL web services", f"Release {chembl.split()[-1]}", yrs("compounds"),
         f"First potent compound at IDG's cutoffs (2018 to {mlast['first_potent']})", "08"),
        ("GO terms", "New informative Gene Ontology terms with experimental evidence (EXP, IDA, IPI, IMP, IGI, "
         "IEP), dated by the supporting paper. Protein binding terms left out", "GO human annotations "
         "(goa_human.gaf)", f"Generated {gaf_date()}, downloaded {go_dl}", yrs("go"),
         f"First informative experimental GO term (2018 to {mlast['first_go']})", "09"),
        ("Structures", "New experimental PDB entries containing the protein, by release year",
         "RCSB PDB search and data services", f"Accessed {PDB_ACCESSED}", yrs("structures"),
         f"First structure (2018 to {mlast['first_structure']})", "10"),
        ("Disease links", "Gene-disease links graded Moderate or stronger, dated by the earliest supporting "
         "paper. Used only as a milestone", "GenCC submissions", f"Downloaded {gencc_dl}", "",
         f"First Moderate or stronger link (2018 to {mlast['first_disease']})", "11"),
    ]
    names = ["Measure", "What is counted", "Source", "Version or date", "Years after funding",
             "First-ever milestone", "Script"]
    rows = [dict(zip(names, r)) for r in rows]
    for r in rows:
        found = sorted(Path("scripts").glob(f"{r['Script']}_*.py"))
        if len(found) != 1:
            raise SystemExit(f"Expected one script numbered {r['Script']}, found {len(found)}")
        r["Script"] = found[0].name
    missing = sorted(set(last) - {"jensen", "pubtator", "r01", "papers", "grants", "partners", "compounds", "go",
                                  "structures"})
    if missing:
        raise SystemExit(f"Script 14 has measures not in Table S4: {missing}")
    print(f"Table S4: {len(rows)} measures | before = {before.start} to {before.stop - 1} | after from {start}")

    legend = (f"The measures of research attention and knowledge, one row per measure. Each gene's yearly "
              f"average before the 2018 list ({before.start} to {before.stop - 1}) is compared with its yearly "
              f"average from {start} to the last year the source is complete. Later years are left out because "
              f"the sources are not yet complete for them.")
    columns = [
        ("Measure", "Name used in the paper", 18),
        ("What is counted", "What one unit of the measure is", 50),
        ("Source", "Where the data come from", 36),
        ("Version or date", "Release, file date or download date", 28),
        ("Years after funding", "Years counted after the 2018 list, to the last year the source is complete", 12),
        ("First-ever milestone", "The first-ever event tested as a yes or no, among genes without one by the end "
                                 "of 2017, and the years searched", 30),
        ("Script", "The script that builds the measure", 24),
    ]
    return "Table S4", legend, columns, rows


ANALYSIS = Path("data/processed/analysis")
BASELINE_NAMES = {
    "jensen_total_2017": "Jensen score, total to 2017",
    "jensen_mean_2013_2017": "Jensen score, yearly average 2013 to 2017",
    "papers_total_2017": "Papers, total to 2017",
    "papers_mean_2013_2017": "Papers, yearly average 2013 to 2017",
    "papers_le10_total_2017": "Focused papers (at most 10 genes), total to 2017",
    "papers_le10_mean_2013_2017": "Focused papers, yearly average 2013 to 2017",
    "grants_total_2017": "NIH grants, total to 2017",
    "r01_total_2017": "R01 grants, total to 2017",
    "partners_all_2017": "Interaction partners, any study, to 2017",
    "partners_small_2017": "Interaction partners, small-scale studies, to 2017",
    "compounds_2017": "Compounds tested, to 2017",
    "potent_by_2017": "Potent compound by 2017",
    "go_terms_2017": "Informative experimental GO terms, to 2017",
    "structures_2017": "PDB structures, to 2017",
    "disease_modplus_submitted_by_2017": "Moderate or stronger disease link submitted by 2017",
    "disease_modplus_paper_by_2017": "Moderate or stronger disease link with a supporting paper by 2017",
    "idg_jensen_under_50": "Jensen score total under 50",
    "idg_no_r01": "No R01 to 2017",
    "idg_meets_both": "Jensen score total under 50 and no R01 to 2017",
}
CHANGE_NAMES = {
    "jensen": "Jensen score", "pubtator": "PubTator score", "r01": "R01 grants", "papers": "Focused papers",
    "grants": "NIH grants", "partners": "Small-scale interaction partners", "go": "Informative experimental GO terms",
    "compounds": "Compounds tested", "structures": "PDB structures",
    "first_r01": "First R01", "first_structure": "First structure",
    "first_potent": "First potent compound", "first_partner": "First small-scale partner",
    "first_go": "First informative experimental GO term",
    "first_disease": "First Moderate or stronger disease link",
}
COMPARISON_NAMES = {"funded vs never": "Funded vs unfunded", "round-1 funded vs never": "Round-1 funded vs unfunded"}


def test_kind(effect):
    if "pts" in effect or "points" in effect:
        return "Fisher exact"
    if effect.startswith("P("):
        return "Mann-Whitney"
    return "Regression on log10 scale"


def table_s5():
    cols = ["Analysis", "Comparison", "Family", "Measure", "Test", "n, first group", "n, second group",
            "First group", "Second group", "Effect", "95% range", "p", "Adjusted p", "Adjusted within"]
    rows, sizes = [], Counter()

    def add(analysis, family_of_tests, **kw):
        row = {c: "" for c in cols}
        row.update(Analysis=analysis, **kw)
        if row["Adjusted p"] != "":
            row["Adjusted within"] = family_of_tests
            sizes[family_of_tests] += 1
        for k in ("p", "Adjusted p"):
            row[k] = num(row[k])
        for k in ("n, first group", "n, second group"):
            row[k] = int(row[k]) if str(row[k]).isdigit() else row[k]
        row["Measure"] = row["Measure"][:1].upper() + row["Measure"][1:]
        rows.append(row)

    def num(v):
        try:
            return float(v)
        except (TypeError, ValueError):
            return v

    def name(table, key):
        if key not in table:
            raise SystemExit(f"No readable name for measure {key!r}; add it to Table S5's name lists")
        return table[key]

    # A. before the 2018 list (script 12)
    for r in read_tsv(ANALYSIS / "gene_state_2017_tests.tsv"):
        fam = "All" if r["group"] == "all" else r["group"]
        if r["test"].startswith("permutation"):
            add("A. Before the 2018 list", "", Comparison="Later funded vs unfunded, to the end of 2017",
                Family=fam, Measure="Joint test of 8 measures (Figure 1)", Test="Permutation, 10,000 label shuffles",
                **{"n, first group": r["n_funded"], "n, second group": r["n_unfunded"],
                   "Effect": f"{r['effect']}. Sign test {r['range_95'].replace('p(count) = ', 'p = ')}",
                   "p": r["p"], "Adjusted p": ""})
            continue
        add("A. Before the 2018 list", "76 tests before the 2018 list",
            Comparison="Later funded vs unfunded, to the end of 2017", Family=fam,
            Measure=name(BASELINE_NAMES, r["measure"]), Test="Fisher exact" if r["test"] == "Fisher" else r["test"],
            **{"n, first group": r["n_funded"], "n, second group": r["n_unfunded"], "First group": r["funded"],
               "Second group": r["unfunded"], "Effect": r["effect"], "95% range": r["range_95"], "p": r["p"],
               "Adjusted p": r["p_adj"]})

    # B. change after the 2018 list (script 14)
    for r in read_tsv(ANALYSIS / "gene_change_tests.tsv"):
        add("B. Change after the 2018 list", "30 change and milestone tests",
            Comparison=COMPARISON_NAMES.get(r["comparison"], r["comparison"]), Family="All",
            Measure=name(CHANGE_NAMES, r["measure"]), Test="Fisher exact" if r["test"] == "Fisher" else r["test"],
            **{"n, first group": r["n_funded"], "n, second group": r["n_never"], "First group": r["funded"],
               "Second group": r["never"], "Effect": r["effect"], "95% range": r["range_95"], "p": r["p"],
               "Adjusted p": r["p_adj"]})

    # C. change allowing for the starting level and family (script 14)
    for r in read_tsv(ANALYSIS / "gene_change_ancova.tsv"):
        add("C. Change against expected", "18 adjusted models",
            Comparison=COMPARISON_NAMES.get(r["comparison"], r["comparison"]), Family="All",
            Measure=name(CHANGE_NAMES, r["measure"]), Test="Regression on log10 scale, allowing for start and family",
            **{"n, first group": r["n_funded"], "n, second group": r["n_never"],
               "Effect": f"Funded {float(r['pct_above_expected']):+.1f}% vs expected (slope {r['slope_before']})",
               "95% range": r["range_95"], "p": r["p"], "Adjusted p": r["p_adj"]})

    # D and E. genes removed from the list vs genes that stayed (script 15)
    def split_range(effect):
        if effect.endswith(")") and " (" in effect:
            head, rng = effect.rsplit(" (", 1)
            return head, rng[:-1]
        return effect, ""

    for fname, analysis, fam_size in (("list_change_tests.tsv", "D. Genes removed from the list", "39 list-change tests"),
                                      ("list_change_family_tests.tsv", "E. Genes removed, within families",
                                       "40 list-change tests within families")):
        for r in read_tsv(ANALYSIS / fname):
            eff, rng = split_range(r["effect"])
            add(analysis, fam_size, Comparison=f"Removed vs stayed, {r['change'].replace('->', ' to ')}",
                Family=r.get("family", "All"), Measure=r["measure"], Test=test_kind(r["effect"]),
                **{"n, first group": r["n_removed"], "n, second group": r["n_stayed"], "First group": r["removed"],
                   "Second group": r["stayed"], "Effect": eff, "95% range": rng, "p": r["p"],
                   "Adjusted p": r["p_adj"]})

    # F. findings and later growth (script 17)
    for r in read_tsv(ANALYSIS / "outcome_vs_change_tests.tsv"):
        if r["measure"].startswith("JOINT"):
            add("F. Findings and later growth", "", Comparison="Finding vs no finding, funded genes on the 2018 list",
                Family="All", Measure="Joint test of 9 measures", Test="Permutation, 10,000 label shuffles",
                **{"n, first group": r["n_yes"], "n, second group": r["n_no"],
                   "Effect": f"mean P(finding higher) = {r['p_yes_higher']}", "p": r["p"], "Adjusted p": ""})
            continue
        add("F. Findings and later growth", "9 finding models",
            Comparison="Finding vs no finding, funded genes on the 2018 list", Family="All",
            Measure=name(CHANGE_NAMES, r["measure"]),
            Test="Regression on log10 scale, allowing for start, family and round",
            **{"n, first group": r["n_yes"], "n, second group": r["n_no"],
               "First group": f"{r['yes_before']} to {r['yes_after']} a year",
               "Second group": f"{r['no_before']} to {r['no_after']} a year",
               "Effect": f"Finding {float(r['yes_vs_expected_pct']):+.1f}% vs expected; P(finding higher) = "
                         f"{r['p_yes_higher']}",
               "95% range": f"{float(r['lo95']):+.1f}% to {float(r['hi95']):+.1f}%", "p": r["p"],
               "Adjusted p": r["p_adj"]})

    # G to L. tests computed by script 17c (matched checks with their adjustment, and the extra checks)
    for r in read_tsv(ANALYSIS / "extra_tests.tsv"):
        add(r["analysis"], r["adjusted_within"], Comparison=r["comparison"], Family=r["family"],
            Measure=r["measure"], Test=r["test"],
            **{"n, first group": r["n1"], "n, second group": r["n2"], "First group": r["group1"],
               "Second group": r["group2"], "Effect": r["effect"], "95% range": r["range_95"], "p": r["p"],
               "Adjusted p": r["p_adj"]})
    rows.sort(key=lambda r: r["Analysis"].split(".")[0])         # A to L; order within each kept

    expected = {"76 tests before the 2018 list": 76, "30 change and milestone tests": 30, "18 adjusted models": 18,
                "39 list-change tests": 39, "40 list-change tests within families": 40, "9 finding models": 9,
                "2 bottom-quarter tests": 2, "4 matched checks": 4}
    for k, n in expected.items():
        if sizes[k] != n:
            raise SystemExit(f"Table S5: expected {n} rows for '{k}', found {sizes[k]}")
    print(f"Table S5: {len(rows)} tests | " + " | ".join(f"{a.split('.')[0]} {n}" for a, n in
                                                         sorted(Counter(r['Analysis'] for r in rows).items())))

    legend = ("Every statistical test in the paper, one row per test. Adjusted p values are Benjamini-Hochberg, "
              "corrected within the group of tests named in the last column. Single summary tests (the joint "
              "permutation tests and the institution test) are not adjusted. Analyses J to L are checks of the "
              "main results: rank stability (Spearman's rho, descriptive), leave-one-out refits of the 2022 "
              "removals, and the finding labels with four borderline labels changed to no.")
    columns = [
        ("Analysis", "A to L, the analysis the test belongs to", 24),
        ("Comparison", "The two groups compared", 30),
        ("Family", "Protein family, or All", 10),
        ("Measure", "What was compared", 34),
        ("Test", "Statistical test", 24),
        ("n, first group", "Genes in the first group (funded, removed, or with a finding)", 8),
        ("n, second group", "Genes in the second group (unfunded, stayed, or without a finding)", 8),
        ("First group", "Summary for the first group", 22),
        ("Second group", "Summary for the second group", 22),
        ("Effect", "Difference between the groups. P(... higher) is the chance that a random gene from the first "
                   "group is above one from the second, ties counted as half", 36),
        ("95% range", "95% confidence interval of the effect", 18),
        ("p", "Unadjusted p", 9),
        ("Adjusted p", "Benjamini-Hochberg adjusted p", 9),
        ("Adjusted within", "The group of tests the adjustment was made within", 26),
    ]
    return "Table S5", legend, columns, rows


TABLES = [table_s1, table_s2, table_s3, table_s4, table_s5]


def write_table(ws, columns, rows):
    columns = [(*col, False)[:4] for col in columns]
    for c, (name, _, width, _) in enumerate(columns, 1):
        cell = ws.cell(row=1, column=c, value=name)
        cell.font = Font(name=FONT, bold=True, size=10)
        cell.fill = HEAD_FILL
        cell.border = Border(bottom=LINE)
        cell.alignment = Alignment(horizontal="center" if name in YEARS else "left", vertical="center")
        ws.column_dimensions[get_column_letter(c)].width = width
    for r, row in enumerate(rows, 2):
        for c, (name, _, _, italic) in enumerate(columns, 1):
            cell = ws.cell(row=r, column=c, value=row[name] or None)
            cell.font = Font(name=FONT, size=10, italic=italic)
            cell.alignment = Alignment(horizontal="center" if name in YEARS else "left", vertical="top",
                                       wrap_text=name in WRAP)
    ws.freeze_panes = "B2"
    ws.auto_filter.ref = f"A1:{get_column_letter(len(columns))}{len(rows) + 1}"


def write_about(ws, tables):
    ws.column_dimensions["A"].width = 18
    ws.column_dimensions["B"].width = 100
    bold, plain = Font(name=FONT, bold=True, size=10), Font(name=FONT, size=10)
    wrap = Alignment(wrap_text=True, vertical="top")
    lines = [("Supplementary tables", None, Font(name=FONT, bold=True, size=12)),
             (PAPER, None, Font(name=FONT, italic=True, size=10)),
             ("Written by scripts/18_supplementary_tables.py from the files in data/processed.", None, plain),
             (None, None, None)]
    for sheet, legend, columns, _, codes in tables:
        lines.append((sheet, legend, bold))
        lines += [(col[0], col[1], plain) for col in columns]
        for code, meaning in codes:
            lines.append((code, meaning, plain if meaning else Font(name=FONT, italic=True, size=10)))
        lines.append((None, None, None))
    for r, (a, b, font) in enumerate(lines, 1):
        ws.cell(row=r, column=1, value=a).font = font or plain
        cb = ws.cell(row=r, column=2, value=b)
        cb.font = plain
        cb.alignment = wrap
        if a in {t[0] for t in tables}:
            ws.cell(row=r, column=1).border = Border(bottom=LINE)
            cb.border = Border(bottom=LINE)


def main():
    tables = [(*t, [])[:5] for t in (make() for make in TABLES)]
    wb = Workbook()
    write_about(wb.active, tables)
    wb.active.title = "About"
    for sheet, _, columns, rows, _ in tables:
        write_table(wb.create_sheet(sheet), columns, rows)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    wb.save(OUT)
    print(f"Saved: {OUT}")


if __name__ == "__main__":
    main()
