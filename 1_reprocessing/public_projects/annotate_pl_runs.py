#!/usr/bin/env python3
"""Automatic bait/control annotation of finished PLStream projects for ProxLabToolkit.

Per project (STATUS DONE, not DIA/FAIMS-excluded), every FragPipe experiment (= run name) is parsed:
  1. tokens shared by all runs of the project (lab / instrument / project prefixes) are dropped,
     as are run numbers, dates, instrument and plate-well codes; replicate markers (BR1, rep2,
     R3, trailing A/B/1/2) become the biological replicate
  2. the remaining tokens form the condition. Enzyme/tag words (BirA, FLAG, miniTurbo, TurboID,
     APEX2 ...) and localisation words (NLS, NES ...) are set aside; if nothing else is left, or
     only control words (GFP, EV, empty, only, ctrl ...), the condition is a CONTROL, otherwise the
     first token matching a human gene symbol (human_sp.fasta GN=, also with a 1-letter tag
     prefix/suffix such as BOPTN/OPTNB) is the BAIT
  3. the authors' SDRF (metadata/*sdrf*), when present, overrides run-name parsing
Each project gets a confidence class; comparisons are only built for 'high' projects:
  high   - >= 1 control condition and >= 1 bait condition with a recognised gene, >= 2 replicates
  medium - controls found, but baits not recognised as gene symbols (coded sample names)
  low    - no controls, or no replicate structure
Output: Results/PLStream/<PXD>/toolkit/sample_annotation.tsv and
        Results/PLStream/PLStream_annotation_summary.tsv
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
import csv
import glob
import os
import re
import sys
from collections import Counter, defaultdict
from datetime import date

B = _HPA_ROOT
R, S = f"{B}/Results/PLStream", f"{_CODE}/1_reprocessing/public_projects"
FASTA = f"{B}/Datasets/ProxLabelTest/FASTA/human_sp.fasta"

GENES = {m.group(1).upper() for m in re.finditer(r"GN=(\S+)", open(FASTA).read())}
# synonyms -> approved symbol: UniProt entry names (M4K4_HUMAN -> MAP4K4) and HGNC previous/alias
# symbols (Raptor -> RPTOR, PTPIP51 -> RMDN3); an approved symbol always wins over an alias
ALIAS = {m.group(1).upper(): m.group(2).upper()
         for m in re.finditer(r"\|([A-Z0-9]+)_HUMAN .*?GN=(\S+)", open(FASTA).read())}
HGNC = f"{B}/Datasets/ProxLabelTest/HGNC/hgnc_complete_set.txt"
if os.path.exists(HGNC):
    for r in csv.DictReader(open(HGNC), delimiter="\t"):
        if r["status"] == "Approved" and r["symbol"].upper() in GENES:
            # previous symbols always; aliases only when distinctive (short aliases such as TER,
            # IFN, GAP, NOC, P21 are ambiguous and produced false baits)
            prev = [a.strip('" ').upper() for a in r["prev_symbol"].split("|")]
            alias = [a.strip('" ').upper() for a in r["alias_symbol"].split("|")]
            for a in prev + [a for a in alias if (len(a) >= 4 and re.search(r"\d", a)) or len(a) >= 5]:
                if len(a) >= 3 and a not in GENES:
                    ALIAS.setdefault(a, r["symbol"].upper())
ALIAS.update({"P53": "TP53", "P21": "CDKN1A", "P27": "CDKN1B", "P16": "CDKN2A"})
ENZYME = re.compile(r"^(bira\*?|birafl(ag)?|birflag|birfl|flagbira|bioid2?|bioid|turboid|turbo|tid|"
                    r"miniturbo|minitbo|mturbo|mt|mtf|fmt|flagmt|flag|3xflag|3xfl|fl|flagbira|birfl|f|apex2?|apex|airid|ultraid|microid|"
                    r"contactid|v5|ha|myc|mycbioid2?|bira[nc]|biran|birac|tb|lex|split)$", re.I)
LOCAL = re.compile(r"^(nls|nes|mito|mt?s|er|pm|cyto|cyt|nuc|nuclear|cytoplasm|membrane|caax|lyn|"
                   r"sec61b?|kdel|ctail|nterm|cterm|n|c|nt|ct)$", re.I)
CONTROL = re.compile(r"^(e?gfp|yfp|mcherry|dsred|luc|ev|empty|vector|ctrl|control|ctl|con|neg|nc|only|"
                     r"alone|mock|parental|untrans\w*|untransfected|wt293|hek|hek293t?|noenzyme|"
                     r"nobiotin|nobio|minusbiotin|nobp|ctr|negctrl|blank|naked|free|unfused|backbone|nobait|vo|igg|cot|"
                     r"sglacz|sgctrl|sgnt|sgntc|parent|nodox|nondox|uninduced|notet|gfpcontrol)$", re.I)
NO_LIGASE = re.compile(r"(parental|untrans|mock|flag_?alone|empty|noenzyme|blank|nobp|nobiotin|nobio)", re.I)
NOISE = re.compile(r"^(\d{3,}|\d+(spd|min|ng|ug|p)|qe\w*|q?exactive\w*|hfx?\d*|lumos\d*|fusion\d*|eclipse\d*|"
                   r"exploris\d*|orbi\w*|velos\w*|elite\w*|tof\d*|tof6600|6600|5600|timstof\w*|tims\w*|"
                   r"slot\d+|s\d-[a-h]\d+|[a-h]\d{1,2}|irt|plusirt|dda|lfq|ms|ip|ap|pd|rp|ft|wcl|elute|"
                   r"[a-z]{1,3}\d{4,}[a-z]?|study\d*|as\d+|inj\d*|tr\d+|run\d*|frac\d*|f\d{1,2}|\d+p|v\d|new|old|redo|rerun|test\d*|"
                   r"jan|feb|mar|apr|may|jun|jul|aug|sep|oct|nov|dec)$", re.I)
REPL = [re.compile(p, re.I) for p in (r"^br?(\d+)$", r"^rep(\d+)$", r"^r(\d+)$", r"^bio(\d+)$",
                                      r"^n(\d)$", r"^replicate(\d+)$", r"^([a-d])$", r"^(\d{1,2})$")]


GLUED = re.compile(r"(BirA\*?|BioID2?|TurboID|miniTurbo|miniTbo|mTurbo|APEX2?|FLAG|Flag)")
AFFIX = re.compile(r"^(HEK293T?|HEK|GFP|EGFP)?(.+?)(WT|KD|KO|HEK293T?|HEK|control|ctrl|Ctrl|alpha|beta|[A-Z]\d{1,4}[A-Z])?$")


def tokens(name):
    out = []
    for t in re.split(r"[_\-\s.]+", name):
        if t and not ENZYME.match(t) and GLUED.search(t) and not gene_of(t):
            out += [x for x in GLUED.split(t) if x]   # NSD2BirA -> NSD2, BirA
        elif t and not gene_of(t) and (m := AFFIX.match(t)) and (m.group(1) or m.group(3)) and m.group(2).upper() in GENES \
                or (t and not gene_of(t) and AFFIX.match(t) and AFFIX.match(t).group(2).lower() in ("gfp", "egfp", "tid", "turboid") and AFFIX.match(t).group(3)):
            m = AFFIX.match(t)                          # Nek2WT -> Nek2, WT; HEK293AXL -> HEK293, AXL
            out += [x for x in m.groups() if x]
        elif t:
            out.append(t)
    return out


def run_time(name):
    """Acquisition time proxy: a date in the name (days) or the leading run number."""
    for tok in re.findall(r"(?<!\d)\d{6,8}(?!\d)", name):
        cands = []
        if len(tok) == 8:
            cands = [(tok[:4], tok[4:6], tok[6:]), (tok[4:], tok[2:4], tok[:2])]
        else:
            cands = [("20" + tok[:2], tok[2:4], tok[4:]), ("20" + tok[4:], tok[2:4], tok[:2])]
        for y, m, d in cands:
            try:
                if 2005 <= int(y) <= 2030:
                    return float(date(int(y), int(m), int(d)).toordinal())
            except ValueError:
                pass
    lead = re.match(r"\d+", name)
    return float(lead.group(0)) if lead else float("nan")


NOT_GENES = {"SET", "MAX", "REST", "CAT", "CAMP", "TEST", "PC", "CD", "MS", "IP", "WT", "KO", "OE", "DOX",
             "MOCK", "CTRL", "BIO", "TAG", "PIGS", "LUC", "HIS", "GST", "MBP", "NA", "LOW", "HIGH",
             "DMSO", "MLN", "DMB", "MG132", "TNF", "TH", "NHS", "MTS",
             # viral proteins (not human baits)
             "NS1", "NS2", "NS3", "NS4", "NS5", "NS2B", "NS4B", "NSP1", "NSP2", "NP", "ENV", "GAG", "NEF", "TAT",
             "VPR", "VIF", "VPU", "REV", "E6", "E7", "E1", "E2", "E4", "LANA", "EBNA1", "LMP1", "CORE", "ORF3A"}


TREATMENT = set()   # per project: gene-like tokens that also occur in control conditions (drugs)


def gene_of(tok):
    t = tok.upper().replace("*", "")
    if t in NOT_GENES or t in TREATMENT or ENZYME.match(tok) or LOCAL.match(tok) or CONTROL.match(tok):
        return ""                     # NES/NLS (signals), APEX/FmT (enzymes), GFP/EV are never baits
    if len(tok) >= 4 and tok[0] == "d" and t[1:] in GENES:      # dVHL: deletion / dead variant
        return t[1:]
    if t in GENES and len(t) > 1:
        return t
    if t in ALIAS and len(t) >= 3:
        return ALIAS[t]
    # one tag letter fused to the gene: BOPTN / OPTNB (BirA), FVHL (Flag), EGENE/GGENE (GFP), N/C-term
    if len(t) >= 5 and t[0] in "BFEGNCDM" and t[1:] in GENES:
        return t[1:]
    if len(t) >= 5 and t[-1] in "BFNC" and t[:-1] in GENES:
        return t[:-1]
    return ""


def parse_runs(runs):
    toks = {r: tokens(r) for r in runs}
    # a trailing digit is a replicate when the same word occurs with >= 2 different digits
    # and the whole token is not a gene symbol (WWC1 stays WWC1)
    suf = defaultdict(set)
    for ts in toks.values():
        for t in ts:
            m = re.fullmatch(r"(.*[A-Za-z])(\d{1,2})", t)
            if m and not gene_of(t):
                suf[m.group(1)].add(m.group(2))
    explicit = re.compile(r"^(br?\d+|rep\d+|r\d+|bio\d+|replicate\d+)$", re.I)
    variant = re.compile(r"^(mut|del|ko|kd|sh|si|sg|clone|cl|c|v|var|iso|frag|dom|d|m|t|s)$", re.I)
    for r, ts in toks.items():
        new = []
        has_rep = any(explicit.match(t) for t in ts)
        for t in ts:
            m = re.fullmatch(r"(.*[A-Za-z])(\d{1,2})", t)
            if (m and len(suf.get(m.group(1), ())) >= 2 and not gene_of(t) and not has_rep
                    and not variant.match(m.group(1))):
                new += [m.group(1), "rep" + m.group(2)]
            else:
                new.append(t)
        toks[r] = new
    common = set.intersection(*(set(t) for t in toks.values())) if len(runs) > 1 else set()
    out = {}
    for r, ts in toks.items():
        rep, cond = "", []
        for i, t in enumerate(ts):
            if t in common or NOISE.match(t):
                continue
            m = next((p.match(t) for p in REPL if p.match(t)), None)
            # a bare 1-2 digit / single letter token is a replicate only at the end of the name
            if m and (not re.fullmatch(r"\d{1,2}|[a-dA-D]", t) or i >= len(ts) - 2):
                rep = rep or m.group(1).upper()
                continue
            cond.append(t)
        out[r] = (cond, rep)
    return out


def classify(cond):
    rest = [t for t in cond if not ENZYME.match(t) and not LOCAL.match(t)]
    enzyme = "+".join(t for t in cond if ENZYME.match(t))
    ctl = [t for t in rest if CONTROL.match(t)]
    other = [t for t in rest if not CONTROL.match(t)]
    genes = [g for g in (gene_of(t) for t in other) if g]
    if genes:
        return "bait", genes[0], enzyme
    if not cond:
        return "unknown", "", enzyme
    if not other or ctl:          # nothing but enzyme/localisation/control words (+ context words)
        return "control", "", enzyme
    # ligase + only personal names / short codes (BirA_Edith, FB_Only_KM, ES_BirA_Amb_tb): control;
    # gene-like leftovers (PPP4, SMEK, CTP) stay unknown
    if enzyme and all((len(t) <= 2 and not re.fullmatch(r"wt|ko|kd|oe|mu", t, re.I)) or re.fullmatch(r"[A-Z][a-z]+", t) for t in other):
        return "control", "", enzyme
    return "unknown", "", enzyme


TAG = re.compile(r"^(flag|3xflag|3xfl|fl|ha|myc|v5|f)$", re.I)
LIGASE = re.compile(r"(bira|bioid|turbo|tid|mt|fmt|mtf|apex|airid|ultraid|microid|contactid)", re.I)


def ligase_control(cond_tokens, run):
    """False for controls without a labelling enzyme (parental, mock, empty, tag-only FLAG)."""
    if NO_LIGASE.search(run):
        return False
    rest = [t for t in cond_tokens if not LOCAL.match(t)]
    if rest and all(TAG.match(t) for t in rest):
        return False                  # e.g. "Flag" alone = FLAG tag without BirA (Gingras naming)
    return True


def from_sdrf(pxd, runs):
    """Return {run: (condition, replicate, sample_type, bait)} from the authors' SDRF, if usable."""
    files = glob.glob(f"{R}/{pxd}/metadata/*sdrf*")
    if not files:
        return {}
    try:
        rows = list(csv.DictReader(open(files[0], errors="replace"), delimiter="\t"))
    except Exception:
        return {}
    if not rows:
        return {}
    cols = {c.lower(): c for c in rows[0]}
    fcol = next((cols[c] for c in cols if c.startswith("comment[data file")), None)
    if not fcol:
        return {}
    facs = [cols[c] for c in cols if c.startswith("factor value[")]
    repc = next((cols[c] for c in cols if "biological replicate" in c), None)
    stem = {re.sub(r"\.(raw|wiff|d|zip|mzml)$", "", r, flags=re.I).lower(): r for r in runs}
    norm = lambda s: re.sub(r"[^a-z0-9]+", "_", s.lower()).strip("_")
    by_norm = {norm(k): v for k, v in stem.items()}
    res = {}
    for row in rows:
        f = re.sub(r"(\.d)?(\.zip)?(\.raw|\.wiff)?$", "", os.path.basename(row[fcol] or ""), flags=re.I)
        run = by_norm.get(norm(f))
        if not run or not facs:
            continue
        cond = "_".join(row[c] for c in facs if row[c] and row[c].lower() not in ("not applicable", "not available", "na"))
        st, bait, _ = classify(tokens(cond)) if cond else ("unknown", "", "")
        res[run] = (cond, (row.get(repc) or "") if repc else "", st, bait)
    if len({v[0] for v in res.values()}) < 2:          # one generic label for all runs: useless
        return {}
    return res if len(res) >= 0.8 * len(runs) else {}


def annotate(pxd):
    man = f"{R}/{pxd}/manifest.fp-manifest"
    runs = [l.split("\t")[1] for l in open(man)]
    sd = from_sdrf(pxd, runs)
    TREATMENT.clear()
    parsed = parse_runs(runs)
    # gene-like tokens that sit next to a strong control word (FmT_Only_MLN) AND elsewhere next to a
    # different gene (FmT_VHL_ACBI1_MLN) are treatments (MLN4924), not baits; GFP is not a strong
    # control word because it is often a fusion partner (KLF6_EGFP)
    strong = re.compile(r"^(only|alone|ev|empty|vector|ctrl|control|ctl|ctr|mock|parental|untrans\w*|"
                        r"nobp|nobiotin|nobio|neg|nc|negctrl)$", re.I)
    near_ctrl = {t.upper() for ct, _ in parsed.values() if any(strong.match(x) for x in ct) for t in ct if gene_of(t)}
    with_other = {t.upper() for ct, _ in parsed.values() for t in ct
                  if gene_of(t) and len({gene_of(x) for x in ct if gene_of(x)} - {gene_of(t)}) > 0}
    TREATMENT.update(near_ctrl & with_other)
    rows = []
    for r in runs:
        cond_t, rep = parsed[r]
        st, bait, enzyme = classify(cond_t)
        cond, src = "_".join(cond_t) or "unlabelled", "run name"
        if r in sd:
            c2, rep2, st2, bait2 = sd[r]
            if c2:
                cond, st, bait, src = re.sub(r"[^A-Za-z0-9]+", "_", c2).strip("_"), st2, bait2 or bait, "SDRF"
                rep = rep2 or rep
        rows.append(dict(run=r, condition=cond, bioreplicate=rep, sample_type=st, bait=bait,
                         enzyme=enzyme, ligase_control=str(st == "control" and ligase_control(cond_t, r)),
                         context=" ".join(t for t in cond_t if (LOCAL.match(t) or not (ENZYME.match(t) or CONTROL.match(t) or gene_of(t)))
                                          and not re.fullmatch(r"br?|rep|fb|fl", t, re.I)),
                         run_time=run_time(r), source=src))
    # batch tokens: if a bait's conditions all have 1 run and differ only by extra tokens, merge
    # them (e.g. WWC1_BR1_b4p14 + WWC1_BR2_b4p15 -> WWC1 with 2 replicates)
    cnt = Counter(x["condition"] for x in rows)
    core = defaultdict(set)
    for x in rows:
        if x["sample_type"] == "bait" and x["source"] == "run name":
            ct = parsed[x["run"]][0]
            core[(x["bait"], tuple(t for t in ct if gene_of(t) or re.search(r"mut|wt|del|[A-Z]\d+[A-Z]", t)))].add(x["condition"])
    for (g, k), conds in core.items():
        if len(conds) > 1 and all(cnt[c] == 1 for c in conds):
            new = "_".join(k) or g
            for x in rows:
                if x["condition"] in conds:
                    x["context"] = (x["context"] + " batch:" + x["condition"]).strip(); x["condition"] = new; x["bioreplicate"] = ""
    # replicate numbering within a condition when the names carry none
    by_cond = defaultdict(list)
    for x in rows:
        by_cond[x["condition"]].append(x)
    for c, xs in by_cond.items():
        if len({x["bioreplicate"] for x in xs}) < len(xs):
            for i, x in enumerate(sorted(xs, key=lambda x: x["run"]), 1):
                x["bioreplicate"] = str(i)
    # bait named only in the project title (single-bait studies: PRSS35, TRIM52, NEK2 ...): when the
    # run names give controls but no bait gene, and the title names exactly one human gene, the
    # remaining non-control conditions are that bait (source "title"); viral-bait projects excluded
    title = ""
    pj = f"{R}/annotation_review/{pxd}.proxi.json"
    if os.path.exists(pj):
        import json
        title = json.load(open(pj)).get("title", "")
    viral = re.search(r"virus|viral|\bhpv|kshv|hcmv|bodv|\bhhv|\bebv|\bhiv|sars|influenza|coxsackie", title, re.I)
    has_bait = any(len(xs) >= 2 and xs[0]["sample_type"] == "bait" for xs in by_cond.values())
    has_ctrl = any(xs[0]["sample_type"] == "control" for xs in by_cond.values())
    tgenes = {gene_of(t) for t in re.split(r"[^A-Za-z0-9]+", title) if len(t) >= 3 and gene_of(t)}
    def near(a, b):                    # edit distance <= 1 (author typos: TBC1D722B ~ TBC1D22B)
        if abs(len(a) - len(b)) > 1:
            return False
        if len(a) == len(b):
            return sum(x != y for x, y in zip(a, b)) <= 1
        s_, l_ = sorted((a, b), key=len)
        return any(l_[:i] + l_[i + 1:] == s_ for i in range(len(l_)))
    if has_ctrl and not has_bait and tgenes and not viral:
        for x in rows:
            if x["sample_type"] != "unknown":
                continue
            hit = {g for g in tgenes for t in parsed[x["run"]][0] if len(t) >= 5 and near(t.upper(), g)}
            if len(hit) == 1:
                x["sample_type"], x["bait"], x["source"] = "bait", hit.pop(), x["source"] + "+title"
        has_bait = any(x["sample_type"] == "bait" for x in rows)
    if has_ctrl and not has_bait and len(tgenes) == 1 and not viral:
        g = tgenes.pop()
        for x in rows:
            if x["sample_type"] in ("unknown", "bait"):
                x["sample_type"], x["bait"], x["source"] = "bait", g, x["source"] + "+title"
    nrep = {c: len(xs) for c, xs in by_cond.items()}
    ctrl = [c for c, xs in by_cond.items() if xs[0]["sample_type"] == "control"]
    bait = [c for c, xs in by_cond.items() if xs[0]["sample_type"] == "bait"]
    unk = [c for c, xs in by_cond.items() if xs[0]["sample_type"] == "unknown"]
    n_ctrl_samples = sum(nrep[c] for c in ctrl)
    testable = [c for c in bait if nrep[c] >= 2]
    if ctrl and testable and n_ctrl_samples >= 2:
        conf = "high"
    elif ctrl and (bait or unk):
        conf = "medium"
    else:
        conf = "low"
    os.makedirs(f"{R}/{pxd}/toolkit", exist_ok=True)
    with open(f"{R}/{pxd}/toolkit/sample_annotation.tsv", "w") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    return dict(PXD=pxd, runs=len(runs), source=("SDRF" if sd else "run name") + ("+title" if any("title" in x["source"] for x in rows) else ""),
                confidence=conf, viral_title=bool(viral),
                n_conditions=len(by_cond), control_conditions=len(ctrl), control_samples=n_ctrl_samples,
                bait_conditions=len(bait), testable_baits=len(testable), unknown_conditions=len(unk),
                baits=";".join(sorted({by_cond[c][0]["bait"] for c in testable})),
                controls=";".join(sorted(ctrl))[:300], unknown=";".join(sorted(unk))[:300])


def main():
    excl = {r["PXD"] for r in csv.DictReader(open(f"{S}/excluded_projects.tsv"), delimiter="\t")}
    ver = list(csv.DictReader(open(f"{R}/PLStream_verification.tsv"), delimiter="\t"))
    todo = [r["PXD"] for r in ver if r["status"] == "DONE" and r["PXD"] not in excl]
    if len(sys.argv) > 1:
        todo = [p for p in todo if p in sys.argv[1:]]
    summ = [annotate(p) for p in todo]
    with open(f"{R}/PLStream_annotation_summary.tsv", "w") as f:
        w = csv.DictWriter(f, fieldnames=list(summ[0]), delimiter="\t")
        w.writeheader()
        w.writerows(summ)
    c = Counter(s["confidence"] for s in summ)
    print(f"{len(summ)} projects annotated: " + ", ".join(f"{k} {v}" for k, v in c.most_common()))
    print("testable baits in high-confidence projects:", sum(s["testable_baits"] for s in summ if s["confidence"] == "high"))
    print("source:", dict(Counter(s["source"] for s in summ)))


if __name__ == "__main__":
    main()
