"""Turn EMC_VATPase_figure.svg into the interactive copy served at vatpase.html.

Takes the figure exactly as build.py writes it and adds three things, without
touching geometry, colour or type:

  * every gene label becomes a link to that protein's page in the atlas;
  * every heat-strip cell gains a tooltip naming its dataset and value;
  * the C2PA metadata block is dropped, since it no longer describes the file.

Run from the repo root:  python downloads/code/vatpase_figure.py
Inputs : ../EMC_VATPase_figure.svg, ../EMC_VATPase_strip_data.json  (figure folder)
Outputs: assets/vatpase_figure.svg
         data/vatpase.json            (table behind vatpase.html)
         downloads/EMC_VATPase_figure.svg  (verbatim copy)

The figure holds a snapshot of the values, so the table is built from the same
snapshot rather than from the live shards: figure and table then cannot drift
apart, and the live value is always one click away on the protein page.
"""

import json
import re
import shutil
import sys
from pathlib import Path

# dataset order of the heat strips, fixed in build.py and not to be changed here
DATASETS = ["Stanton", "Shurtleff", "Tian", "Volkmar", "Shin",
            "Dong", "De Carvalho", "Marquez", "Bai", "Iyer"]

# the ten strips in the order they appear in the file
STRIP_ORDER = ["ATP6V0A1", "ATP6V0C", "ATP6V0B", "ATP6V0E1", "RNASEK",
               "ATP6AP1", "ATP6AP2", "ATP6V0D1", "TMEM199", "VMA21", "CCDC115"]

# atlas keys are UniProt accessions
KEY = {
    "ATP6V0A1": "Q93050", "ATP6V0C": "P27449", "ATP6V0B": "Q99437",
    "ATP6V0D1": "P61421", "ATP6V0E1": "O15342", "ATP6AP1": "Q15904",
    "ATP6AP2": "O75787", "TMEM199": "Q8N511", "CCDC115": "Q96NT0",
    "VMA21": "Q3ZAQ7", "TCIRG1": "Q13488", "RNASEK": "Q6P5S7",
}

# label text in the figure -> genes it should link to, in the order they are written
LABELS = {
    "ATP6V0C (c)": ["ATP6V0C"],
    "ATP6V0B (c\u2033)": ["ATP6V0B"],
    "ATP6V0E1 (e)": ["ATP6V0E1"],
    "RNASEK": ["RNASEK"],
    "ATP6V0D1 (d)": ["ATP6V0D1"],
    "ATP6AP1": ["ATP6AP1"],
    "ATP6AP2": ["ATP6AP2"],
    "TMEM199": ["TMEM199"],
    "VMA21": ["VMA21"],
    "CCDC115": ["CCDC115"],
    "d (ATP6V0D1)": ["ATP6V0D1"],
    "a (ATP6V0A1)": ["ATP6V0A1"],
    "ATP6AP1, ATP6AP2": ["ATP6AP1"],
    # group labels introduced by the insertion-test panel
    "ATP6V0A1 (a1)": ["ATP6V0A1"],
    "TCIRG1 (a3)": ["TCIRG1"],
}

# what each component does, and where it acts. Order is V0 first, then the ER factors.
ROLE = [
    ("ATP6V0A1", "a", "V0", "8 TM plus a 391 aa cytosolic N domain; the proton path runs between a and the ring"),
    ("ATP6V0C", "c", "V0", "nine copies form the rotor ring"),
    ("ATP6V0B", "c\u2033", "V0", "one copy in the same ring"),
    ("ATP6V0D1", "d", "V0", "caps the ring on the cytosolic face and couples it to V1; no TMD"),
    ("ATP6V0E1", "e", "V0", "small V0 subunit, beside a"),
    ("RNASEK", "f", "V0", "counterpart of yeast subunit f; detected in one dataset only, so untested rather than unaffected"),
    ("ATP6AP1", "Ac45", "V0", "single TM, large lumenal domain, sits inside the c-ring"),
    ("ATP6AP2", "PRR", "V0", "single TM, large lumenal domain, sits inside the c-ring"),
    ("TMEM199", "", "ER factor", "ER assembly factor, leaves before the enzyme reaches the Golgi"),
    ("CCDC115", "", "ER factor", "ER assembly factor, partner of TMEM199"),
    ("VMA21", "", "ER factor", "ER assembly factor, cycles back to the ER"),
]

HOVER_CSS = (
    '<style>'
    'a.plink{cursor:pointer}'
    'a.plink text{text-decoration:underline;text-decoration-color:#b9bec6;'
    'text-underline-offset:2px}'
    'a.plink:hover text{fill:#1d4f91;text-decoration-color:#1d4f91}'
    '</style>'
)


def fc(v):
    if v is None:
        return "not measured"
    return ("+" if v > 0 else "\u2212") + f"{abs(v):.2f}"


def add_tooltips(svg, strip):
    cell = re.compile(r'<rect x="[\d.]+" y="\d+" width="6" height="10"[^>]*?/>')
    hits = list(cell.finditer(svg))
    if len(hits) != 10 * len(STRIP_ORDER):
        raise SystemExit(
            f"expected {10 * len(STRIP_ORDER)} strip cells, found {len(hits)}. "
            "The figure layout changed; check STRIP_ORDER before rebuilding."
        )
    out, last = [], 0
    for i, m in enumerate(hits):
        gene = STRIP_ORDER[i // 10]
        ds = DATASETS[i % 10]
        val = strip.get(gene, {}).get("v", [None] * 10)[i % 10]
        tip = f"{gene} \u00b7 {ds}: {fc(val)}"
        rect = m.group(0)[:-2] + ">"          # '/>' -> '>' so a child fits
        out.append(svg[last:m.start()])
        out.append(f"{rect}<title>{tip}</title></rect>")
        last = m.end()
    out.append(svg[last:])
    return "".join(out)


def add_links(svg):
    n = 0
    for text, genes in LABELS.items():
        esc = re.escape(text)
        pat = re.compile(r'(<text\b[^>]*>)(' + esc + r')(</text>)')
        href = "protein.html?p=" + KEY[genes[0]]
        title = f"{genes[0]} in the atlas"
        new, k = pat.subn(
            lambda m: f'<a class="plink" href="{href}"><title>{title}</title>'
                      f'{m.group(1)}{m.group(2)}{m.group(3)}</a>', svg)
        if k == 0:
            print(f"  warning: label not found, not linked: {text}")
        svg, n = new, n + k
    return svg, n


def main():
    root = Path(__file__).resolve().parents[2]      # emc-atlas/
    figdir = root.parent                            # EMC_proteomics/
    src = figdir / "EMC_VATPase_figure.svg"
    data = figdir / "EMC_VATPase_strip_data.json"
    if not src.exists():
        sys.exit(f"figure not found: {src}")

    svg = src.read_text(encoding="utf-8")
    strip = json.loads(data.read_text(encoding="utf-8"))

    svg = re.sub(r"<metadata>.*?</metadata>", "", svg, flags=re.S)
    svg = add_tooltips(svg, strip)
    svg, nlinks = add_links(svg)
    svg = svg.replace("</svg>", HOVER_CSS + "</svg>")
    svg = svg.replace(
        '<svg xmlns="http://www.w3.org/2000/svg"',
        '<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink"', 1)

    (root / "assets" / "vatpase_figure.svg").write_text(svg, encoding="utf-8")
    shutil.copyfile(src, root / "downloads" / "EMC_VATPase_figure.svg")
    print(f"assets/vatpase_figure.svg written: {nlinks} labels linked, "
          f"{10 * len(STRIP_ORDER)} strip cells given tooltips")
    print("downloads/EMC_VATPase_figure.svg written (verbatim copy of the figure)")

    rows = []
    for gene, short, where, role in ROLE:
        d = strip.get(gene)
        if d is None:
            sys.exit(f"{gene} is missing from {data.name}")
        seen = [x for x in d["v"] if x is not None]
        if "rank" not in d or "lost" not in d:
            sys.exit("strip data has no complex-call badges; "
                     "run EMC_VATPase_strip_data_build.py first")
        rows.append({
            "gene": gene, "key": KEY[gene], "short": short, "where": where,
            "role": role,
            # 's' in the figure data is the atlas consensus score, not a fold change:
            # a confidence-damped, weighted mean of z-scaled changes pulled towards zero.
            # The mean log2 is computed here so the two are never shown as one number.
            "score": d["s"],
            "meanlog2": round(sum(seen) / len(seen), 2) if seen else None,
            # the two badge values, means over conditions grouped by the atlas
            # complex call, written by EMC_VATPase_strip_data_build.py
            "lost": d.get("lost"), "n_lost": d.get("n_lost"),
            "altered": d.get("altered"), "n_altered": d.get("n_altered"),
            # rank as the Ranking tab lists it, with the direction and the
            # dataset count needed to read it
            "rank": d.get("rank"), "n_ranked": d.get("n_ranked"),
            "rank_dir": d.get("rank_dir"), "n_datasets": d.get("n_datasets"),
            "rank_min_n": d.get("rank_min_n"),
            "v": d["v"], "n": len(seen),
        })
    out = {"datasets": DATASETS, "source": src.name, "rows": rows}
    (root / "data" / "vatpase.json").write_text(
        json.dumps(out, ensure_ascii=False, separators=(",", ":")), encoding="utf-8")
    print(f"data/vatpase.json written: {len(rows)} components")

    # The insertion tests are bench results, not anything derived from the
    # proteomics, so they are carried across unchanged. Checking the keys here
    # means the page and panel C of the figure cannot disagree about a result.
    ins = json.loads((figdir / "EMC_VATPase_insertion_data.json").read_text(encoding="utf-8"))
    states = set(ins["_results"])
    n = 0
    for p in ins["proteins"]:
        if p["key"] != KEY.get(p["gene"]):
            sys.exit(f"{p['gene']}: accession does not match the atlas key")
        for m in p["modules"]:
            if m["result"] not in states:
                sys.exit(f"{p['gene']} {m['id']}: unknown result '{m['result']}'")
            n += 1
    for u in ins["untested"]:
        if u["key"] != KEY.get(u["gene"]):
            sys.exit(f"{u['gene']}: accession does not match the atlas key")
    (root / "data" / "insertion.json").write_text(
        json.dumps(ins, ensure_ascii=False, separators=(",", ":")), encoding="utf-8")
    print(f"data/insertion.json written: {n} modules tested, "
          f"{len(ins['untested'])} proteins not yet tested")


if __name__ == "__main__":
    main()
