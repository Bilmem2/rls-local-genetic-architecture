"""Combine the per-cell-type eQTL coloc outputs into one table with gene symbols, and print a compact
summary per locus: for each trait x cell type, the gene with the highest PP.H4 and its PP.H4/PP.H3."""
import csv, io, json, os, sys, urllib.request
RES = "/path/to/analysis/results/celltype"
CTS = ["OD", "OPC", "Ast", "MG", "Ext", "IN", "End"]
rows = []
for ct in CTS:
    p = os.path.join(RES, "celltype_eqtl_coloc_%s.tsv" % ct)
    if not os.path.exists(p): print("missing", ct); continue
    rows += list(csv.DictReader(io.open(p, encoding="utf-8"), delimiter="\t"))
ids = sorted(set(r["gene_id"] for r in rows)); sym = {}
for i in range(0, len(ids), 200):
    req = urllib.request.Request("https://rest.ensembl.org/lookup/id", data=json.dumps({"ids": ids[i:i + 200]}).encode(),
                                 headers={"Content-Type": "application/json", "Accept": "application/json"})
    for k, v in json.load(urllib.request.urlopen(req, timeout=120)).items(): sym[k] = (v or {}).get("display_name") or k
for r in rows: r["gene"] = sym.get(r["gene_id"], r["gene_id"])
cols = ["locus", "trait", "celltype", "gene", "gene_id", "nSNP", "PP4", "PP3", "PP4_strict", "PP3_strict", "PP4_lenient", "PP3_lenient", "coloc_lead", "eqtl_top", "eqtl_min_p"]
with io.open(os.path.join(RES, "celltype_eqtl_coloc_all.tsv"), "w", encoding="utf-8", newline="") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n"); w.writerow(cols)
    for r in sorted(rows, key=lambda r: (r["locus"], r["trait"], CTS.index(r["celltype"]), -float(r["PP4"]))): w.writerow([r[c] for c in cols])
dirs = []   # eQTL effect at the GWAS lead, on the GWAS effect allele (one file per cell type)
for ct in CTS:
    p = os.path.join(RES, "celltype_eqtl_direction_at_lead_%s.tsv" % ct)
    if os.path.exists(p): dirs += list(csv.DictReader(io.open(p, encoding="utf-8"), delimiter="\t"))
for r in dirs: r["gene"] = sym.get(r["gene_id"], r["gene_id"])
dcols = ["locus", "trait", "celltype", "gene", "gene_id", "lead", "gwas_effect_allele", "gwas_beta", "eqtl_beta_same_allele", "eqtl_p"]
with io.open(os.path.join(RES, "celltype_eqtl_direction_at_lead.tsv"), "w", encoding="utf-8", newline="") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n"); w.writerow(dcols)
    for r in sorted(dirs, key=lambda r: (r["locus"], r["trait"], CTS.index(r["celltype"]), r["gene"])): w.writerow([r[c] for c in dcols])
print("tests:", len(rows), "| PP.H4 > 0.8:", sum(float(r["PP4"]) > 0.8 for r in rows), "| direction rows:", len(dirs))
for r in sorted([r for r in rows if float(r["PP4"]) > 0.8], key=lambda r: (r["locus"], r["trait"])):
    print("  %-13s %-19s %-4s %-8s PP4 %.3f (strict %.3f, lenient %.3f) PP3 %.3f lead %s" % (r["locus"], r["trait"], r["celltype"], r["gene"], float(r["PP4"]), float(r["PP4_strict"]), float(r["PP4_lenient"]), float(r["PP3"]), r["coloc_lead"]))
print("\nBest gene per locus x trait x cell type (PP4 / PP3):")
for lc in sorted(set(r["locus"] for r in rows)):
    for tr in sorted(set(r["trait"] for r in rows if r["locus"] == lc)):
        cells = []
        for ct in CTS:
            R = [r for r in rows if r["locus"] == lc and r["trait"] == tr and r["celltype"] == ct]
            if R: b = max(R, key=lambda r: float(r["PP4"])); cells.append("%s:%s %.2f/%.2f" % (ct, b["gene"], float(b["PP4"]), float(b["PP3"])))
        print("  %-13s %-19s %s" % (lc, tr, " | ".join(cells)))
