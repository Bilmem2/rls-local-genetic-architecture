"""Fetal brain chromatin accessibility at the shared-variant credible sets (Descartes fetal atlas, Domcke et al. 2020;
cerebrum and cerebellum cell types; hg19 bigWigs read remotely over each locus only).
Pre-specified rule: per track and locus, signal in 200-bp bins over +-500 kb around the lead (hg19); a variant is in
accessible chromatin if its bin is in the top 2% of the window's bins. Output: per pair x cell type, the summed
shared-variant posterior of credible-set variants in accessible bins, and whether the lead variant's bin is."""
import csv, io, json, re, sys, urllib.request, collections
import pyBigWig
Q = float(sys.argv[1]) if len(sys.argv) > 1 else 0.98
ONLY = sys.argv[2].split(",") if len(sys.argv) > 2 else None
SUF = "" if len(sys.argv) < 2 else "_q%s" % sys.argv[1]
RES = "/path/to/analysis/results/celltype"
BIM = "/path/to/analysis/data/reference/g1000_eur.bim"
B = "https://atlas.fredhutch.org/data/bbi/descartes/human_atac/bigwig/"
page = urllib.request.urlopen("https://descartes.brotmanbaty.org/page-data/bbi/human-chromatin-during-development/page-data.json", timeout=60).read().decode()
tracks = sorted(set(re.findall(r"bigwig/((?:cerebrum|cerebellum)_[A-Za-z0-9_.\-]+)\.bw", page)))
print(len(tracks), "fetal brain tracks:", ", ".join(tracks))
cs = list(csv.DictReader(io.open(RES + "/shared_variant_credible_sets.tsv", encoding="utf-8"), delimiter="\t"))
want = set(r["snp"] for r in cs); p19 = {}
with open(BIM) as f:
    for l in f:
        x = l.split()
        if x[1] in want: p19[x[1]] = int(x[3])
LEAD = {"meis1_insomnia": "rs113851554", "meis1_chronotype": "rs113851554", "meis1_short_sleep": "rs113851554",
        "skor2_daytime_sleepiness": "rs9965170", "sema6d_mdd": "rs586226", "tox3_pd": "rs3104769",
        "ccdc148_pkp4_osa": "rs77571593", "gba1_rbd": "rs35749011"}
pairs = collections.OrderedDict()
for r in cs: pairs.setdefault(r["pair"], []).append(r)
rows = []
for t in tracks:
    bw = pyBigWig.open(B + t + ".bw")
    for pair, V in pairs.items():
        if ONLY and pair not in ONLY: continue
        lead = LEAD[pair]; c = "chr" + V[0]["chr"]; ctr = p19[lead]; lo = ctr - 500000
        vals = bw.stats(c, lo, ctr + 500000, nBins=5000, type="mean", exact=True)
        vals = [v if v is not None else 0.0 for v in vals]
        thr = sorted(vals)[int(Q * len(vals))]
        acc = lambda pos: vals[min(4999, max(0, (pos - lo) // 200))] >= thr and vals[min(4999, max(0, (pos - lo) // 200))] > 0
        pp = sum(float(v["pp_shared"]) for v in V if v["snp"] in p19 and acc(p19[v["snp"]]))
        rows.append(dict(pair=pair, track=t, pp_accessible=round(pp, 3), lead_accessible=acc(ctr),
                         n_in_1000g=sum(v["snp"] in p19 for v in V), n_set=len(V)))
    bw.close()
with io.open(RES + "/fetal_atac_credset%s.tsv" % SUF, "w", encoding="utf-8", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(rows)
for pair in [p for p in pairs if not ONLY or p in ONLY]:
    R = sorted([r for r in rows if r["pair"] == pair], key=lambda r: -r["pp_accessible"])
    print("%-26s %s" % (pair, " | ".join("%s %.2f%s" % (r["track"].replace("cerebrum_", "Cb:").replace("cerebellum_", "Cbl:"), r["pp_accessible"], "*" if r["lead_accessible"] else "") for r in R[:4])))
