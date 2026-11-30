"""Overlap of the shared-variant credible sets with CATlas adult-brain cCREs (Li et al. 2023, Table S7; hg38).
For each pair: the cCREs containing credible-set variants, the cell subclasses in which they are accessible, and
per subclass the summed shared-variant posterior of the credible-set variants inside its accessible cCREs."""
import csv, gzip, io, sys, collections
CAT = "/path/to/analysis/data/celltype/catlas"
RES = "/path/to/analysis/results/celltype"
cs = list(csv.DictReader(io.open(RES + "/shared_variant_credible_sets.tsv", encoding="utf-8"), delimiter="\t"))
need = collections.defaultdict(list)
for r in cs: need["chr" + r["chr"]].append(r)
hits = []   # (pair, snp, pos, pp, cCRE, start, end, subclasses)
with gzip.open(CAT + "/S7_celltype_assignment_cCREs.bed.gz", "rt") as f:
    for line in f:
        c, s, e, cid, sub = line.rstrip("\n").split("\t")[:5]
        if c not in need: continue
        s, e = int(s), int(e)
        for r in need[c]:
            p = int(r["pos38"])
            if s < p <= e: hits.append((r["pair"], r["snp"], p, float(r["pp_shared"]), cid, s, e, sub.split(",")))
out = io.open(RES + "/catlas_credset_overlap.tsv", "w", encoding="utf-8", newline="")
w = csv.writer(out, delimiter="\t", lineterminator="\n"); w.writerow(["pair", "snp", "pos38", "pp_shared", "cCRE", "start", "end", "n_subclasses", "subclasses"])
for h in hits: w.writerow(list(h[:7]) + [len(h[7]), ",".join(h[7])])
out.close()
print("credible-set variants:", len(cs), "| in a cCRE:", len(set((h[0], h[1]) for h in hits)))
for pair in sorted(set(r["pair"] for r in cs)):
    tot = sum(float(r["pp_shared"]) for r in cs if r["pair"] == pair)
    H = [h for h in hits if h[0] == pair]
    inany = sum(h[3] for h in {(h[0], h[1]): h for h in H}.values())
    per = collections.Counter()
    for h in H:
        for sc in h[7]: per[sc] += h[3]
    top = ", ".join("%s %.2f" % kv for kv in per.most_common(8))
    print("%-26s set PP %.2f | PP in any cCRE %.2f | cCREs %d | top subclasses: %s" % (pair, tot, inany, len(set(h[4] for h in H)), top))
    for h in sorted(H, key=lambda h: -h[3])[:6]:
        print("    %s pp %.3f %s:%d-%d n=%d %s" % (h[1], h[3], h[4], h[5], h[6], len(h[7]), ",".join(h[7])[:220]))
