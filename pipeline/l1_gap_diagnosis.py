import json
from collections import defaultdict
from pathlib import Path

import numpy as np
from sklearn.metrics import roc_auc_score

rows = json.loads(Path("results/models/l1/rows.json").read_text(encoding="utf-8"))
test = [r for r in rows if r.get("split") == "test"]
train = [r for r in rows if r.get("split") == "train"]


def auc(y, p):
    y = np.asarray(y)
    p = np.asarray(p, dtype=float)
    if len(set(y.tolist())) < 2:
        return None
    return float(roc_auc_score(y, p))


ok = [r for r in test if r.get("p_gbdt") is not None and r.get("am_pathogenicity") is not None]
y = [r["y"] for r in ok]
print("n test with both", len(ok), "gbdt", auc(y, [r["p_gbdt"] for r in ok]), "am", auc(y, [r["am_pathogenicity"] for r in ok]))

by = defaultdict(list)
for r in ok:
    by[r["symbol"]].append(r)

within = []
gene_rows = []
for s, rs in by.items():
    yy = [r["y"] for r in rs]
    a = auc(yy, [r["p_gbdt"] for r in rs])
    b = auc(yy, [r["am_pathogenicity"] for r in rs])
    gene_rows.append((s, len(rs), sum(yy) / len(yy), a, b))
    if a is not None and b is not None:
        within.append((len(rs), a, b))
w = np.array([x[0] for x in within], dtype=float)
print("genes with both classes", len(within), "weighted within-gene AUROC gbdt", float(np.average([x[1] for x in within], weights=w)), "am", float(np.average([x[2] for x in within], weights=w)))

# gene-mean component
gm_y = [np.mean([r["y"] for r in rs]) for rs in by.values()]
gm_g = [np.mean([r["p_gbdt"] for r in rs]) for rs in by.values()]
gm_a = [np.mean([r["am_pathogenicity"] for r in rs]) for rs in by.values()]
print("corr gene-mean y vs gbdt", float(np.corrcoef(gm_y, gm_g)[0, 1]), "vs am", float(np.corrcoef(gm_y, gm_a)[0, 1]))
# oracle gene mean
orc = [np.mean([r["y"] for r in by[r0["symbol"]]]) for r0 in ok]
print("oracle gene-fraction AUROC", auc(y, orc))
print("gbdt gene-mean as score AUROC", auc(y, [np.mean([q["p_gbdt"] for q in by[r["symbol"]]]) for r in ok]))
print("am gene-mean as score AUROC", auc(y, [np.mean([q["am_pathogenicity"] for q in by[r["symbol"]]]) for r in ok]))

print("worst genes by gbdt-am gap (n>=40)")
for s, n, f, a, b in sorted([g for g in gene_rows if g[1] >= 40 and g[3] is not None and g[4] is not None], key=lambda g: g[3] - g[4])[:10]:
    print(s, n, round(f, 2), round(a, 3), round(b, 3))

# coverage
def frac(rs, k):
    return sum(1 for r in rs if r.get(k) is not None) / max(1, len(rs))

print("cons coverage train", frac(train, "cons"), "test", frac(test, "cons"))
print("mut_logratio coverage train", frac(train, "mut_logratio"), "test", frac(test, "mut_logratio"))
print("train genes", len({r["symbol"] for r in train}), "test genes", len({r["symbol"] for r in test}))
print("pos rate train", np.mean([r["y"] for r in train]), "test", np.mean([r["y"] for r in test]))
