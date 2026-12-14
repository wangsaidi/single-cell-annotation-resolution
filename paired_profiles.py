"""Compare out-of-fold expression profiles for paired scANVI and scSorter calls.

Supply --root as the benchmark collection containing the 01_*/ and 02_*/ method
directories, or its parent. No individual-level output is written. The retained
genes are not scSorter markers for this fold, but both original workflows had
access to their expression. This diagnostic is not independent validation.
Requires Python 3.10+, NumPy, pandas and SciPy. Run without python -O.
"""
from pathlib import Path
from zipfile import ZipFile
import argparse
import gzip
import hashlib
import io
import json
import tarfile

import numpy as np
import pandas as pd
from scipy.io import mmread

LABELS = {"IFNB": ("CD14 Mono", "CD16 Mono"), "PANCREAS": ("Pre-endocrine", "Beta")}


def one(items):
    candidates = list(items)
    if len(candidates) != 1:
        raise ValueError(f"Expected one input, found {len(candidates)}. Please check the archive layout.")
    return candidates[0]


def read_counts(tar, key):
    prefix = f"batch_formal_99/real/scDesign3/data/1.0/{key}/"

    def read(name):
        return tar.extractfile(prefix + name).read()

    manifest = json.loads(read("adapter_manifest.json"))
    ids = read("adapter/cells.tsv").decode().splitlines()
    genes = read("adapter/genes.tsv").decode().splitlines()
    meta = pd.read_csv(io.BytesIO(read("adapter/metadata.csv")), index_col="cell_id")
    assert len(ids) == len(set(ids)) and set(ids) == set(meta.index) and meta.index.is_unique
    assert len(genes) == len(set(g.upper() for g in genes))
    assert manifest["matrix_state"] == "raw_counts"
    data = gzip.decompress(read("adapter/expression_gene_by_cell.mtx.gz"))
    scaled = mmread(io.BytesIO(data)).toarray().T
    del data
    np.expm1(scaled, out=scaled)
    assert np.allclose(scaled.sum(axis=1), manifest["normalization_scale_factor"], rtol=0, atol=1e-7)
    # This inversion is specific to the archived matrices, tested against the
    # original source file hash. It is not a general reconstruction algorithm.
    scaled /= np.where(scaled > 0, scaled, np.inf).min(axis=1, keepdims=True)
    raw = scaled.round().astype(np.int64)
    assert np.max(np.abs(scaled - raw)) < 1e-6
    digest = hashlib.sha256(('"' + '","'.join([""] + ids) + '"\n').encode())
    for gene, row in zip(genes, raw.T):
        digest.update(('"' + gene + '",' + ",".join(map(str, row.tolist())) + "\n").encode())
    assert digest.hexdigest() == manifest["input_sha256"]["counts_matrix"].lower()
    return pd.DataFrame(raw, index=ids, columns=genes), meta.loc[ids], manifest


def assign_paths(base, key):
    name = "real/scDesign3/data/1.0/" + key
    va = one(base.glob("01_*/scANVI/results"))
    vb = one(base.glob("02_*/scSorter"))
    files = pd.read_csv(vb / "results/batch/dataset_status_99.csv")
    row = one(files[files.iloc[:, 0].eq(name)].values)
    folder = one(str(s).split("/")[-1] for s in row if "/datasets/d" in str(s))
    aa = one(va.glob("scANVI_benchmark_*/datasets/" + name.replace("/", "__") + "/out_of_fold_predictions.csv"))
    bb = vb / "results/batch/datasets" / folder / "predictions_oof.csv"
    return va, vb, aa, bb, folder


def load_pair(base, tar, key):
    x, meta, manifest = read_counts(tar, key)
    va, vb, aa, bb, folder = assign_paths(base, key)
    ad = pd.read_csv(aa, index_col="cell_id")
    bd = pd.read_csv(bb, index_col="cell_id")
    assert all(y.index.is_unique and set(y.index) == set(x.index) for y in (ad, bd))
    ans = ad.loc[x.index].copy()
    assert ans.fold.equals(bd.loc[x.index, "fold"])
    assert ans.true_label.equals(bd.loc[x.index, "true_type"])
    assert ans.true_label.equals(meta.ground_truth_original)
    ans["predicted_type"] = bd.loc[x.index, "predicted_type"]
    ans.rename(columns={"predicted_label": "scANVI", "predicted_type": "scSorter"}, inplace=True)
    assert set(ans.fold) == set(range(1, 6))
    with ZipFile(va / "archived_files.zip") as z, ZipFile(vb / "markers/archived_files.zip") as m:
        root = aa.parent.relative_to(va).as_posix() + "/"
        checks = json.loads(z.read(root + "independent_validation.json"))
        assert checks["prediction_sha256"] == hashlib.sha256(aa.read_bytes()).hexdigest()
        sig = json.loads(m.read(f"package_provenance/by_dataset/{folder}/signature.json"))
        for src in ("counts_matrix", "cell_metadata"):
            assert sig["input_source_sha256"][src + ".csv"].lower() == manifest["input_sha256"][src].lower()
        training, panels = {}, {}
        for f in sorted(ans.fold.unique()):
            prefix = root + f"fold_{f}/"
            get = lambda file: pd.read_csv(io.BytesIO(z.read(prefix + file + ".csv")))
            train = get("training_labels").set_index("cell_id").cell_type
            test = get("test_cell_ids").cell_id
            assert train.index.is_unique and test.is_unique and set(train.index).isdisjoint(test)
            assert set(test) == set(ans[ans.fold == f].index)
            assert set(train.index) == set(ans[ans.fold != f].index)
            assert train.equals(ans.loc[train.index, "true_label"])
            training[f] = train
            genes = get("selected_genes").feature_id
            assert genes.is_unique and set(genes) == set(x.columns)
            panel_file = f"batch/datasets/{folder}/fold_{f}/anno_scSorter.csv"
            markers = set(pd.read_csv(io.BytesIO(m.read(panel_file))).Marker.str.upper())
            assert markers and markers <= set(x.columns.str.upper())
            panels[f] = markers
    audit = dict(dataset=key, n=len(ans), genes=len(x.columns),
                 scANVI_all_features=True, markers_union=len(set.union(*panels.values())),
                 metadata_fields="|".join(meta.columns), count_sha256=manifest["input_sha256"]["counts_matrix"].lower())
    return x, ans, training, panels, audit


def diagnostic(x, paired, training, panels, key):
    # Each fold uses the corresponding training sample and annotation list.
    a, b = LABELS[key]
    retained_rows = []
    audit_rows = []
    for f, train in training.items():
        kept = ~x.columns.str.upper().isin(panels[f])
        count = x.loc[:, kept].to_numpy(dtype=float)
        depth = count.sum(axis=1)
        assert depth.min() > 0
        count *= (1e4 / depth)[:, None]
        np.log1p(count, out=count)
        ia, ib = (x.index.get_indexer(train[train.eq(label)].index) for label in (a, b))
        assert len(ia) and len(ib) and ia.min() >= 0 and ib.min() >= 0
        mu_a, mu_b = count[ia].mean(axis=0), count[ib].mean(axis=0)
        delta = mu_b - mu_a
        assert np.dot(delta, delta) > 0
        holdout = paired.fold.eq(f)
        query = paired.loc[holdout & paired.scANVI.isin((a, b)) & paired.scSorter.isin((a, b))].copy()
        ix = x.index.get_indexer(query.index)
        y = count[ix]
        # t = 0 at mu_a, 1 at mu_b, 1/2 at equal Euclidean distance.
        t = (y - mu_a) @ delta / np.dot(delta, delta)
        query["t"] = t
        query["closer_b"] = t > 0.5
        query["cosine_b"] = y @ (mu_b / np.linalg.norm(mu_b) - mu_a / np.linalg.norm(mu_a)) > 0
        query["depth"] = depth[ix].astype(int)
        assert np.all(np.abs(t-0.5) > 1e-12)
        assert np.array_equal(query.closer_b.values, ((y-mu_b)**2).sum(axis=1) < ((y-mu_a)**2).sum(axis=1))
        retained_rows.append(query)
        audit_rows.append(dict(dataset=key, fold=f, markers=len(panels[f]), retained=kept.sum(),
                               train_a=len(ia), train_b=len(ib), test=holdout.sum(), paired_query=len(ix)))
    tests = pd.concat(retained_rows)
    assert tests.index.is_unique
    return tests, audit_rows

def summarise(tests, key):
    a, b = LABELS[key]
    rows, strata = [], []
    use_b = tests.scSorter.eq(b)
    # Contrast the same scSorter call with a discordant scANVI call. Fixed
    # bins are formed only among the focal pairs, retaining count ties.
    q = pd.qcut(tests.loc[use_b, "depth"], 4, labels=False)
    assert set(q) == set(range(4))
    for (left, right), grp in tests.groupby(["scANVI", "scSorter"]):
        row = dict(dataset=key, scANVI=left, scSorter=right, n=len(grp),
                   ref_a=grp.true_label.eq(a).sum(), ref_b=grp.true_label.eq(b).sum(),
                   nearer_a=(~grp.closer_b).sum(), nearer_b=grp.closer_b.sum(),
                   cosine_b=grp.cosine_b.sum(), median_t=grp.t.median(),
                   q25_t=grp.t.quantile(.25), q75_t=grp.t.quantile(.75))
        if right == b:
            row["standardised_b"] = 0.0
            for i in range(4):
                pool = tests.loc[q[q.eq(i)].index]
                obs = pool[pool.scANVI.eq(left)]
                assert len(obs)
                weight = len(pool)/len(q)
                row["standardised_b"] += obs.closer_b.mean()*weight
                strata.append(dict(dataset=key, scANVI=left, scSorter=right, quartile=i+1,
                    lower=pool.depth.min(), upper=pool.depth.max(), pooled_n=len(pool),
                    n=len(obs), nearer_b=obs.closer_b.sum(), cosine_b=obs.cosine_b.sum()))
        rows.append(row)
    folds = tests.groupby(["fold", "scANVI", "scSorter"]).agg(n=("t","size"),
                nearer_b=("closer_b","sum"), cosine_b=("cosine_b","sum"), median_t=("t","median")).reset_index()
    folds.insert(0, "dataset", key)
    return rows, strata, folds



def within_reference(tests, key):
    """Compare the two scSorter calls at fixed reference and scANVI call."""
    a, b = LABELS[key]
    fixed = tests.loc[tests.true_label.eq(a) & tests.scANVI.eq(a)].copy()
    fixed["quartile"] = pd.qcut(fixed.depth, 4, labels=False) + 1
    assert set(fixed.quartile) == set(range(1, 5))
    rows = []
    for col, values in [(None, ["All"]), ("quartile", range(1, 5)), ("fold", range(1, 6))]:
        for value in values:
            grp = fixed if col is None else fixed[fixed[col] == value]
            rec = dict(dataset=key, reference=a, scANVI=a, group=col or "all", index=value)
            for tag, label in (("aa",a), ("ab",b)):
                z = grp[grp.scSorter == label]
                assert len(z) > 0
                rec[tag+"_n"] = len(z)
                rec[tag+"_median_t"] = z.t.median()
                rec[tag+"_nearer_b"] = z.closer_b.sum()
            rows.append(rec)
    return rows

def main():
    par = argparse.ArgumentParser(description=__doc__)
    par.add_argument("--root", type=Path, required=True)
    par.add_argument("--out", type=Path, required=True)
    par.add_argument("--archive", type=Path, help="Override path to scCATCH adapter tarball")
    args = par.parse_args()
    if not __debug__:
        raise ValueError("The input hash checks require assertions. Run without -O.")
    base = args.root
    for _ in range(2):
        if (base / "benchmark").is_dir():
            base = base / "benchmark"
    archive = args.archive or one(base.glob("02_*/scCATCH/results/historical_formal99/sccatch_batch_formal_99_*.tar.gz"))
    rows, strata, folds, folds_info, sources = [], [], [], [], []
    same_type = []
    with tarfile.open(archive) as tar:
        for key in LABELS:
            x, ans, training, panels, audit = load_pair(base, tar, key)
            sources.append(audit)
            paired, metrics = diagnostic(x, ans, training, panels, key)
            folds_info.extend(metrics)
            same_type.extend(within_reference(paired, key))
            rr, ss, ff = summarise(paired, key)
            rows.extend(rr)
            strata.extend(ss)
            folds.append(ff)
    args.out.mkdir(parents=True, exist_ok=True)
    for name, tab in [("profiles", pd.DataFrame(rows)), ("strata", pd.DataFrame(strata)),
                      ("folds", pd.concat(folds)), ("features", pd.DataFrame(folds_info)),
                      ("sources", pd.DataFrame(sources)), ("within_reference", pd.DataFrame(same_type))]:
        tab.to_csv(args.out / f"{name}.csv",index=False)
    print(pd.DataFrame(rows).to_string(index=False))


if __name__ == "__main__":
    main()
