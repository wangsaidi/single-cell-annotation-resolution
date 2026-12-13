"""Reconstruct held-out UCell scores before scGate neighbourhood smoothing.

Run `python rank_check.py` with the portable inputs or `python rank_check.py
--extract [PROJECT_ROOT]` to reconstruct the rank inputs from the local benchmark
after prepare.py. No treatment in this module calls scGate or runs SmoothKNN.
Only the request of 1500 is validated against the archived pre-smoothing scores.

For m positive markers, score = sum_j [R - min(rank_j, R)] /
(m R - m (m+1)/2), using descending within-cell midranks. The 1000-feature
cap reproduces every archived default score. Other caps are sensitivity
calculations under this rule. Passing requires a strict inequality.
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
from sklearn.metrics import adjusted_rand_score

if not __debug__:
    raise RuntimeError('Validation requires Python assertions. Run without -O or PYTHONOPTIMIZE.')
HERE = Path(__file__).resolve().parent
INPUT = HERE / 'inputs'
TABLES = HERE / 'source_data'
NPZ = INPUT / 'rank_data.npz'
PROVENANCE = INPUT / 'rank_provenance.json'
KEYS = dict(BATCH='d036_375160bb', IFNB='d039_095be465',
            MARROW='d040_4560637d', PANCREAS='d044_6cd55c14')
CAPS = [100, 150, 200, 250, 300, 400, 500, 600, 700, 800, 900, 1000, 1500, 'adaptive']
N_FEATURES = 1000


def sha(data):
    return hashlib.sha256(data).hexdigest()


def frame(data):
    return pd.read_csv(io.BytesIO(data), keep_default_na=False, dtype={'cell_id': str},
                       float_precision='round_trip')


def count_matrix(data, genes, ids, expected_hash):
    """Recover integers from positive log-normalized values, then verify bytes.

    Each cell in these four archives has a count of one. Using the smallest
    positive value as a unit is accepted only if the entire exported matrix
    matches the original SHA-256 recorded by scGate and scCATCH.
    """
    from scipy.io import mmread
    X = mmread(io.BytesIO(gzip.decompress(data))).tocsc()
    assert X.shape == (len(genes), len(ids)) and np.all(np.diff(X.indptr) > 0)
    positive = np.expm1(X.data)
    unit = np.minimum.reduceat(positive, X.indptr[:-1])
    assert np.all(unit > 0)
    raw = positive / np.repeat(unit, np.diff(X.indptr))
    assert np.max(np.abs(np.rint(raw) - raw)) < 1e-6
    X.data[:] = np.rint(raw)
    counts = X.astype('int32').toarray()
    digest = hashlib.sha256(('"' + '","'.join([''] + ids) + '"\n').encode())
    for g, row in zip(genes, counts):
        digest.update(('"' + g + '",' + ','.join(map(str, row.tolist())) + '\n').encode())
    assert digest.hexdigest() == expected_hash
    return counts


def extract(root, cells, folds):
    """Create portable held-out marker ranks and record all input checksums."""
    from scipy.stats import rankdata
    sg = next((root / 'benchmark/benchmark').glob('02*/scGate'))
    sc = sg.parent / 'scCATCH'
    hist = sc / 'results/historical_formal99/sccatch_batch_formal_99_20260930_120511.tar.gz'
    idx = pd.read_csv(sg / 'file_index.tsv.gz', sep='\t', keep_default_na=False)
    checks = idx.set_index('logical_path').sha256.to_dict()
    cat = pd.read_csv(sc / 'file_index.tsv.gz', sep='\t', keep_default_na=False)
    hist_sha = sha(hist.read_bytes())
    assert cat.set_index('logical_path').at[hist.relative_to(sc).as_posix(), 'sha256'] == hist_sha
    audit = {'scCATCH_archive': hist.relative_to(root).as_posix(), 'archive_sha256': hist_sha,
             'scGate_archive_root': sg.relative_to(root).as_posix(),
             'member_sha256': {}, 'verified_count_csv_sha256': {}, 'portable_sha256': {},
             'quantity': 'Unsmoothed rank sensitivity, held-out positive signatures',
             'representation': 'int16 midranks times two, one column per marker occurrence. '
                               'Lengths delimit signatures in class catalogue order.'}
    arrays = {}
    with ZipFile(sg / 'results/archived_files.zip') as results, \
            ZipFile(sg / 'markers/archived_files.zip') as markers, tarfile.open(hist) as tar:
        def read_sg(member, archive=results):
            filename = ('markers/' if archive is markers else 'results/') + member
            data = archive.read(member)
            digest = sha(data)
            assert checks[filename] == digest, filename
            audit['member_sha256']['scGate/' + filename] = digest
            return data

        def read_adapter(name, member):
            filename = 'batch_formal_99/real/scDesign3/data/1.0/' + name + '/' + member
            data = tar.extractfile(filename).read()
            audit['member_sha256']['scCATCH/' + filename] = sha(data)
            return data

        for ds, key in KEYS.items():
            base = f'default99/datasets/{key}/'
            catalogue = frame(read_sg(base + 'class_catalogue.csv'))
            manifest = json.loads(read_adapter(ds, 'adapter_manifest.json'))
            signature_prefix = 'shared_MAST_top20/panels/existing_primary_protocol/' + key.split('_')[1]
            sig, = [s for s in markers.namelist() if s.startswith(signature_prefix)
                    and s.endswith('/signature.json')]
            source = json.loads(read_sg(sig, markers))['input_source_sha256']
            for column in ['counts_matrix', 'cell_metadata']:
                assert manifest['input_sha256'][column].lower() == source[column + '.csv']
            genes = read_adapter(ds, 'adapter/genes.tsv').decode().splitlines()
            ids = read_adapter(ds, 'adapter/cells.tsv').decode().splitlines()
            id_index = {x:i for i, x in enumerate(ids)}
            feature_index = {x.upper().replace('_', '-'):i for i, x in enumerate(genes)}
            assert len(feature_index) == len(genes) == N_FEATURES
            assert len(ids) == len(id_index) and set(ids) == set(cells.loc[cells.dataset == ds, 'cell_id'])
            expected = source['counts_matrix.csv']
            X = count_matrix(read_adapter(ds, 'adapter/expression_gene_by_cell.mtx.gz'),
                             genes, ids, expected)
            audit['verified_count_csv_sha256'][ds] = expected
            detected = np.count_nonzero(X, axis=0)
            arrays[ds + '_classes'] = catalogue.cell_type.to_numpy(dtype=str)
            for i in range(1, 6):
                tag, block = f'{ds}_{i}_', base + f'fold_{i}/'
                test = cells.loc[(cells.dataset == ds) & (cells.fold == i), 'cell_id'].tolist()
                md = frame(gzip.decompress(read_sg(block + 'native_metadata.csv.gz')))
                assert md.marker_fold.eq(i).all() and set(md.cell_id) == set(test)
                md = md.set_index('cell_id', verify_integrity=True).loc[test]
                ix = [id_index[x] for x in test]
                assert np.median(np.delete(detected, ix)) == folds.at[(ds, i), 'median_detected']
                models = frame(read_sg(block + 'models.csv', markers))
                assert models.levels.eq('level1').all() and models.use_as.eq('positive').all()
                models = models.set_index('model_id', verify_integrity=True).loc[catalogue.model_id]
                groups = [v.split(';') for v in models.signature]
                assert all(len(set(g)) == len(g) and 0 < len(g) <= 20 for g in groups)
                features = [g for group in groups for g in group]
                cols = [feature_index[g.upper().replace('_', '-')] for g in features]
                ranks = rankdata(-X[:, ix].T, axis=1, method='average')
                arrays[tag + 'rank2'] = (2 * ranks[:, cols]).astype(np.int16)
                arrays[tag + 'lengths'] = np.array(list(map(len, groups)), dtype=np.int16)
                arrays[tag + 'features'] = np.asarray(features)
                arrays[tag + 'cell_id'] = np.asarray(test)
                arrays[tag + 'native'] = md[[v + '_UCell' for v in models.name]].to_numpy(float)
            print(ds, 'count matrix matched archived SHA-256, markers and test folds matched.')
    np.savez_compressed(NPZ, **arrays)
    for path in [NPZ, INPUT / 'outcomes.csv.gz', INPUT / 'folds.csv']:
        audit['portable_sha256'][path.name] = sha(path.read_bytes())
    PROVENANCE.write_text(json.dumps(audit, indent=2, ensure_ascii=False), encoding='utf8')


def score_parts(rank2, sizes, cap):
    """Return integer numerator and denominator for exact threshold comparisons."""
    assert 0 < sizes.min() <= sizes.max() <= cap
    start = np.r_[0, sizes.cumsum()[:-1]]
    denominator = sizes * (2 * cap - sizes - 1)
    numerator = np.add.reduceat(np.maximum(2 * cap - rank2, 0), start, axis=1, dtype=np.int64)
    return numerator, denominator


def run(cells, folds):
    audit = json.loads(PROVENANCE.read_text(encoding='utf8'))
    for filename, expected in audit['portable_sha256'].items():
        assert sha((INPUT / filename).read_bytes()) == expected, filename
    validation, rows = [], []
    with np.load(NPZ, allow_pickle=False) as inp:
        for ds in KEYS:
            labels = pd.Index(inp[ds + '_classes'])
            bits = 1 << np.arange(len(labels))
            truth, panels = [], []
            for i in range(1, 6):
                tag = f'{ds}_{i}_'
                block = cells[(cells.dataset == ds) & (cells.fold == i)]
                assert np.array_equal(block.cell_id.to_numpy(), inp[tag + 'cell_id'])
                ranks = inp[tag + 'rank2']
                sizes = inp[tag + 'lengths'].astype(np.int64)
                assert ranks.shape == (len(block), sizes.sum()) and len(sizes) == len(labels)
                assert len(block)==folds.at[(ds,i),'n_test'] and labels.is_unique
                assert ranks.min() >= 2 and ranks.max() <= 2 * N_FEATURES
                native = inp[tag + 'native']
                assert native.shape==(len(block),len(labels)) and np.isfinite(native).all()
                a, b = score_parts(ranks, sizes, N_FEATURES)
                x, y = score_parts(ranks, sizes, 1500)
                error = np.abs(a / b - native)
                unbounded_error = np.abs(x / y - native)
                assert error.max() < 1e-12 and (unbounded_error > 1e-12).all()
                assert (native > .2).all()
                matched = block.matched.to_numpy(bool)
                assert matched.sum() == folds.at[(ds, i), 'n_matched']
                validation.append(dict(dataset=ds, fold=i, n_test=len(block), n_matched=int(matched.sum()),
                    scores=native.size, requested_maxRank=1500, effective_cap=N_FEATURES,
                    max_abs_error=error.max(), n_mismatch_gt_1e_12=int((error > 1e-12).sum()),
                    no_cap_max_abs_error=unbounded_error.max(),
                    no_cap_mismatch_gt_1e_12=int((unbounded_error > 1e-12).sum())))
                truth.extend(labels.get_indexer(block.loc[matched, 'reference']))
                panels.append((ranks[matched], sizes, int(folds.at[(ds, i), 'adapted_maxRank'])))
            truth = np.asarray(truth)
            assert (truth >= 0).all()
            for request in CAPS:
                effective = [a if request == 'adaptive' else min(request, N_FEATURES)
                             for _, _, a in panels]
                parts = [score_parts(r, size, cap)
                         for (r, size, _), cap in zip(panels, effective)]
                for tick in range(1, 10):
                    active = np.vstack([10 * a > tick * b for a, b in parts])
                    count = active.sum(axis=1)
                    code = active @ bits
                    flags = dict(all_active=count == len(labels), unique=count == 1,
                                 none=count == 0, multi=count > 1, overall_correct=code == bits[truth])
                    row = dict(dataset=ds, maxRank=str(request), effective_min=min(effective),
                               effective_max=max(effective), threshold=tick / 10, n=len(truth),
                               **{k: v.mean() for k, v in flags.items()},
                               ari=adjusted_rand_score(truth, code), patterns=len(np.unique(code)),
                               **{'n_' + k: int(v.sum()) for k, v in flags.items()})
                    if request in (1000, 1500) and tick == 2:
                        assert row['all_active'] == 1 and row['ari'] == 0
                    rows.append(row)
    check, scan = pd.DataFrame(validation), pd.DataFrame(rows)
    assert len(check) == 20 and check.scores.sum() == 254799
    assert len(scan) == len(KEYS) * len(CAPS) * 9
    assert not scan.duplicated(['dataset','maxRank','threshold']).any()
    assert scan.groupby('dataset').n.nunique().eq(1).all()
    assert scan.groupby('dataset').n.first().sum()==5006
    TABLES.mkdir(exist_ok=True)
    check.to_csv(TABLES / 'rank_validation.csv', index=False, lineterminator='\n')
    scan.to_csv(TABLES / 'rank_check.csv', index=False, lineterminator='\n')
    print('Verified', check.scores.sum(), 'archived scores. Maximum absolute error',
          check.max_abs_error.max(), 'across 20 folds. Wrote', len(scan), 'unsmoothed sensitivity rows.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--extract', action='store_true', help='First build rank inputs from local benchmark')
    parser.add_argument('root', nargs='?', type=Path, default=HERE.parent, help='Benchmark project root')
    args = parser.parse_args()
    cells = pd.read_csv(INPUT / 'outcomes.csv.gz', keep_default_na=False, dtype={'cell_id': str})
    folds = pd.read_csv(INPUT / 'folds.csv').set_index(['dataset', 'fold'], verify_integrity=True)
    assert cells.matched.dtype == bool and not cells.duplicated(['dataset', 'cell_id']).any()
    if args.extract:
        extract(args.root.resolve(), cells, folds)
    run(cells, folds)
