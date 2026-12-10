#!/usr/bin/env python3
"""Local RNA QC replay. See README before running."""
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
from contextlib import redirect_stderr, redirect_stdout

sys.dont_write_bytecode = True
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
H5 = 'GSE278692_HNSCC_CD8TIL_AData.h5ad'
META = 'GSE278692_HNSCC_CD8TIL_metadata.csv.gz'
RDS = 'GSE278692_HNSCC_CD8TIL_RNACounts.rds.gz'
PAIRED = 'paired_by_donor.csv'
SUMMARY = 'feature_summary.json'
TOL = 1e-12


class AuditError(Exception):
    pass


def need(condition, message):
    if not condition:
        raise AuditError(message)


def read_json(path):
    with path.open(encoding='utf-8') as f:
        return json.load(f)


def check_inputs(data):
    hashes = read_json(ROOT / 'manifest.json')['checked_inputs_sha256']
    need(isinstance(hashes, dict) and set(hashes) == {H5, META, RDS},
         'Manifest must specify exactly the three RNA audit inputs.')
    for name in (H5, META, RDS):
        digest = hashes[name]
        need(isinstance(digest, str) and re.fullmatch('[0-9a-fA-F]{64}', digest),
             'Invalid SHA-256 in manifest: ' + name)
        p = data / name
        need(p.is_file(), 'Missing input: ' + name)
        h = hashlib.sha256()
        with p.open('rb') as f:
            for chunk in iter(lambda: f.read(1024 * 1024), b''):
                h.update(chunk)
        need(h.hexdigest() == digest.lower(), 'Input hash mismatch: ' + name)


def check_destination(out):
    need(not out.is_symlink(), 'Output directory must not be a symlink.')
    if out.exists():
        need(out.is_dir() and not any(out.iterdir()), 'Output directory must be new or empty.')


def private_metadata(data, target):
    # Use the complete metadata row set, not the H5AD-intersection cell list.
    key = 'Unnamed: 0'  # pandas name for the empty first CSV header
    m = pd.read_csv(data / META, usecols=[key, 'patient', 'nCount_RNA'],
                    dtype={key: str, 'patient': str}, keep_default_na=False,
                    encoding='utf-8')
    need(m[key].is_unique and m[key].str.strip().ne('').all(), 'Invalid full metadata barcode key.')
    need(m.patient.str.strip().ne('').all(), 'Missing patient key.')
    labels = {p: 'D' + str(i) for i, p in enumerate(sorted(set(m.patient)), 1)}
    need(len(labels) == 6, 'Unexpected donor count.')
    totals = pd.to_numeric(m['nCount_RNA'], errors='raise').to_numpy()
    need(np.isfinite(totals).all() and (totals > 0).all() and
         (totals == np.floor(totals)).all(), 'Invalid recorded RNA total.')
    full = pd.DataFrame({'barcode': m[key], 'donor': m.patient.map(labels), 'nCount_RNA': totals})
    full.to_csv(target, index=False, encoding='utf-8')
    return {d: int(n) for d, n in full.donor.value_counts().items()}


def run_r(rscript, script, args, work, env):
    cmd = [rscript, '--vanilla', str(ROOT / script)] + [str(p) for p in args]
    result = subprocess.run(cmd, cwd=work, env=env, stdin=subprocess.DEVNULL,
                            stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=False)
    need(result.returncode == 0, script + ' failed; private process output not reproduced.')


def csv_rows(path):
    with path.open(encoding='utf-8-sig', newline='') as f:
        return list(csv.reader(f))


def check_paired(path, donors):
    # Compare every field, without depending on CSV quoting, EOLs or donor row order.
    ref = csv_rows(ROOT / 'expected' / PAIRED)
    rows = csv_rows(path)
    need(len(rows) == len(ref) == len(donors) + 2 and rows[0] == ref[0],
         'Paired aggregate dimensions or header differ.')
    need(all(len(r) == len(rows[0]) for r in rows[1:]), 'Malformed paired aggregate.')
    need(sorted(rows[1:]) == sorted(ref[1:]), 'Paired aggregate differs from reference.')
    labels = set(donors) | {'ALL'}
    need(any({r[j] for r in rows[1:]} == labels for j in range(len(rows[0]))),
         'Expected six pseudonymous donor rows and ALL.')


def feature_metrics(feature_file, mean_file, sample_file, donor_sizes):
    names = feature_file.read_text(encoding='utf-8').splitlines()
    need(len(names) == len(set(names)) == 256 and all(n.strip() for n in names),
         'Expected 256 distinct frozen input names.')
    means = pd.read_csv(mean_file, keep_default_na=False, encoding='utf-8')
    need(set(means.columns) == {'donor', 'cells', 'feature', 'mean_log1p_CP10k'},
         'Unexpected donor means schema.')
    found = set(means.feature)
    need(found <= set(names) and len(found) == 254, 'Unexpected measured input set.')
    need(set(means.donor) == set(donor_sizes) and len(donor_sizes) == 6,
         'Donor groups differ between metadata and R output.')
    need(np.isfinite(means.mean_log1p_CP10k.to_numpy()).all(), 'Nonfinite donor mean.')
    sizes = []
    for donor, group in means.groupby('donor'):
        need(len(group) == len(found) and set(group.feature) == found,
             'Incomplete or duplicated donor/feature result.')
        need(group.cells.eq(donor_sizes[donor]).all(), 'Donor cell count mismatch.')
        sizes.append(int(group.cells.iloc[0]))
    # This function is reached only after features.R exits successfully. Its idx
    # tests establish a bijection and its equality test covers every RDS column.
    full_cells = sum(sizes)
    full_matches = full_cells
    need(full_cells == 12677, 'Unexpected verified full-matrix denominator.')

    v = pd.read_csv(sample_file, encoding='utf-8')  # default pandas floating-point parser
    need(list(v.columns) == ['count', 'denominator', 'R_feature'], 'Unexpected sample schema.')
    # features.R emits one block of all found features per selected column.
    sample_cells, rem = divmod(len(v), len(found))
    need(rem == 0 and sample_cells == sum(min(10, n) for n in sizes) == 60 and len(v) == 15240,
         'Unexpected feature sample size.')
    need((v.denominator > 0).all() and (v['count'] >= 0).all() and
         np.isfinite(v.to_numpy()).all(), 'Invalid numeric feature sample.')
    check = np.log1p(v['count'].to_numpy()*10000/v.denominator.to_numpy())
    delta = float(np.max(np.abs(check-v.R_feature)))
    need(math.isfinite(delta) and delta <= TOL, 'Sampled normalization exceeds tolerance.')
    return dict(full_matrix_cells=full_cells, full_matrix_matches=full_matches,
                donors=len(sizes), requested_inputs=len(names), measured_inputs=len(found),
                sampled_cells=sample_cells, sampled_feature_values=len(v),
                max_abs_log1p_difference=delta)


# The reference supplies field labels, never measurements. Accept equivalent
# flat metric labels; fail closed rather than copying an unrecognized result.
ALIASES = {
    'full_matrix_cells': ('full_matrix_cells',),
    'full_matrix_matches': ('full_matrix_matches',),
    'donors': ('donors', 'n_donors', 'donor_count'),
    'requested_inputs': ('requested_inputs', 'requested_features', 'features_requested', 'input_features'),
    'measured_inputs': ('measured_inputs', 'measured_features', 'found_features', 'features_found', 'features_measured'),
    'sampled_cells': ('sampled_cells', 'sample_cells', 'cells_sampled'),
    'sampled_feature_values': ('sampled_feature_values', 'sampled_values', 'sample_values', 'feature_values', 'feature_values_compared', 'sample_feature_values'),
    'max_abs_log1p_difference': ('max_abs_log1p_difference', 'max_abs_log1p_diff', 'max_abs_difference', 'max_abs_diff', 'max_absolute_difference', 'maximum_absolute_difference', 'max_abs_feature_difference', 'max_abs_feature_diff', 'max_abs_error'),
}


def checked_summary(actual):
    ref = read_json(ROOT / 'expected' / SUMMARY)
    need(isinstance(ref, dict) and ref, 'Expected a flat numeric feature summary reference.')
    lookup = {s: metric for metric, names in ALIASES.items() for s in names}
    result = {}
    compared = set()
    for label, expected in ref.items():
        metric = lookup.get(label.lower())
        need(metric is not None, 'Unrecognized reference metric; inspect the feature summary schema.')
        need(type(expected) in (int, float) and math.isfinite(expected), 'Invalid feature reference value.')
        value = actual[metric]
        if metric == 'max_abs_log1p_difference':
            need(0 <= expected <= TOL and abs(value - expected) <= TOL,
                 'Feature difference disagrees with reference tolerance.')
        else:
            need(value == expected, 'Feature summary mismatch: ' + metric)
        result[label] = value
        compared.add(metric)
    need({'measured_inputs', 'sampled_feature_values', 'max_abs_log1p_difference'} <= compared,
         'Reference does not cover the feature spot check.')
    for metric in ('full_matrix_cells', 'full_matrix_matches'):
        result[metric] = actual[metric]
    return result


def publish_local(work, out):
    check_destination(out)
    out.mkdir(mode=0o700, parents=True, exist_ok=True)
    check_destination(out)
    created = []
    try:
        for name in (PAIRED, SUMMARY):
            target = out / name
            with (work / name).open('rb') as src, target.open('xb') as dst:
                created.append(target)
                shutil.copyfileobj(src, dst)
    except BaseException:
        for target in reversed(created):
            target.unlink()
        raise


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data-dir', required=True, type=Path)
    parser.add_argument('--output-dir', required=True, type=Path)
    args = parser.parse_args()
    os.umask(0o077)
    data = args.data_dir.expanduser().resolve(strict=True)
    out = args.output_dir.expanduser().absolute()
    check_destination(out)
    need(data.is_dir(), 'Data directory not found.')
    for name in ('prepare_inputs.py', 'reconcile.R', 'features.R', 'features.txt',
                 'manifest.json', 'expected/' + PAIRED, 'expected/' + SUMMARY):
        need((ROOT / name).is_file(), 'Missing repository file: ' + name)
    rscript = shutil.which('Rscript')
    need(rscript is not None, 'Rscript is required on PATH.')
    rscript = str(Path(rscript).resolve())
    check_inputs(data)
    from prepare_inputs import prepare
    with tempfile.TemporaryDirectory(prefix='rna-audit-') as folder:
        work = Path(folder).resolve()
        scratch = work / 'r-tmp'
        scratch.mkdir(mode=0o700)
        env = dict(os.environ, TMPDIR=str(scratch), TMP=str(scratch), TEMP=str(scratch))
        with open(os.devnull, 'w', encoding='utf-8') as quiet, redirect_stdout(quiet), redirect_stderr(quiet):
            prepare(data, work)
        cells, genes = work / 'cells.tsv', work / 'genes.txt'
        need(cells.is_file() and genes.is_file(), 'RNA input adapter did not produce both inputs.')
        run_r(rscript, 'reconcile.R', [data / RDS, cells, genes, work / PAIRED], work, env)
        meta = work / 'full_meta.csv'
        donors = private_metadata(data, meta)
        check_paired(work / PAIRED, donors)
        features = ROOT / 'features.txt'
        means, sample = work / 'means.csv', work / 'numeric_sample.csv'
        run_r(rscript, 'features.R', [data / RDS, meta, features, means, sample], work, env)
        actual = feature_metrics(features, means, sample, donors)
        summary = checked_summary(actual)
        (work / SUMMARY).write_text(json.dumps(summary, indent=2, allow_nan=False) + '\n', encoding='utf-8')
        publish_local(work, out)
    print('RNA audit passed. Wrote paired_by_donor.csv and feature_summary.json.')


if __name__ == '__main__':
    try:
        main()
    except AuditError as exc:
        sys.exit('RNA audit stopped: ' + str(exc))
    except Exception as exc:
        # Parser/library exceptions may contain input values: report type only.
        sys.exit('RNA audit stopped (' + type(exc).__name__ + '). Check inputs, dependencies, permissions and scratch space.')
