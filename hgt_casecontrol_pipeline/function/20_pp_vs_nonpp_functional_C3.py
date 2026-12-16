#!/usr/bin/env python3
import os
import sys
import argparse
from math import erfc, sqrt
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ko_categories import classify, CATEGORIES

EPS = 1e-12


def load_long(path, name):
    d = pd.read_csv(path, sep='\t', dtype={'sample': str, 'feature': str})
    need = {'sample', 'feature', 'value'}
    if not need.issubset(d.columns):
        raise ValueError(f'{path} 缺少列 {need - set(d.columns)}')
    d = d[['sample', 'feature', 'value']].copy()
    d['sample'] = d['sample'].str.strip()
    d['feature'] = d['feature'].str.strip()
    d['value'] = pd.to_numeric(d['value'], errors='raise')
    if not np.isfinite(d['value']).all() or (d['value'] < 0).any():
        raise ValueError(f'{path} 存在非有限或负的相对比例')
    d = d.groupby(['sample', 'feature'], as_index=False)['value'].sum()
    return d.rename(columns={'value': name})


def mw_greater(x, y):
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    n1, n2 = len(x), len(y)
    if not n1 or not n2:
        return np.nan, 1.0
    vals = np.r_[x, y]
    ranks = pd.Series(vals).rank().to_numpy()
    u = ranks[:n1].sum() - n1 * (n1+1) / 2
    au = u / (n1*n2)
    n = n1+n2
    _, counts = np.unique(vals, return_counts=True)
    tie = (counts.astype(float)**3-counts).sum()
    var = n1*n2/12*((n+1)-tie/(n*(n-1)))
    if var <= 0:
        return au, 1.0
    z = (u-n1*n2/2) / sqrt(var)
    return au, 0.5*erfc(z/sqrt(2))


def bh(p):
    p = np.asarray(p,float)
    result = np.full(p.shape, np.nan)
    valid = np.flatnonzero(np.isfinite(p))
    if not len(valid):
        return result
    o = valid[np.argsort(p[valid], kind='mergesort')]
    q = p[o]*len(o)/(np.arange(len(o))+1)
    result[o] = np.clip(np.minimum.accumulate(q[::-1])[::-1],0,1)
    return result


def main():
    parser = argparse.ArgumentParser(description="C3 category log2FC and competitive MW test")
    parser.add_argument('--pp', required=True)
    parser.add_argument('--nonpp', required=True)
    parser.add_argument('--samples', required=True)
    parser.add_argument('--names', required=True)
    parser.add_argument('--min-prev', type=float, default=0.02)
    parser.add_argument('--mw-min-prev-both', type=float, default=0.01)
    parser.add_argument('--boot', type=int, default=0)
    parser.add_argument('--expected-samples', type=int, default=None)
    parser.add_argument('--outdir', default='ko_pp_vs_nonpp3_mw')
    args = parser.parse_args()
    if args.boot != 0:
        raise ValueError('Use --boot 0')
    if not (0 <= args.min_prev <= 1 and 0 <= args.mw_min_prev_both <= 1):
        raise ValueError('Prevalence thresholds must be between 0 and 1')
    meta = pd.read_csv(args.samples, sep='\t', dtype=str)
    samples = meta['sample'].str.strip()
    if samples.isna().any() or samples.eq('').any() or samples.duplicated().any():
        raise ValueError('Missing or duplicate sample IDs')
    sample_count = len(samples)
    if sample_count == 0:
        raise ValueError('Empty sample manifest')
    if args.expected_samples is not None and sample_count != args.expected_samples:
        raise ValueError('Unexpected sample count')
    pp = load_long(args.pp, 'pp')
    nonpp = load_long(args.nonpp, 'nonpp')
    data = pp.merge(nonpp, on=['sample', 'feature'], how='outer')
    data[['pp', 'nonpp']] = data[['pp', 'nonpp']].fillna(0.0)
    if set(samples) - set(data['sample']):
        raise ValueError('Some manifest samples have no KO records in either pool')
    data = data[data['sample'].isin(samples)].copy()
    names = {}
    with open(args.names, encoding='utf-8', errors='ignore') as stream:
        for line in stream:
            cells = line.rstrip('\n').split('\t')
            if len(cells) > 1 and cells[0].strip():
                names[cells[0].strip()] = cells[1].strip()
    if not names:
        raise ValueError('Empty KO name mapping')
    totals = data.groupby('feature', sort=False).agg(
        sum_pp=('pp', 'sum'), sum_nonpp=('nonpp', 'sum'),
        n_pp=('pp', lambda x: int((x > 0).sum())),
        n_nonpp=('nonpp', lambda x: int((x > 0).sum())))
    totals['prev_pp'] = totals['n_pp'] / sample_count
    totals['prev_nonpp'] = totals['n_nonpp'] / sample_count
    keep = ((totals[['prev_pp', 'prev_nonpp']].max(axis=1) >= args.min_prev)
            & (totals['prev_pp'] >= args.mw_min_prev_both)
            & (totals['prev_nonpp'] >= args.mw_min_prev_both))
    features = totals.loc[keep].copy()
    if len(features) < 2:
        raise ValueError('Fewer than two candidate KOs')
    features['mean_pp'] = features['sum_pp'] / sample_count
    features['mean_nonpp'] = features['sum_nonpp'] / sample_count
    features['fold'] = (features['mean_pp'] + EPS) / (features['mean_nonpp'] + EPS)
    features['log2fold'] = np.log2(features['fold'].clip(lower=EPS))
    features['category'] = [classify(names.get(k, k)) for k in features.index]
    rows = []
    for category in CATEGORIES:
        member = features['category'].eq(category)
        if not member.any():
            continue
        values = features.loc[member, 'log2fold'].to_numpy(float)
        background = features.loc[~member, 'log2fold'].to_numpy(float)
        if len(background):
            auc_value, p_hi = mw_greater(values, background)
            _, p_lo = mw_greater(background, values)
            p_two = min(1.0, 2 * min(p_hi, p_lo))
        else:
            auc_value = p_two = np.nan
        mean_pp = features.loc[member, 'mean_pp'].sum()
        mean_nonpp = features.loc[member, 'mean_nonpp'].sum()
        rows.append(dict(category=category,
                         log2fc_cat=np.log2((mean_pp + EPS) / (mean_nonpp + EPS)),
                         auc_fold=auc_value, p_rank_two=p_two))
    result = pd.DataFrame(rows)
    result['padj_main'] = bh(result['p_rank_two'])
    category_names_en = dict(zip(CATEGORIES, [
        'Mobile genetic elements',
        'Defence systems',
        'Antibiotic resistance',
        'Colonization / adhesion',
        'Virulence / toxin secretion',
        'DNA dynamics / replication / repair',
        'Transport',
        'Signal transduction',
        'Translation / ribosome',
        'Motility / sporulation',
        'Metabolic enzymes',
        'Other / uncharacterised',
    ]))
    result.insert(1, 'category_en', result['category'].map(category_names_en))
    if result['category_en'].isna().any():
        raise ValueError('Missing English category label')
    result = result.sort_values(['p_rank_two', 'category'])
    os.makedirs(args.outdir, exist_ok=True)
    output = os.path.join(args.outdir, 'pp_vs_nonpp_categories.tsv')
    result.to_csv(output, sep='\t', index=False, float_format='%.15g')
    print(f'Samples={sample_count}; candidate KOs={len(features)}; categories={len(result)}')
    print(result.to_string(index=False))
    print(f'Output: {output}')


if __name__ == '__main__':
    main()