"""
Tests for the shared proteomics normalization (issue #533).

Every proteomics dataset is centered the same way: each protein on the log2 of
its mean abundance over all samples, then each sample on its median.
"""
import os
import sys

import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, 'coderbuild', 'utils'))

from normalize_proteomics import (  # noqa: E402
    center_proteins, center_samples, normalize_proteomics)


def _table():
    # 3 proteins x 4 samples of log2 values, with protein and sample offsets
    rng = np.random.default_rng(0)
    rows = []
    for p, p_off in zip([1, 2, 3], [20.0, 15.0, 25.0]):
        for s, s_off in zip([10, 11, 12, 13], [0.0, 0.5, -0.3, 1.2]):
            rows.append({'entrez_id': p, 'improve_sample_id': s,
                         'proteomics': p_off + s_off + rng.normal(0, 0.2)})
    return pd.DataFrame(rows)


def test_every_sample_median_is_zero():
    out = normalize_proteomics(_table())
    medians = out.groupby('improve_sample_id')['proteomics'].median()
    assert np.allclose(medians, 0)


def test_protein_step_centers_mean_abundance():
    df = _table()
    step1 = pd.Series(center_proteins(df['proteomics'], df['entrez_id']))
    mean_abundance = np.log2((2.0 ** step1).groupby(df['entrez_id']).mean())
    assert np.allclose(mean_abundance, 0)


def test_protein_offsets_are_removed():
    # the same data shifted by a constant per protein normalizes to the same
    # values (a per-sample shift does not cancel exactly, because the protein
    # step averages on the linear scale)
    df = _table()
    shifted = df.copy()
    shifted['proteomics'] += shifted['entrez_id'] * 3.0
    a = normalize_proteomics(df)['proteomics']
    b = normalize_proteomics(shifted)['proteomics']
    assert np.allclose(a, b)


def test_missing_values_stay_missing_and_are_ignored():
    df = _table()
    df.loc[0, 'proteomics'] = np.nan
    out = normalize_proteomics(df)
    assert np.isnan(out.loc[0, 'proteomics'])
    assert out['proteomics'].notna().sum() == len(df) - 1
    rest = center_samples(df['proteomics'].fillna(0), df['improve_sample_id'])
    assert np.isfinite(rest).all()


def test_other_columns_and_rows_are_unchanged():
    df = _table().assign(source='src', study='st')
    out = normalize_proteomics(df)
    assert list(out.columns) == list(df.columns)
    assert out[['entrez_id', 'improve_sample_id', 'source', 'study']].equals(
        df[['entrez_id', 'improve_sample_id', 'source', 'study']])
