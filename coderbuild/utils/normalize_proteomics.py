"""Put proteomics on the same scale for every dataset (issue #533).

Starting from the log2 values each source provides (ratios to a reference,
abundances or intensities), every proteomics dataset is normalized the same
way:

1. Protein: subtract log2(mean(2**x)) over all samples of the protein, the log2
   of its mean abundance. This stands in for a pooled reference sample, as used
   in reference-channel (TMT) designs.
2. Sample: subtract each sample's median over its proteins.

Afterwards every sample's median is 0. Missing values stay missing and are
ignored by both steps.

Run the protein step on all the samples the source provides and the sample step
on the rows that are kept, as the builders do.
"""

import numpy as np
import pandas as pd


def center_proteins(values, proteins):
    """Subtract log2(mean(2**x)) within each protein.

    values, proteins: equal-length sequences (one entry per protein and sample).
    """
    values = pd.Series(pd.to_numeric(np.asarray(values)), dtype=float)
    keys = np.asarray(proteins)
    mean_abundance = (2.0 ** values).groupby(keys).transform('mean')
    return (values - np.log2(mean_abundance)).to_numpy()


def center_samples(values, samples):
    """Subtract each sample's median."""
    values = pd.Series(pd.to_numeric(np.asarray(values)), dtype=float)
    keys = np.asarray(samples)
    return (values - values.groupby(keys).transform('median')).to_numpy()


def normalize_proteomics(df, value_col='proteomics', protein_col='entrez_id',
                         sample_col='improve_sample_id'):
    """Run both steps on a long table with one row per protein and sample."""
    out = df.copy()
    out[value_col] = center_samples(
        center_proteins(out[value_col], out[protein_col]), out[sample_col])
    return out
