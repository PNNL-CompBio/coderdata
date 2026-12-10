"""Proteomics normalization steps.

- center_samples: subtracts the sample median, so every sample's median is 0.
  Used for the CCLE-based datasets, GDSC, CPTAC and BeatAML (MPNST does the same in R).
- center_proteins: subtracts the protein mean with x - log2(mean(2^x)) over all samples.
  Used for CPTAC only, since its values are log2 abundances, not ratios to a reference sample.
- normalize_proteomics: runs both, the protein mean first and then the sample median (CPTAC).

Missing values stay missing and are skipped by both steps.
Run the sample step on the rows that are kept.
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
