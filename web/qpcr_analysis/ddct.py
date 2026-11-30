"""
Classical 2^-ΔΔCt relative quantification (Livak & Schmittgen, Methods 2001)
with two-sided Welch's t-test on ΔCt values.
"""

import pandas as pd
from scipy import stats

from .utils import _direction_label, _stars


def delta_delta_ct(df, genes, ref_genes, ref_group, group_col, efficiency=1.0):
    """
    Calculate relative gene expression using the classical 2^-ΔΔCt method
    (Livak & Schmittgen, 2001), assuming 100% PCR efficiency (efficiency=1.0 -> base 2.0).
    When multiple reference genes are supplied, their mean Ct per sample is used
    (equivalent to geometric averaging of 2^-Ct).

    Args:
        df (pd.DataFrame): Dataframe with one row per biological replicate.
        genes (list of str): Target gene Ct columns.
        ref_genes (list of str or str): Housekeeping / reference gene Ct column(s).
        ref_group (str): Reference/control group name (denominator).
        group_col (str): Column containing group labels.
        efficiency (float): Amplification efficiency offset (default 1.0 = 100%).

    Returns:
        pd.DataFrame: Summary table with mean_expr, se_expr, lower, upper, pvalue, stars, direction, n.
    """
    if isinstance(ref_genes, str):
        ref_genes = [ref_genes]

    results = []
    ref_mask = df[group_col] == ref_group
    ref_ct_series = df[ref_genes].mean(axis=1)
    base = 1.0 + efficiency

    for gene in genes:
        # Step 1: ΔCt per sample (target − reference)
        dct = df[gene] - ref_ct_series
        ref_dct = dct[ref_mask].dropna()
        ref_mean_dct = ref_dct.mean()

        for group, grp_df in df.groupby(group_col):
            grp_dct = dct.loc[grp_df.index].dropna()
            # Step 2: ΔΔCt and SD on the ΔCt (log2) scale
            mean_ddct = grp_dct.mean() - ref_mean_dct
            error = float(grp_dct.std()) if len(grp_dct) > 1 else 0.0

            # Step 3: Fold change and asymmetric dispersion bounds 2^-(ΔΔCt ± SD)
            expr = float(base ** (-mean_ddct))
            lower = float(base ** (-(mean_ddct + error)))
            upper = float(base ** (-(mean_ddct - error)))

            # Step 4: Two-sided Welch's t-test on ΔCt values
            if group == ref_group or len(grp_dct) < 2 or len(ref_dct) < 2:
                pvalue = 1.0
            else:
                _, pvalue = stats.ttest_ind(grp_dct, ref_dct, equal_var=False)
                pvalue = 1.0 if pd.isna(pvalue) else float(pvalue)

            results.append({
                "gene": gene,
                "group": group,
                "mean_expr": expr,
                "median_expr": expr,
                "se_expr": error,
                "ci68_low": lower,
                "ci68_high": upper,
                "lower": lower,
                "upper": upper,
                "pvalue": pvalue,
                "stars": _stars(pvalue),
                "direction": "ref" if group == ref_group else _direction_label(expr, pvalue),
                "n": int(len(grp_dct)),
            })

    return pd.DataFrame(results)
