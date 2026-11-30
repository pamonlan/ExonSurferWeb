"""
Shared helpers for qPCR relative quantification.
"""

import pandas as pd


def _stars(pvalue):
    """
    Map a p-value to conventional significance stars.

    Args:
        pvalue (float): Statistical p-value.

    Returns:
        str: '***', '**', '*', or 'ns'.
    """
    if pvalue < 0.001:
        return "***"
    if pvalue < 0.01:
        return "**"
    if pvalue < 0.05:
        return "*"
    return "ns"


def _direction_label(expr, pvalue):
    """
    Classify an expression ratio as UP, DOWN, or ns at alpha = 0.05.

    Args:
        expr (float): Relative expression ratio.
        pvalue (float): Statistical p-value.

    Returns:
        str: 'UP', 'DOWN', or 'ns'.
    """
    if pvalue < 0.05 and expr > 1.0:
        return "UP"
    if pvalue < 0.05 and expr < 1.0:
        return "DOWN"
    return "ns"


def average_technical_replicates(df, rep_col, group_col, ct_cols, extra_groupby=None):
    """
    Collapse technical replicates into one mean Ct row per biological replicate.

    Args:
        df (pd.DataFrame): Input dataframe containing raw Ct values.
        rep_col (str): Column identifying biological replicates.
        group_col (str): Column identifying experimental groups.
        ct_cols (list of str): Ct columns to average.
        extra_groupby (list of str, optional): Additional grouping columns (e.g. ['Day']).

    Returns:
        pd.DataFrame: Averaged dataframe with one row per biological replicate.
    """
    groupby_cols = [rep_col, group_col] + (extra_groupby or [])
    df_sub = df[groupby_cols + ct_cols].copy()
    return df_sub.groupby(groupby_cols, as_index=False)[ct_cols].mean()
