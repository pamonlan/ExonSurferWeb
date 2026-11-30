"""
Efficiency-corrected relative quantification (Pfaffl, NAR 2001; Pfaffl, Horgan &
Dempfle, NAR 2002; Vandesompele et al., Genome Biol 2002):
  - Step 1: Parse per-gene amplification efficiencies E (_resolve_efficiency)
  - Step 2: Point estimate with multi-reference geometric mean (_pfaffl_log2_ratio)
  - Step 3: Pairwise control–sample bootstrapping for Y & CIs (_bootstrap_ratio_distribution)
  - Step 4: Pair-wise fixed reallocation randomization test for P(H1) (_pairwise_randomization_pvalue)
  - Step 5: Reference-gene stability check across groups (_check_reference_stability)

Independent open-source implementation of the published mathematical equations.
"""

import math
import numpy as np
import pandas as pd
from scipy import stats

from .utils import _direction_label, _stars


def _resolve_efficiency(eff_map, gene):
    """
    Step 1: Look up and bound the PCR amplification factor E for a gene.

    Args:
        eff_map (dict): Mapping of gene name -> amplification factor E (2.0 = 100%).
        gene (str): Gene name.

    Returns:
        float: Amplification factor E bounded to [1.01, 2.50].
    """
    val = float(eff_map.get(gene, 2.0))
    return max(1.01, min(val, 2.5))


def _pfaffl_log2_ratio(c_goi, s_goi, c_refs, s_refs, log2_e_goi, log2_e_refs):
    """
    Step 2: Compute the Pfaffl (2001) expression ratio in log2 space with
    multi-reference geometric averaging (Vandesompele et al. 2002).

    Args:
        c_goi (np.ndarray): Control group Ct values for target gene.
        s_goi (np.ndarray): Sample group Ct values for target gene.
        c_refs (np.ndarray): Control group Ct matrix (n_ctrl x k_ref) for reference genes.
        s_refs (np.ndarray): Sample group Ct matrix (n_samp x k_ref) for reference genes.
        log2_e_goi (float): log2(E) for target gene.
        log2_e_refs (np.ndarray): log2(E) vector for reference genes.

    Returns:
        float: log2 relative expression ratio.
    """
    log2_num = (c_goi.mean() - s_goi.mean()) * log2_e_goi
    log2_den = float(np.mean((c_refs.mean(axis=0) - s_refs.mean(axis=0)) * log2_e_refs))
    return float(log2_num - log2_den)


def _bootstrap_ratio_distribution(c_goi, s_goi, c_refs, s_refs, log2_e_goi, log2_e_refs, n_iter, rng):
    """
    Step 3: Pairwise bootstrapping — draw n_iter random (control_j, sample_k)
    pairs (keeping GOI and REFs paired per replicate) to build the empirical
    ratio distribution Y and extract 68% CI (SE-equiv), 95% CI, and IQR quantiles.

    Args:
        c_goi, s_goi (np.ndarray): Target Ct arrays for control and sample groups.
        c_refs, s_refs (np.ndarray): Reference Ct matrices for control and sample groups.
        log2_e_goi (float): log2(E) for target gene.
        log2_e_refs (np.ndarray): log2(E) vector for reference genes.
        n_iter (int): Number of bootstrap draws.
        rng (np.random.Generator): Random number generator.

    Returns:
        dict: Quantiles of Y (min, ci95_low, ci68_low, q1, median, q3, ci68_high, ci95_high, max).
    """
    j_idx = rng.integers(0, len(c_goi), size=n_iter)
    k_idx = rng.integers(0, len(s_goi), size=n_iter)

    y_log2_num = (c_goi[j_idx] - s_goi[k_idx]) * log2_e_goi
    y_log2_den = np.mean((c_refs[j_idx] - s_refs[k_idx]) * log2_e_refs, axis=1)
    y_sorted = np.sort(2.0 ** (y_log2_num - y_log2_den))

    last = n_iter - 1
    return {
        "min": float(y_sorted[0]),
        "ci95_low": float(y_sorted[int(0.025 * last)]),
        "ci68_low": float(y_sorted[int(0.16 * last)]),
        "q1": float(y_sorted[int(0.25 * last)]),
        "median": float(y_sorted[n_iter // 2]),
        "q3": float(y_sorted[int(0.75 * last)]),
        "ci68_high": float(y_sorted[int(0.84 * last)]),
        "ci95_high": float(y_sorted[int(0.975 * last)]),
        "max": float(y_sorted[-1]),
    }


def _pairwise_randomization_pvalue(c_goi, s_goi, c_refs, s_refs, log2_e_goi, log2_e_refs, obs_log2_ratio, n_iter, rng):
    """
    Step 4: Pair-wise fixed reallocation randomization test (Pfaffl et al. 2002) —
    randomly reallocate intact (GOI, REFs) replicate rows between control and
    sample groups n_iter times and return the two-sided P(H1).

    Args:
        c_goi, s_goi (np.ndarray): Target Ct arrays for control and sample groups.
        c_refs, s_refs (np.ndarray): Reference Ct matrices for control and sample groups.
        log2_e_goi (float): log2(E) for target gene.
        log2_e_refs (np.ndarray): log2(E) vector for reference genes.
        obs_log2_ratio (float): Observed log2 expression ratio.
        n_iter (int): Number of random reallocations.
        rng (np.random.Generator): Random number generator.

    Returns:
        float: Two-sided randomization p-value P(H1).
    """
    nc, ns = len(c_goi), len(s_goi)
    if nc < 2 or ns < 2:
        return 1.0

    all_goi = np.concatenate([c_goi, s_goi])
    all_refs = np.vstack([c_refs, s_refs])
    n_tot = nc + ns

    rand_keys = rng.random((n_iter, n_tot))
    perm_idx = np.argpartition(rand_keys, nc, axis=1)
    c_part = perm_idx[:, :nc]
    s_part = perm_idx[:, nc:]

    p_goi_diff = all_goi[c_part].mean(axis=1) - all_goi[s_part].mean(axis=1)
    p_ref_diff = all_refs[c_part].mean(axis=1) - all_refs[s_part].mean(axis=1)
    p_log2_ratio = p_goi_diff * log2_e_goi - np.mean(p_ref_diff * log2_e_refs, axis=1)
    return float(np.mean(np.abs(p_log2_ratio) >= abs(obs_log2_ratio) - 1e-12))


def _check_reference_stability(df, ref_genes, ref_group, group_col):
    """
    Step 5: Flag any reference gene whose Ct shifts significantly (p < 0.05 or
    |ΔCt| >= 1.0) between control and a treatment group.

    Args:
        df (pd.DataFrame): Input dataframe with one row per biological replicate.
        ref_genes (list of str): Reference gene column names.
        ref_group (str): Reference/control group name.
        group_col (str): Column containing group labels.

    Returns:
        list of dict: Warnings for unstable reference genes.
    """
    warnings = []
    ctrl_df = df[df[group_col] == ref_group]
    for rg in ref_genes:
        c_vals = ctrl_df[rg].dropna().to_numpy(dtype=float)
        if len(c_vals) < 2:
            continue
        for group, grp_df in df.groupby(group_col):
            if group == ref_group:
                continue
            s_vals = grp_df[rg].dropna().to_numpy(dtype=float)
            if len(s_vals) < 2:
                continue
            delta_ct = float(s_vals.mean() - c_vals.mean())
            _, p_ref = stats.ttest_ind(s_vals, c_vals, equal_var=False)
            if not pd.isna(p_ref) and (float(p_ref) < 0.05 or abs(delta_ct) >= 1.0):
                warnings.append({
                    "ref_gene": rg,
                    "group": str(group),
                    "delta_ct": round(delta_ct, 2),
                    "pvalue": round(float(p_ref), 4),
                })
    return warnings


def pfaffl_randomization(df, genes, ref_genes, ref_group, group_col, efficiencies=None, n_iter=10000, seed=42):
    """
    Orchestrate Steps 1–5 of efficiency-corrected relative quantification
    (Pfaffl 2001/2002 + Vandesompele 2002 geometric mean + bootstrapping/randomization).

    Args:
        df (pd.DataFrame): Dataframe with one row per biological replicate.
        genes (list of str): Target gene Ct columns.
        ref_genes (list of str or str): Housekeeping / reference gene Ct column(s).
        ref_group (str): Reference/control group name.
        group_col (str): Column containing group labels.
        efficiencies (dict, optional): Per-gene amplification factor E (default 2.0).
        n_iter (int): Number of bootstrap/permutation iterations (default 10000).
        seed (int): Random seed for reproducibility (default 42).

    Returns:
        tuple: (results_df, boot_distributions, ref_warnings, low_n_warnings).
    """
    if isinstance(ref_genes, str):
        ref_genes = [ref_genes]
    eff_map = efficiencies or {}
    rng = np.random.default_rng(seed)
    n_iter = int(max(1000, min(n_iter, 20000)))

    # Step 1: Resolve efficiencies for all reference genes
    log2_e_refs = np.log2([_resolve_efficiency(eff_map, rg) for rg in ref_genes])
    ctrl_df = df[df[group_col] == ref_group]

    results = []
    boot_distributions = {}

    for gene in genes:
        log2_e_goi = float(np.log2(_resolve_efficiency(eff_map, gene)))
        req_cols = [gene] + ref_genes
        c_sub = ctrl_df[req_cols].dropna()
        c_goi = c_sub[gene].to_numpy(dtype=float)
        c_refs = c_sub[ref_genes].to_numpy(dtype=float)

        for group, grp_df in df.groupby(group_col):
            s_sub = grp_df[req_cols].dropna()
            s_goi = s_sub[gene].to_numpy(dtype=float)
            s_refs = s_sub[ref_genes].to_numpy(dtype=float)
            if len(c_goi) == 0 or len(s_goi) == 0:
                continue

            if group == ref_group:
                results.append({
                    "gene": gene, "group": group, "mean_expr": 1.0, "median_expr": 1.0,
                    "se_expr": 0.0, "ci68_low": 1.0, "ci68_high": 1.0,
                    "lower": 1.0, "upper": 1.0, "pvalue": 1.0,
                    "stars": "ns", "direction": "ref", "n": int(len(s_goi)),
                })
                boot_distributions[(gene, group)] = {
                    "min": 1.0, "q1": 1.0, "median": 1.0, "q3": 1.0, "max": 1.0,
                }
                continue

            # Step 2: Point estimate
            obs_log2 = _pfaffl_log2_ratio(c_goi, s_goi, c_refs, s_refs, log2_e_goi, log2_e_refs)
            expr = float(2.0 ** obs_log2)

            # Step 3: Empirical confidence intervals & boxplot quantiles
            dist = _bootstrap_ratio_distribution(
                c_goi, s_goi, c_refs, s_refs, log2_e_goi, log2_e_refs, n_iter, rng
            )
            boot_distributions[(gene, group)] = dist

            # Step 4: Randomization hypothesis test P(H1)
            pvalue = _pairwise_randomization_pvalue(
                c_goi, s_goi, c_refs, s_refs, log2_e_goi, log2_e_refs, obs_log2, n_iter, rng
            )

            results.append({
                "gene": gene,
                "group": group,
                "mean_expr": expr,
                "median_expr": dist["median"],
                "se_expr": float((dist["ci68_high"] - dist["ci68_low"]) / 2.0),
                "ci68_low": dist["ci68_low"],
                "ci68_high": dist["ci68_high"],
                "lower": dist["ci95_low"],
                "upper": dist["ci95_high"],
                "pvalue": pvalue,
                "stars": _stars(pvalue),
                "direction": _direction_label(expr, pvalue),
                "n": int(len(s_goi)),
            })

    # Step 5: Check stability of each reference gene & minimum permutation sample size
    ref_warnings = _check_reference_stability(df, ref_genes, ref_group, group_col)
    low_n_warnings = []
    nc_ctrl = int(len(ctrl_df))
    for group, grp_df in df.groupby(group_col):
        if group == ref_group:
            continue
        ns_grp = int(len(grp_df))
        n_comb = math.comb(nc_ctrl + ns_grp, nc_ctrl) if (nc_ctrl > 0 and ns_grp > 0) else 0
        p_min = (2.0 / n_comb) if n_comb > 0 else 1.0
        if p_min >= 0.05:
            low_n_warnings.append({
                "group": str(group),
                "n_ctrl": nc_ctrl,
                "n_sample": ns_grp,
                "n_comb": int(n_comb),
                "p_min": round(p_min, 4),
            })

    return pd.DataFrame(results), boot_distributions, ref_warnings, low_n_warnings
