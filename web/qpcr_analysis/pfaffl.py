"""
Efficiency-corrected relative quantification
(Pfaffl, NAR 2001; Pfaffl, Horgan & Dempfle, NAR 2002;
Vandesompele et al., Genome Biol 2002).

    Step 1: Resolve per-gene amplification efficiencies.
    Step 2: Compute the Pfaffl expression ratio using multiple
            reference genes.
    Step 3: Generate the empirical control-treatment pairwise
            expression ratio distribution.
    Step 4: Perform the pair-wise fixed reallocation
            randomization test.
    Step 5: Assess reference gene stability across groups.

Independent open-source implementation of published mathematical
models and statistical extensions.
"""

import math
import numpy as np
import pandas as pd
from scipy import stats

from .utils import _direction_label, _stars


def _resolve_efficiency(eff_map, gene):
    """
    Step 1: Look up and bound the PCR amplification factor E
    for a given gene.

    Amplification factors can be calculated from the slope of
    a standard curve:

        E = 10^(-1 / slope)

    This function receives E directly and restricts it to
    the interval [1.01, 2.50].

    Args:
        eff_map (dict): Mapping of gene names to amplification
            factors (E = 2.0 corresponds to 100% efficiency).
        gene (str): Gene name.

    Returns:
        float: Amplification factor E.
    """

    efficiency = float(eff_map.get(gene, 2.0))

    return max(1.01, min(efficiency, 2.50))


def _pfaffl_log2_ratio(control_goi,treatment_goi, control_refs,
    treatment_refs, log2_e_goi, log2_e_refs):
    """
    Step 2: Compute the efficiency-corrected relative expression
    ratio (Pfaffl, 2001) using multiple reference genes
    (Vandesompele et al., 2002).

    Args:
        control_goi (np.ndarray): Control Ct values for the GOI.
        treatment_goi (np.ndarray): Treatment Ct values for the GOI.
        control_refs (np.ndarray): Control Ct matrix
            (n_control x k_ref).
        treatment_refs (np.ndarray): Treatment Ct matrix
            (n_treatment x k_ref).
        log2_e_goi (float): log2 amplification factor of the GOI.
        log2_e_refs (np.ndarray): log2 amplification factors of
            the reference genes.

    Returns:
        float: Normalized log2 fold change (treatment vs. control).
    """

    # 1. Calculate the mean Ct difference for the GOI
    # GOI = Gene of Interest (gen de interés)
    delta_ct_goi = (control_goi.mean() - treatment_goi.mean())

    # 2. Calculate the mean Ct difference for each reference gene (HK)
    delta_ct_refs = ( control_refs.mean(axis=0) - treatment_refs.mean(axis=0))

    # 3. Correct for gene-specific amplification efficiencies
    log2_ratio_goi = delta_ct_goi * log2_e_goi
    log2_ratio_refs = delta_ct_refs * log2_e_refs

    # 4. Geometric mean of reference gene ratios in log2 space
    log2_normalization_factor = np.mean(log2_ratio_refs)

    # 5. Normalize the gene of interest
    log2_fold_change = (
        log2_ratio_goi - log2_normalization_factor
    )

    return float(log2_fold_change)


def _bootstrap_ratio_distribution(control_goi,treatment_goi, control_refs,
                         treatment_refs,log2_e_goi,log2_e_refs, n_iter,rng):
    """
    Step 3: Generate an empirical distribution of normalized
    expression ratios by randomly sampling control-treatment
    replicate pairs.

    GOI and reference gene measurements from the same biological
    replicate are kept together during sampling.

    Args:
        control_goi (np.ndarray): Control Ct values for the GOI.
        treatment_goi (np.ndarray): Treatment Ct values for the GOI.
        control_refs (np.ndarray): Control reference gene Ct matrix.
        treatment_refs (np.ndarray): Treatment reference gene Ct matrix.
        log2_e_goi (float): log2 amplification factor of the GOI.
        log2_e_refs (np.ndarray): log2 amplification factors of
            the reference genes.
        n_iter (int): Number of random control-treatment pairs.
        rng (np.random.Generator): Random number generator.

    Returns:
        dict: Quantiles of the empirical normalized expression
            ratio distribution.
    """

    # 1. Randomly sample control and treatment replicate indices
    control_idx = rng.integers(
        0, len(control_goi), size=n_iter
    )

    treatment_idx = rng.integers(
        0, len(treatment_goi), size=n_iter
    )

    # 2. Calculate Ct differences for each randomly sampled pair
    delta_ct_goi = (
        control_goi[control_idx]
        - treatment_goi[treatment_idx]
    )

    delta_ct_refs = (
        control_refs[control_idx]
        - treatment_refs[treatment_idx]
    )

    # 3. Correct for gene-specific amplification efficiencies
    log2_ratio_goi = delta_ct_goi * log2_e_goi
    log2_ratio_refs = delta_ct_refs * log2_e_refs

    # 4. Calculate the normalization factor for each pair
    log2_normalization_factor = np.mean(
        log2_ratio_refs, axis=1
    )

    # 5. Normalize the gene of interest
    log2_fold_changes = (
        log2_ratio_goi - log2_normalization_factor
    )

    # 6. Convert from log2 space to linear fold change
    fold_changes = 2.0 ** log2_fold_changes

    # 7. Sort the empirical fold change distribution
    sorted_fold_changes = np.sort(fold_changes)

    # 8. Extract empirical distribution quantiles
    last_idx = n_iter - 1

    return {
        "min": float(sorted_fold_changes[0]),
        "ci95_low": float(
            sorted_fold_changes[int(0.025 * last_idx)]
        ),
        "ci68_low": float(
            sorted_fold_changes[int(0.16 * last_idx)]
        ),
        "q1": float(
            sorted_fold_changes[int(0.25 * last_idx)]
        ),
        "median": float(
            sorted_fold_changes[n_iter // 2]
        ),
        "q3": float(
            sorted_fold_changes[int(0.75 * last_idx)]
        ),
        "ci68_high": float(
            sorted_fold_changes[int(0.84 * last_idx)]
        ),
        "ci95_high": float(
            sorted_fold_changes[int(0.975 * last_idx)]
        ),
        "max": float(sorted_fold_changes[-1]),
    }


def _pairwise_randomization_pvalue(control_goi, treatment_goi,control_refs,
    treatment_refs,log2_e_goi,log2_e_refs,observed_log2_ratio,n_iter,rng):
    """
    Step 4: Perform a pair-wise fixed reallocation randomization
    test (Pfaffl et al., 2002).

    Biological replicates are randomly reassigned to control
    and treatment groups while preserving the original group
    sizes and keeping GOI and reference gene measurements together.

    Formula:

        p = (1 / n_iter) * sum(
            abs(randomized_log2_ratio) >= abs(observed_log2_ratio)
        )

    Args:
        control_goi (np.ndarray): Control Ct values for the GOI.
        treatment_goi (np.ndarray): Treatment Ct values for the GOI.
        control_refs (np.ndarray): Control reference gene Ct matrix.
        treatment_refs (np.ndarray): Treatment reference gene Ct matrix.
        log2_e_goi (float): log2 amplification factor of the GOI.
        log2_e_refs (np.ndarray): log2 amplification factors of
            the reference genes.
        observed_log2_ratio (float): Observed normalized log2
            fold change.
        n_iter (int): Number of random reallocations.
        rng (np.random.Generator): Random number generator.

    Returns:
        float: Two-sided randomization p-value.
    """

    # 1. Determine the original group sizes
    n_control = len(control_goi)
    n_treatment = len(treatment_goi)
    n_total = n_control + n_treatment

    if n_control < 2 or n_treatment < 2:
        return 1.0

    # 2. Pool control and treatment biological replicates
    all_goi = np.concatenate([
        control_goi,
        treatment_goi
    ])

    all_refs = np.vstack([
        control_refs,
        treatment_refs
    ])

    # 3. Generate random replicate reallocations
    random_keys = rng.random((n_iter, n_total))

    randomized_indices = np.argpartition(
        random_keys,
        n_control,
        axis=1
    )

    # 4. Reassign replicates while preserving original group sizes
    control_idx = randomized_indices[:, :n_control]
    treatment_idx = randomized_indices[:, n_control:]

    # 5. Calculate mean Ct differences for each randomization
    delta_ct_goi = (
        all_goi[control_idx].mean(axis=1)
        - all_goi[treatment_idx].mean(axis=1)
    )

    delta_ct_refs = (
        all_refs[control_idx].mean(axis=1)
        - all_refs[treatment_idx].mean(axis=1)
    )

    # 6. Correct for gene-specific amplification efficiencies
    log2_ratio_goi = delta_ct_goi * log2_e_goi
    log2_ratio_refs = delta_ct_refs * log2_e_refs

    # 7. Calculate the normalization factor for each randomization
    log2_normalization_factor = np.mean(
        log2_ratio_refs, axis=1
    )

    # 8. Calculate normalized log2 fold changes
    randomized_log2_ratios = (
        log2_ratio_goi - log2_normalization_factor
    )

    # 9. Identify randomizations at least as extreme as observed
    tolerance = 1e-12

    extreme_randomizations = (
        np.abs(randomized_log2_ratios)
        >= abs(observed_log2_ratio) - tolerance
    )

    # 10. Calculate the two-sided randomization p-value
    p_value = np.mean(extreme_randomizations)

    return float(p_value)


def _check_reference_stability(df, ref_genes, ref_group,group_col):
    """
    Step 5: Assess reference gene stability between control
    and treatment groups.

    A reference gene is flagged when its Ct difference satisfies
    either of the following conditions, provided the p-value
    is not NaN:

        p_ref < 0.05
        abs(delta_ct) >= 1.0

    Formula:

        delta_ct = mean(Ct_treatment) - mean(Ct_control)

    Statistical significance is assessed using a two-sided
    Welch's t-test.

    Args:
        df (pd.DataFrame): Input DataFrame containing one row
            per biological replicate.
        ref_genes (list of str): Reference gene column names.
        ref_group (str): Control group name.
        group_col (str): Column containing experimental group labels.

    Returns:
        list of dict: Warnings for potentially unstable
            reference genes.
    """

    # Initialize warning container
    warnings = []

    # Select the control group
    control_df = df[df[group_col] == ref_group]

    # Iterate over reference genes
    for ref_gene in ref_genes:

        # Extract valid control Ct values
        control_vals = (
            control_df[ref_gene]
            .dropna()
            .to_numpy(dtype=float)
        )

        # Skip reference genes with insufficient control replicates
        if len(control_vals) < 2:
            continue

        # Compare each treatment group against the control
        for group, group_df in df.groupby(group_col):

            # Skip the control group
            if group == ref_group:
                continue

            # Extract valid treatment Ct values
            treatment_vals = (
                group_df[ref_gene]
                .dropna()
                .to_numpy(dtype=float)
            )

            # Skip groups with insufficient treatment replicates
            if len(treatment_vals) < 2:
                continue

            # Calculate mean Ct shift
            delta_ct = float(
                treatment_vals.mean() - control_vals.mean()
            )

            # Perform Welch's t-test
            _, p_ref = stats.ttest_ind(
                treatment_vals,
                control_vals,
                equal_var=False
            )

            # Assess reference gene stability
            if not pd.isna(p_ref) and (
                float(p_ref) < 0.05
                or abs(delta_ct) >= 1.0
            ):

                warnings.append({
                    "ref_gene": ref_gene,
                    "group": str(group),
                    "delta_ct": round(delta_ct, 2),
                    "pvalue": round(float(p_ref), 4),
                })

    return warnings


def pfaffl_randomization(df, genes, ref_genes, ref_group,
    group_col, efficiencies=None, n_iter=10000,seed=42):
    """
    Perform efficiency-corrected relative gene expression
    quantification using:

        1. Gene-specific amplification efficiencies.
        2. Pfaffl relative expression ratios.
        3. Multiple reference gene geometric normalization.
        4. Empirical control-treatment pairwise ratio distributions.
        5. Pair-wise fixed reallocation randomization tests.
        6. Reference gene stability and sample size assessment.

    Args:
        df (pd.DataFrame): DataFrame containing one row per
            biological replicate.
        genes (list of str): Gene of interest Ct columns.
        ref_genes (list of str or str): Reference gene Ct columns.
        ref_group (str): Control group name.
        group_col (str): Column containing experimental group labels.
        efficiencies (dict, optional): Gene-specific amplification
            factors (default E = 2.0).
        n_iter (int): Number of bootstrap and randomization
            iterations (default 10000).
        seed (int): Random seed for reproducibility (default 42).

    Returns:
        tuple:
            results_df (pd.DataFrame):
                Relative expression and statistical results.
            boot_distributions (dict):
                Empirical expression ratio distributions.
            ref_warnings (list):
                Reference gene stability warnings.
            low_n_warnings (list):
                Insufficient sample size warnings.
    """

    # ==========================================================
    # Prepare input parameters
    # ==========================================================

    if isinstance(ref_genes, str):
        ref_genes = [ref_genes]

    eff_map = efficiencies or {}

    rng = np.random.default_rng(seed)

    # Restrict the number of random iterations
    n_iter = int(max(1000, min(n_iter, 20000)))

    # Initialize output containers
    results = []
    boot_distributions = {}

    # Select the control group
    control_df = df[df[group_col] == ref_group]

    # ==========================================================
    # Step 1: Resolve amplification efficiencies
    # ==========================================================

    # Resolve reference gene amplification efficiencies
    log2_e_refs = np.log2([
        _resolve_efficiency(eff_map, ref_gene)
        for ref_gene in ref_genes
    ])

    # Iterate over genes of interest
    for gene in genes:

        # Resolve GOI amplification efficiency
        log2_e_goi = float(
            np.log2(_resolve_efficiency(eff_map, gene))
        )

        # Select GOI and reference gene columns
        required_columns = [gene] + ref_genes

        # Remove incomplete control replicates
        control_subset = (
            control_df[required_columns].dropna()
        )

        # Extract control GOI Ct values
        control_goi = (
            control_subset[gene]
            .to_numpy(dtype=float)
        )

        # Extract control reference gene Ct values
        control_refs = (
            control_subset[ref_genes]
            .to_numpy(dtype=float)
        )

        # Compare each experimental group against the control
        for group, group_df in df.groupby(group_col):

            # Remove incomplete treatment replicates
            treatment_subset = (
                group_df[required_columns].dropna()
            )

            # Extract treatment GOI Ct values
            treatment_goi = (
                treatment_subset[gene]
                .to_numpy(dtype=float)
            )

            # Extract treatment reference gene Ct values
            treatment_refs = (
                treatment_subset[ref_genes]
                .to_numpy(dtype=float)
            )

            # Determine the number of valid biological replicates
            n_control = len(control_goi)
            n_treatment = len(treatment_goi)

            # Skip comparisons without valid replicates
            if n_control == 0 or n_treatment == 0:
                continue

            # ==================================================
            # Set the control group as the expression calibrator
            # ==================================================

            if group == ref_group:

                results.append({
                    "gene": gene,
                    "group": group,
                    "mean_expr": 1.0,
                    "median_expr": 1.0,
                    "se_expr": 0.0,
                    "ci68_low": 1.0,
                    "ci68_high": 1.0,
                    "lower": 1.0,
                    "upper": 1.0,
                    "pvalue": 1.0,
                    "stars": "ns",
                    "direction": "ref",
                    "n": int(n_control),
                })

                boot_distributions[(gene, group)] = {
                    "min": 1.0,
                    "q1": 1.0,
                    "median": 1.0,
                    "q3": 1.0,
                    "max": 1.0,
                }

                continue

            # ==================================================
            # Step 2: Calculate the observed Pfaffl ratio
            # ==================================================

            observed_log2_ratio = _pfaffl_log2_ratio(
                control_goi,
                treatment_goi,
                control_refs,
                treatment_refs,
                log2_e_goi,
                log2_e_refs
            )

            # Convert log2 fold change to linear expression ratio
            expression_ratio = float(
                2.0 ** observed_log2_ratio
            )

            # ==================================================
            # Step 3: Generate empirical expression distribution
            # ==================================================

            distribution = _bootstrap_ratio_distribution(
                control_goi,
                treatment_goi,
                control_refs,
                treatment_refs,
                log2_e_goi,
                log2_e_refs,
                n_iter,
                rng
            )

            # Store empirical distribution
            boot_distributions[(gene, group)] = distribution

            # ==================================================
            # Step 4: Perform randomization hypothesis test
            # ==================================================

            pvalue = _pairwise_randomization_pvalue(
                control_goi,
                treatment_goi,
                control_refs,
                treatment_refs,
                log2_e_goi,
                log2_e_refs,
                observed_log2_ratio,
                n_iter,
                rng
            )

            # ==================================================
            # Extract expression distribution statistics
            # ==================================================

            median_expression = distribution["median"]

            # Central 68% empirical interval
            ci68_low = distribution["ci68_low"]
            ci68_high = distribution["ci68_high"]

            # Central 95% empirical interval
            ci95_low = distribution["ci95_low"]
            ci95_high = distribution["ci95_high"]

            # Calculate half-width of the central 68% interval
            interval_half_width = (
                ci68_high - ci68_low
            ) / 2.0

            # Determine statistical significance
            significance = _stars(pvalue)

            # Determine expression direction
            direction = _direction_label(
                expression_ratio,
                pvalue
            )

            # Store results for the current gene and treatment
            results.append({
                "gene": gene,
                "group": group,
                "mean_expr": expression_ratio,
                "median_expr": median_expression,
                "se_expr": float(interval_half_width),
                "ci68_low": ci68_low,
                "ci68_high": ci68_high,
                "lower": ci95_low,
                "upper": ci95_high,
                "pvalue": pvalue,
                "stars": significance,
                "direction": direction,
                "n": int(n_treatment),
            })

    # ==========================================================
    # Step 5: Assess reference gene stability
    # ==========================================================

    ref_warnings = _check_reference_stability(
        df,
        ref_genes,
        ref_group,
        group_col
    )

    # ==========================================================
    # Sample size assessment
    # ==========================================================

    low_n_warnings = []

    n_control = int(len(control_df))

    # Check each treatment group
    for group, group_df in df.groupby(group_col):

        # Skip the control group
        if group == ref_group:
            continue

        # Determine treatment group size
        n_treatment = int(len(group_df))

        # Calculate the number of possible group reallocations
        if n_control > 0 and n_treatment > 0:

            n_combinations = math.comb(
                n_control + n_treatment,
                n_control
            )

        else:
            n_combinations = 0

        # Estimate the minimum achievable p-value
        min_pvalue = (
            2.0 / n_combinations
            if n_combinations > 0
            else 1.0
        )

        # Warn when group sizes may prevent statistical significance
        if min_pvalue >= 0.05:

            low_n_warnings.append({
                "group": str(group),
                "n_control": n_control,
                "n_treatment": n_treatment,
                "n_comb": int(n_combinations),
                "p_min": round(min_pvalue, 4),
            })

    # ==========================================================
    # Return results
    # ==========================================================

    results_df = pd.DataFrame(results)

    return (
        results_df,
        boot_distributions,
        ref_warnings,
        low_n_warnings
    )