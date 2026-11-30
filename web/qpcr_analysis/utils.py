"""
Shared helpers for qPCR relative quantification.
"""

import io
import math
import numpy as np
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


def _style_worksheet(ws, group_col_idx=None, float_cols=None):
    """
    Apply clean publication-style formatting to an openpyxl worksheet.

    Args:
        ws (openpyxl.worksheet.worksheet.Worksheet): Worksheet to style.
        group_col_idx (int, optional): 1-based column index used to alternate soft group tints.
        float_cols (set of int, optional): 1-based column indices to format as '0.00'.

    Returns:
        None
    """
    from openpyxl.styles import Alignment, Border, Font, PatternFill, Side
    from openpyxl.utils import get_column_letter

    header_fill = PatternFill("solid", fgColor="355C8E")
    header_font = Font(name="Calibri", size=11, bold=True, color="FFFFFF")
    body_font = Font(name="Calibri", size=10, color="1F2937")
    tint_fills = [
        PatternFill("solid", fgColor="FFFFFF"),
        PatternFill("solid", fgColor="F3F6FA"),
    ]
    thin = Side(style="thin", color="D1D5DB")
    border = Border(left=thin, right=thin, top=thin, bottom=thin)

    ws.freeze_panes = "A2"
    for cell in ws[1]:
        cell.fill = header_fill
        cell.font = header_font
        cell.alignment = Alignment(horizontal="center", vertical="center")
        cell.border = border
    ws.row_dimensions[1].height = 22

    group_palette = {}
    for row_idx in range(2, ws.max_row + 1):
        fill = tint_fills[row_idx % 2]
        if group_col_idx is not None:
            gval = ws.cell(row=row_idx, column=group_col_idx).value
            if gval not in group_palette:
                group_palette[gval] = tint_fills[len(group_palette) % 2]
            fill = group_palette[gval]
        for col_idx in range(1, ws.max_column + 1):
            cell = ws.cell(row=row_idx, column=col_idx)
            cell.font = body_font
            cell.fill = fill
            cell.border = border
            if float_cols and col_idx in float_cols:
                cell.number_format = "0.00"
                cell.alignment = Alignment(horizontal="right", vertical="center")
            else:
                cell.alignment = Alignment(horizontal="center", vertical="center")

    for col_idx in range(1, ws.max_column + 1):
        col_letter = get_column_letter(col_idx)
        max_len = max(
            len(str(ws.cell(row=r, column=col_idx).value or ""))
            for r in range(1, ws.max_row + 1)
        )
        ws.column_dimensions[col_letter].width = max(11, min(max_len + 4, 24))


def build_example_workbook():
    """
    Generate a styled, multi-sheet example Excel workbook showcasing all qPCR
    analysis features:
      - Sheet 1 ('Ct_Values'): 4 groups (Control, Low_Dose, High_Dose, Recovery),
        n = 6 biological replicates/group x 2 technical replicates (48 rows),
        2 grouping columns (Group, Donor_Panel), 3 stable reference genes
        (GAPDH, ACTB, RPL13A), and 4 target genes covering strong UP (IL6),
        resolving UP (TNF), dose-dependent DOWN (CD206), and high-dose-only UP
        (HMOX1) with **, *, and ns outcomes.
      - Sheet 2 ('Already_Averaged'): Pre-averaged biological replicates (24 rows,
        no BioRep column) for testing sheet switching and non-replicate mode.
      - Sheet 3 ('PCR_Efficiencies'): Standard-curve slopes, amplification factors E,
        % efficiencies, and R^2 values for testing efficiency-corrected Pfaffl mode.

    Returns:
        bytes: Binary contents of the formatted .xlsx workbook.
    """
    rng = np.random.default_rng(2026)
    groups = ["Control", "Low_Dose", "High_Dose", "Recovery"]
    ref_genes = ["GAPDH", "ACTB", "RPL13A"]
    base_ct = {
        "GAPDH": 18.45, "ACTB": 19.20, "RPL13A": 20.10,
        "IL6": 28.20, "TNF": 26.60, "CD206": 23.15, "HMOX1": 25.40,
    }
    shifts = {
        "Control":   {"GAPDH": 0.0, "ACTB": 0.0, "RPL13A": 0.0, "IL6":  0.00, "TNF":  0.00, "CD206":  0.00, "HMOX1":  0.00},
        "Low_Dose":  {"GAPDH": 0.0, "ACTB": 0.0, "RPL13A": 0.0, "IL6": -1.85, "TNF": -0.75, "CD206":  0.85, "HMOX1": -0.20},
        "High_Dose": {"GAPDH": 0.0, "ACTB": 0.0, "RPL13A": 0.0, "IL6": -3.85, "TNF": -2.65, "CD206":  2.15, "HMOX1": -2.25},
        "Recovery":  {"GAPDH": 0.0, "ACTB": 0.0, "RPL13A": 0.0, "IL6": -0.80, "TNF": -0.15, "CD206":  0.30, "HMOX1": -0.95},
    }

    rows = []
    for group in groups:
        for rep in range(1, 7):
            # Shared cDNA loading variation cancelled out by multi-reference normalization
            loading = rng.normal(0.0, 0.25)
            bio_noise = {
                gene: rng.normal(0.0, 0.08 if gene in ref_genes else 0.35)
                for gene in base_ct
            }
            for _ in range(2):
                row = {
                    "Group": group,
                    "Donor_Panel": "Panel_A" if rep <= 3 else "Panel_B",
                    "BioRep": rep,
                }
                for gene, base_val in base_ct.items():
                    ct_val = base_val + shifts[group][gene] + loading + bio_noise[gene] + rng.normal(0.0, 0.07)
                    row[gene] = round(float(ct_val), 2)
                rows.append(row)

    ct_cols = list(base_ct.keys())
    df_raw = pd.DataFrame(rows)
    df_avg = (
        df_raw.groupby(["Group", "Donor_Panel", "BioRep"], as_index=False, sort=False)[ct_cols]
        .mean()
        .round(2)
        .drop(columns=["BioRep"])
    )

    eff_specs = [
        ("GAPDH",  "Reference", 1.98, 0.998),
        ("ACTB",   "Reference", 2.02, 0.997),
        ("RPL13A", "Reference", 1.96, 0.996),
        ("IL6",    "Target",    1.93, 0.995),
        ("TNF",    "Target",    1.95, 0.996),
        ("CD206",  "Target",    2.04, 0.994),
        ("HMOX1",  "Target",    1.91, 0.995),
    ]
    df_eff = pd.DataFrame([
        {
            "Gene": gene,
            "Role": role,
            "Slope": round(-1.0 / math.log10(eff), 3),
            "Efficiency_E": eff,
            "Efficiency_Pct": round((eff - 1.0) * 100.0, 1),
            "R2": r2,
        }
        for gene, role, eff, r2 in eff_specs
    ])

    buf = io.BytesIO()
    with pd.ExcelWriter(buf, engine="openpyxl") as writer:
        df_raw.to_excel(writer, index=False, sheet_name="Ct_Values")
        df_avg.to_excel(writer, index=False, sheet_name="Already_Averaged")
        df_eff.to_excel(writer, index=False, sheet_name="PCR_Efficiencies")

        _style_worksheet(writer.sheets["Ct_Values"], group_col_idx=1, float_cols=set(range(4, 11)))
        _style_worksheet(writer.sheets["Already_Averaged"], group_col_idx=1, float_cols=set(range(3, 10)))
        _style_worksheet(writer.sheets["PCR_Efficiencies"], group_col_idx=2, float_cols={3, 4, 5, 6})

    buf.seek(0)
    return buf.getvalue()
