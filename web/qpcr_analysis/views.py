import io
import json

import pandas as pd
from django.http import HttpResponse, JsonResponse
from django.shortcuts import render
from django.views.decorators.csrf import ensure_csrf_cookie
from django.views.decorators.http import require_POST, require_GET

from .ddct import delta_delta_ct
from .pfaffl import pfaffl_randomization
from .plots import build_pfaffl_boxplot_figure, build_plotly_figure
from .utils import average_technical_replicates


@ensure_csrf_cookie
def index(request):
    """Main page — empty form, no file loaded yet."""
    return render(request, "qpcr_analysis/qpcr_result.html")


@require_GET
def download_example(request):
    """Download a ready-to-run example Excel file with 5 biological replicates/group (2 tech reps each), 2 reference genes + 3 targets."""
    rows = [
        # Group, BioRep, GAPDH (ref1), ACTB (ref2), IL6 (up), TNF (up), CD206 (down)
        ("Control",        1, 18.42, 19.12, 28.10, 26.55, 23.10),
        ("Control",        1, 18.51, 19.20, 28.25, 26.40, 23.22),
        ("Control",        2, 18.60, 19.28, 28.45, 26.80, 23.35),
        ("Control",        2, 18.55, 19.22, 28.32, 26.72, 23.28),
        ("Control",        3, 18.38, 19.08, 28.05, 26.48, 23.02),
        ("Control",        3, 18.44, 19.15, 28.18, 26.52, 23.15),
        ("Control",        4, 18.49, 19.18, 28.28, 26.62, 23.18),
        ("Control",        4, 18.53, 19.21, 28.34, 26.58, 23.24),
        ("Control",        5, 18.45, 19.14, 28.15, 26.50, 23.12),
        ("Control",        5, 18.48, 19.19, 28.22, 26.56, 23.16),
        ("Treatment_Low",  1, 18.50, 19.18, 26.15, 25.40, 24.20),
        ("Treatment_Low",  1, 18.46, 19.14, 26.08, 25.52, 24.12),
        ("Treatment_Low",  2, 18.58, 19.25, 26.35, 25.65, 24.45),
        ("Treatment_Low",  2, 18.62, 19.30, 26.42, 25.58, 24.38),
        ("Treatment_Low",  3, 18.40, 19.10, 26.02, 25.32, 24.08),
        ("Treatment_Low",  3, 18.45, 19.16, 26.12, 25.44, 24.18),
        ("Treatment_Low",  4, 18.52, 19.20, 26.22, 25.48, 24.28),
        ("Treatment_Low",  4, 18.48, 19.17, 26.18, 25.42, 24.22),
        ("Treatment_Low",  5, 18.44, 19.13, 26.10, 25.36, 24.15),
        ("Treatment_Low",  5, 18.49, 19.19, 26.20, 25.46, 24.25),
        ("Treatment_High", 1, 18.48, 19.16, 24.10, 23.85, 25.30),
        ("Treatment_High", 1, 18.52, 19.21, 24.22, 23.92, 25.22),
        ("Treatment_High", 2, 18.61, 19.29, 24.38, 24.10, 25.55),
        ("Treatment_High", 2, 18.56, 19.24, 24.28, 24.02, 25.48),
        ("Treatment_High", 3, 18.41, 19.11, 23.98, 23.78, 25.18),
        ("Treatment_High", 3, 18.47, 19.17, 24.08, 23.88, 25.28),
        ("Treatment_High", 4, 18.50, 19.19, 24.15, 23.94, 25.36),
        ("Treatment_High", 4, 18.54, 19.22, 24.24, 23.98, 25.40),
        ("Treatment_High", 5, 18.45, 19.15, 24.05, 23.82, 25.24),
        ("Treatment_High", 5, 18.49, 19.18, 24.12, 23.90, 25.32),
    ]
    df = pd.DataFrame(rows, columns=["Group", "BioRep", "GAPDH", "ACTB", "IL6", "TNF", "CD206"])
    buf = io.BytesIO()
    with pd.ExcelWriter(buf, engine="openpyxl") as writer:
        df.to_excel(writer, index=False, sheet_name="Ct_Values")
    buf.seek(0)
    response = HttpResponse(
        buf.getvalue(),
        content_type="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet",
    )
    response["Content-Disposition"] = 'attachment; filename="exonsurfer_qpcr_example.xlsx"'
    return response


@require_POST
def parse_excel(request):
    """Step 1 — parse Excel file and return sheet/column/group metadata."""
    if "file" not in request.FILES:
        return JsonResponse({"error": "No file provided"}, status=400)

    xl_file = request.FILES["file"]

    try:
        xl = pd.ExcelFile(xl_file)
    except Exception as exc:
        return JsonResponse({"error": f"Cannot read file: {exc}"}, status=400)

    sheet = request.POST.get("sheet", xl.sheet_names[0])

    try:
        df = xl.parse(sheet)
    except Exception as exc:
        return JsonResponse({"error": f"Cannot parse sheet: {exc}"}, status=400)

    numeric_cols = df.select_dtypes(include="number").columns.tolist()

    group_cols = [
        c for c in df.columns
        if c not in numeric_cols and df[c].nunique() <= 30
    ]

    rep_col_candidates = [
        c for c in numeric_cols
        if df[c].nunique() <= 10 and df[c].dropna().apply(lambda x: float(x).is_integer()).all()
    ]

    ct_cols = [c for c in numeric_cols if c not in rep_col_candidates]

    default_group_col = group_cols[0] if group_cols else None
    groups = df[default_group_col].dropna().unique().tolist() if default_group_col else []

    return JsonResponse({
        "sheets": xl.sheet_names,
        "numeric_cols": ct_cols,
        "group_cols": group_cols,
        "rep_col_candidates": rep_col_candidates,
        "default_group_col": default_group_col,
        "groups": groups,
    })


@require_POST
def get_groups(request):
    """Step 1b — return updated group levels when sheet or group column changes."""
    if "file" not in request.FILES:
        return JsonResponse({"error": "No file provided"}, status=400)

    xl_file = request.FILES["file"]
    sheet = request.POST.get("sheet")
    group_col = request.POST.get("group_col")

    try:
        df = pd.read_excel(xl_file, sheet_name=sheet)
    except Exception as exc:
        return JsonResponse({"error": str(exc)}, status=400)

    if group_col not in df.columns:
        return JsonResponse({"error": "Column not found"}, status=400)

    groups = df[group_col].dropna().unique().tolist()
    return JsonResponse({"groups": groups})


@require_POST
def run_analysis(request):
    """Step 2 — run Pfaffl efficiency-corrected randomization or classical 2^-ΔΔCt."""
    if "file" not in request.FILES:
        return JsonResponse({"error": "No file provided"}, status=400)

    xl_file = request.FILES["file"]
    sheet = request.POST.get("sheet")
    group_col = request.POST.get("group_col")
    ref_genes = request.POST.getlist("ref_genes")
    if not ref_genes and request.POST.get("ref_gene"):
        ref_genes = [request.POST.get("ref_gene")]
    ref_group = request.POST.get("ref_group")
    genes = request.POST.getlist("genes")
    group_order = request.POST.getlist("group_order")
    method = request.POST.get("method", "pfaffl")
    plot_type = request.POST.get("plot_type", "bar")

    try:
        n_iter = int(request.POST.get("n_iter", 10000))
    except (TypeError, ValueError):
        n_iter = 10000

    try:
        color_map = json.loads(request.POST.get("color_map", "{}"))
    except json.JSONDecodeError:
        color_map = {}

    try:
        efficiencies = json.loads(request.POST.get("efficiencies", "{}"))
    except json.JSONDecodeError:
        efficiencies = {}

    if not genes:
        return JsonResponse({"error": "No target genes selected"}, status=400)
    if not ref_genes:
        return JsonResponse({"error": "Select at least one housekeeping / reference gene"}, status=400)
    if set(genes) & set(ref_genes):
        return JsonResponse({"error": "A gene cannot be both a reference and a target gene"}, status=400)
    if not ref_group:
        return JsonResponse({"error": "No reference group selected"}, status=400)

    try:
        df = pd.read_excel(xl_file, sheet_name=sheet)
    except Exception as exc:
        return JsonResponse({"error": f"Cannot read file: {exc}"}, status=400)

    all_ct_cols = list(dict.fromkeys(genes + ref_genes))
    missing = [c for c in all_ct_cols if c not in df.columns]
    if missing:
        return JsonResponse({"error": f"Columns not found in sheet: {missing}"}, status=400)

    if group_col not in df.columns:
        return JsonResponse({"error": f"Group column '{group_col}' not found"}, status=400)

    if not group_order:
        group_order = df[group_col].dropna().unique().tolist()

    try:
        rep_col = request.POST.get("rep_col", "")
        extra_grp = request.POST.getlist("extra_groupby")

        if rep_col and rep_col in df.columns:
            df = average_technical_replicates(
                df,
                rep_col=rep_col,
                group_col=group_col,
                ct_cols=all_ct_cols,
                extra_groupby=[c for c in extra_grp if c in df.columns],
            )

        ref_warnings = []
        low_n_warnings = []
        if method == "pfaffl":
            results, boot_dists, ref_warnings, low_n_warnings = pfaffl_randomization(
                df,
                genes=genes,
                ref_genes=ref_genes,
                ref_group=ref_group,
                group_col=group_col,
                efficiencies=efficiencies,
                n_iter=n_iter,
            )
            if plot_type == "box":
                fig_dict = build_pfaffl_boxplot_figure(
                    results, boot_dists, genes, group_order, color_map
                )
            else:
                fig_dict = build_plotly_figure(
                    results, genes, group_order, color_map, method="pfaffl"
                )
        else:
            results = delta_delta_ct(df, genes, ref_genes, ref_group, group_col)
            fig_dict = build_plotly_figure(
                results, genes, group_order, color_map, method="ddct"
            )
    except Exception as exc:
        return JsonResponse({"error": f"Analysis failed: {exc}"}, status=500)

    table_data = results.to_dict(orient="records")
    return JsonResponse({
        "method": method,
        "plot": fig_dict,
        "table": table_data,
        "ref_warnings": ref_warnings,
        "low_n_warnings": low_n_warnings,
    })
