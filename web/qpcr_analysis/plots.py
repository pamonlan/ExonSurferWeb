"""
Plotly figure builders for qPCR relative quantification results.
"""

import plotly.graph_objects as go
from plotly.subplots import make_subplots


def build_plotly_figure(results, gene_order, group_order, color_map, method="ddct"):
    """
    Build a grouped bar chart with asymmetric error bars (95% CI for Pfaffl,
    ±SD ΔCt for Livak) as a JSON-serialisable Plotly dict.

    Args:
        results (pd.DataFrame): Output table from delta_delta_ct or pfaffl_randomization.
        gene_order (list of str): Display order of target genes (subplots).
        group_order (list of str): Display order of experimental groups.
        color_map (dict): Mapping of group name -> hex color string.
        method (str): 'pfaffl' or 'ddct'.

    Returns:
        dict: Plotly figure dictionary.
    """
    fig = make_subplots(rows=1, cols=len(gene_order), shared_yaxes=False, subplot_titles=gene_order)
    shown_in_legend = set()
    is_pfaffl = method == "pfaffl"
    range_label = "95% CI" if is_pfaffl else "Range (±SD ΔCt)"
    p_label = "P(H1)" if is_pfaffl else "p"

    for col_idx, gene in enumerate(gene_order, start=1):
        gene_df = (
            results[results["gene"] == gene]
            .set_index("group")
            .reindex(group_order)
            .dropna(subset=["mean_expr"])
            .reset_index()
        )
        for _, row in gene_df.iterrows():
            group = row["group"]
            show_legend = group not in shown_in_legend
            shown_in_legend.add(group)

            err_plus = max(0.0, float(row["upper"]) - float(row["mean_expr"]))
            err_minus = max(0.0, float(row["mean_expr"]) - float(row["lower"]))
            hover_extra = (
                f"68% CI (SE): [{row['ci68_low']:.3f}, {row['ci68_high']:.3f}]<br>"
                if is_pfaffl
                else f"SD (ΔCt): {row['se_expr']:.3f}<br>"
            )

            fig.add_trace(
                go.Bar(
                    name=group,
                    x=[group],
                    y=[row["mean_expr"]],
                    error_y=dict(type="data", symmetric=False, array=[err_plus], arrayminus=[err_minus], visible=True),
                    marker_color=color_map.get(group, "#999999"),
                    showlegend=show_legend,
                    legendgroup=group,
                    text=row["stars"],
                    textposition="outside",
                    hovertemplate=(
                        f"<b>{gene}</b> — {group}<br>"
                        f"Expression ratio: %{{y:.3f}}<br>"
                        f"{range_label}: [{row['lower']:.3f}, {row['upper']:.3f}]<br>"
                        f"{hover_extra}"
                        f"{p_label}: {row['pvalue']:.4f} {row['stars']}<extra></extra>"
                    ),
                ),
                row=1,
                col=col_idx,
            )
        fig.update_xaxes(showticklabels=False, row=1, col=col_idx)

    fig.update_layout(
        barmode="group",
        plot_bgcolor="white",
        paper_bgcolor="white",
        font=dict(family="Arial, sans-serif", size=13),
        legend=dict(title="Group"),
        yaxis_title="Relative Expression Ratio (Pfaffl, 95% CI)" if is_pfaffl else "Relative Expression (2^-ΔΔCt)",
        margin=dict(t=60, b=40, l=60, r=20),
        height=440,
    )
    fig.update_yaxes(showgrid=True, gridcolor="#e0e0e0", zeroline=True, zerolinecolor="#aaa")
    return fig.to_dict()


def build_pfaffl_boxplot_figure(results, boot_distributions, gene_order, group_order, color_map):
    """
    Build a whisker-box plot of the bootstrapped ratio distribution Y per gene x group.

    Args:
        results (pd.DataFrame): Output table from pfaffl_randomization.
        boot_distributions (dict): Mapping of (gene, group) -> quantile dict.
        gene_order (list of str): Display order of target genes (subplots).
        group_order (list of str): Display order of experimental groups.
        color_map (dict): Mapping of group name -> hex color string.

    Returns:
        dict: Plotly figure dictionary.
    """
    fig = make_subplots(rows=1, cols=len(gene_order), shared_yaxes=False, subplot_titles=gene_order)
    shown_in_legend = set()

    for col_idx, gene in enumerate(gene_order, start=1):
        gene_df = (
            results[results["gene"] == gene]
            .set_index("group")
            .reindex(group_order)
            .dropna(subset=["mean_expr"])
            .reset_index()
        )
        for _, row in gene_df.iterrows():
            group = row["group"]
            dist = boot_distributions.get((gene, group))
            if not dist:
                continue
            show_legend = group not in shown_in_legend
            shown_in_legend.add(group)

            fig.add_trace(
                go.Box(
                    name=group,
                    x=[group],
                    q1=[dist["q1"]],
                    median=[dist["median"]],
                    q3=[dist["q3"]],
                    lowerfence=[row["lower"]],
                    upperfence=[row["upper"]],
                    mean=[row["mean_expr"]],
                    marker_color=color_map.get(group, "#999999"),
                    showlegend=show_legend,
                    legendgroup=group,
                    hovertemplate=(
                        f"<b>{gene}</b> — {group}<br>"
                        f"Expression ratio: {row['mean_expr']:.3f}<br>"
                        f"Median (Y): {dist['median']:.3f}<br>"
                        f"IQR (50%): [{dist['q1']:.3f}, {dist['q3']:.3f}]<br>"
                        f"95% CI: [{row['lower']:.3f}, {row['upper']:.3f}]<br>"
                        f"P(H1): {row['pvalue']:.4f} {row['stars']}<extra></extra>"
                    ),
                ),
                row=1,
                col=col_idx,
            )
        fig.add_hline(y=1.0, line_dash="dot", line_color="#888", row=1, col=col_idx)
        fig.update_xaxes(showticklabels=False, row=1, col=col_idx)

    fig.update_layout(
        plot_bgcolor="white",
        paper_bgcolor="white",
        font=dict(family="Arial, sans-serif", size=13),
        legend=dict(title="Group"),
        yaxis_title="Relative Expression Ratio (Bootstrapped Y, IQR + 95% CI)",
        margin=dict(t=60, b=40, l=60, r=20),
        height=440,
    )
    fig.update_yaxes(showgrid=True, gridcolor="#e0e0e0", zeroline=True, zerolinecolor="#aaa")
    return fig.to_dict()
