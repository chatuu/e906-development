#!/usr/bin/env python3
import csv
import os
import numpy as np

OUTPUT_TEX = "Dropping_Road_Dependancy_and_pT_Mass_XSec.tex"
CHI2_SLIDE_TEX = (
    "/root/github/e906-development/docs/e906_talks/2026-12-08/chi2_tables/"
    "chi2_pT_beamer_slide.tex"
)
CHI2_SUMMARY_CSV = (
    "/root/github/e906-development/docs/e906_talks/2026-12-08/chi2_tables/"
    "chi2_pT_summary.csv"
)


def _resolve_csv_path(csv_path: str, slide_path: str = "") -> str:
    """Finds the CSV summary file if present."""
    candidates = [csv_path, os.path.basename(csv_path)]
    if slide_path:
        slide_dir = os.path.dirname(slide_path)
        if slide_dir:
            candidates.append(os.path.join(slide_dir, os.path.basename(csv_path)))
    for cand in candidates:
        if cand and os.path.isfile(cand):
            return cand
    return ""


def _latex_escape_bin(bin_label: str) -> str:
    """Formats a pT bin string safely for math mode in LaTeX."""
    text = bin_label.strip()
    if not text:
        return "--"
    if text.startswith("$") and text.endswith("$"):
        return text
    text = text.replace("<", r" < ").replace(">", r" > ")
    text = " ".join(text.split())
    return f"${text}$"


def _load_summary_records(csv_path: str, slide_path: str = ""):
    """
    Loads rows from chi2_pT_summary.csv and organizes:
- roadset_summary[(target, roadset)] -> dict of summary metrics
- per_bin[(roadset, pt_bin, target)] -> bin chi2 string
- roadsets_order -> ordered list of unique roadsets seen in CSV
- pt_bins_order -> ordered list of unique pT bins seen in CSV
    """
    resolved_csv = _resolve_csv_path(csv_path, slide_path)
    roadset_summary = {}
    per_bin = {}
    roadsets_order = []
    pt_bins_order = []

    if not resolved_csv:
        print(f"[WARNING] CSV file not found ({csv_path}).")
        return resolved_csv, roadset_summary, per_bin, roadsets_order, pt_bins_order

    print(f"[INFO] Reading summary data from CSV: {resolved_csv}")
    with open(resolved_csv, "r", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        for row in reader:
            target = (row.get("target") or "").strip()
            rs = (row.get("roadset") or "").strip()
            pt_bin = (row.get("pT_bin") or "").strip()
            if not target or not rs:
                continue

            if rs not in roadsets_order:
                roadsets_order.append(rs)
            if pt_bin and pt_bin not in pt_bins_order:
                pt_bins_order.append(pt_bin)

            key_rs = (target, rs)
            if key_rs not in roadset_summary:
                roadset_summary[key_rs] = {
                    "total_chi2": (row.get("total_chi2") or "--").strip(),
                    "ndf": (row.get("ndf") or "--").strip(),
                    "chi2_per_ndf": (row.get("chi2_per_ndf") or "--").strip(),
                    "p_value": (row.get("p_value") or "--").strip(),
                }

            if pt_bin:
                chi2_val = (row.get("chi2") or "--").strip()
                per_bin[(rs, pt_bin, target)] = chi2_val

    return resolved_csv, roadset_summary, per_bin, roadsets_order, pt_bins_order


def _build_per_bin_chi2_slide(roadset_summary: dict, per_bin: dict, roadsets_order: list, pt_bins_order: list) -> str:
    """
    Builds the per-bin chi^2 and chi^2/ndf table dynamically from CSV data.
    """
    if not roadsets_order or not pt_bins_order:
        return (
            r"\begin{frame}{Per-Bin $\chi^2$ and $\chi^2/\text{ndf}$ Summary Across Run 3 Roadsets}" "\n"
            r"\centering" "\n"
            r"\small" "\n"
            r"No per-bin $\chi^2$ data available in CSV input." "\n"
            r"\end{frame}"
        )

    table_rows = []
    n_bins = len(pt_bins_order)

    for rs in roadsets_order:
        lh2_red = roadset_summary.get(("LH2", rs), {}).get("chi2_per_ndf", "--")
        ld2_red = roadset_summary.get(("LD2", rs), {}).get("chi2_per_ndf", "--")

        for idx, pt_bin in enumerate(pt_bins_order):
            pt_tex = _latex_escape_bin(pt_bin)
            lh2_chi2 = per_bin.get((rs, pt_bin, "LH2"), "--")
            ld2_chi2 = per_bin.get((rs, pt_bin, "LD2"), "--")

            if idx == 0:
                rs_cell = rf"\multirow{{{n_bins}}}{{*}}{{\textbf{{{rs}}}}}"
                chi2_ndf_lh2_cell = rf"\multirow{{{n_bins}}}{{*}}{{{lh2_red}}}"
                chi2_ndf_ld2_cell = rf"\multirow{{{n_bins}}}{{*}}{{{ld2_red}}}"
            else:
                rs_cell = ""
                chi2_ndf_lh2_cell = ""
                chi2_ndf_ld2_cell = ""

            table_rows.append(
                f"        {rs_cell} & {pt_tex} & {lh2_chi2} & {chi2_ndf_lh2_cell} & {ld2_chi2} & {chi2_ndf_ld2_cell} \\\\"
            )
        table_rows.append(r"        \midrule")

    table_rows[-1] = r"        \bottomrule"
    chi2_table_body = "\n".join(table_rows)

    return (
        r"\begin{frame}{Per-Bin $\chi^2$ and $\chi^2/\text{ndf}$ Summary Across Run 3 Roadsets}" "\n"
        r"\centering" "\n"
        r"\scriptsize" "\n"
        r"\begin{tabular}{l c c c c c}" "\n"
        r"    \toprule" "\n"
        r"    \multirow{2}{*}{\textbf{Roadset ID}} & \multirow{2}{*}{\textbf{$p_T$ bin [GeV/$c$]}} & \multicolumn{2}{c}{\textbf{LH2 ($pp$)}} & \multicolumn{2}{c}{\textbf{LD2 ($pd$)}} \\" "\n"
        r"    \cmidrule(lr){3-4} \cmidrule(lr){5-6}" "\n"
        r"    & & \textbf{$\chi^2$} & \textbf{$\chi^2/\text{ndf}$} & \textbf{$\chi^2$} & \textbf{$\chi^2/\text{ndf}$} \\" "\n"
        r"    \midrule" "\n"
        f"{chi2_table_body}\n"
        r"\end{tabular}" "\n"
        r"\normalsize" "\n"
        r"\end{frame}"
    )


def _build_pvalue_slide(roadset_summary: dict, roadsets_order: list) -> str:
    """
    Builds the p-value summary table and calculates mean chi^2/ndf values
    for LH2 and LD2 directly from CSV data, followed by remarks.
    """
    rows_tex = []
    lh2_red_vals = []
    ld2_red_vals = []

    for rs in roadsets_order:
        lh2_info = roadset_summary.get(("LH2", rs), {})
        ld2_info = roadset_summary.get(("LD2", rs), {})

        lh2_chi2 = lh2_info.get("total_chi2", "--")
        lh2_ndf = lh2_info.get("ndf", "--")
        lh2_red = lh2_info.get("chi2_per_ndf", "--")
        lh2_p = lh2_info.get("p_value", "--")

        ld2_chi2 = ld2_info.get("total_chi2", "--")
        ld2_ndf = ld2_info.get("ndf", "--")
        ld2_red = ld2_info.get("chi2_per_ndf", "--")
        ld2_p = ld2_info.get("p_value", "--")

        try:
            lh2_red_vals.append(float(lh2_red))
        except (ValueError, TypeError):
            pass

        try:
            ld2_red_vals.append(float(ld2_red))
        except (ValueError, TypeError):
            pass

        rows_tex.append(
            f"    \\textbf{{{rs}}} & "
            f"{lh2_chi2} & {lh2_ndf} & {lh2_red} & \\textbf{{{lh2_p}}} & "
            f"{ld2_chi2} & {ld2_ndf} & {ld2_red} & \\textbf{{{ld2_p}}} \\\\"
        )

    mean_lh2_str = f"{np.mean(lh2_red_vals):.4f}" if len(lh2_red_vals) > 0 else "--"
    mean_ld2_str = f"{np.mean(ld2_red_vals):.4f}" if len(ld2_red_vals) > 0 else "--"

    body_tex = "\n".join(rows_tex) if rows_tex else "    \\textbf{--} & -- & -- & -- & -- & -- & -- & -- & -- \\\\"
    return (
        r"\begin{frame}{$p$-Value Summary for Roadset Hypothesis Test vs Weighted Average}" "\n"
        r"\small" "\n"
        r"Testing statistical fluctuation of each roadset around the weighted-average hypothesis using data uncertainties only:" "\n"
        r"\vspace{0.25cm}" "\n"
        r"\centering" "\n"
        r"\scriptsize" "\n"
        r"\begin{tabular}{l c c c c c c c c}" "\n"
        r"    \toprule" "\n"
        r"    \multirow{2}{*}{\textbf{Roadset}} & \multicolumn{4}{c}{\textbf{LH2 ($pp$)}} & \multicolumn{4}{c}{\textbf{LD2 ($pd$)}} \\" "\n"
        r"    \cmidrule(lr){2-5} \cmidrule(lr){6-9}" "\n"
        r"    & \textbf{$\chi^2$} & \textbf{ndf} & \textbf{$\chi^2/\text{ndf}$} & \textbf{$p$-value} & \textbf{$\chi^2$} & \textbf{ndf} & \textbf{$\chi^2/\text{ndf}$} & \textbf{$p$-value} \\" "\n"
        r"    \midrule" "\n"
        f"{body_tex}\n"
        r"    \bottomrule" "\n"
        r"\end{tabular}" "\n"
        r"\vspace{0.2cm}" "\n"
        r"\begin{flushleft}" "\n"
        r"\scriptsize" "\n"
        f"\\textbf{{Remark:}} Mean $\\chi^2/\\text{{ndf}}$ for LH2 target is: \\textbf{{{mean_lh2_str}}} and Mean $\\chi^2/\\text{{ndf}}$ for LD2 target is: \\textbf{{{mean_ld2_str}}}.\\\\[0.12cm]\n"
        r"\textcolor{red}{\textbf{Based on the calculations, it is safe to drop systematic due to the road dependancy.}}\\[0.12cm]" "\n"
        r"$p$-values are computed from the right tail of the $\chi^2_\nu$ distribution ($\nu = \text{ndf}$) for $\chi^2 = \sum_i [(y_i - \bar{y}_i)/\sigma_{\text{data},i}]^2$.\\" "\n"
        r"\vspace{0.2cm}" "\n"
        r"\textbf{We will no longer include a systematic error due to the roadset-dependent normalization issue.}" "\n"
        r"\end{flushleft}" "\n"
        r"\normalsize" "\n"
        r"\end{frame}"
    )


def get_single_diff_xsec_slides() -> str:
    lh2_runs23 = (
        "/root/github/e906-development/docs/e906_talks/2026-12-08/"
        "singledifferential_xsec_plots_runs2_3/Runs_2_3_LH2.png"
    )
    lh2_run3 = (
        "/root/github/e906-development/docs/e906_talks/2026-12-08/"
        "singledifferential_xsec_plots_run3/CrossSection_AllRoadsets_LH2_geom_vs_pT.pdf"
    )

    ld2_runs23 = (
        "/root/github/e906-development/docs/e906_talks/2026-12-08/"
        "singledifferential_xsec_plots_runs2_3/Runs_2_3_LD2.png"
    )
    ld2_run3 = (
        "/root/github/e906-development/docs/e906_talks/2026-12-08/"
        "singledifferential_xsec_plots_run3/CrossSection_AllRoadsets_LD2_geom_vs_pT.pdf"
    )

    lh2_chi2_plot = (
        "/root/github/e906-development/docs/e906_talks/2026-12-08/"
        "singledifferential_xsec_plots_run3/CrossSection_AllRoadsets_LH2_geom_vs_pT_chi2.pdf"
    )
    ld2_chi2_plot = (
        "/root/github/e906-development/docs/e906_talks/2026-12-08/"
        "singledifferential_xsec_plots_run3/CrossSection_AllRoadsets_LD2_geom_vs_pT_chi2.pdf"
    )

    _, roadset_summary, per_bin, roadsets_order, pt_bins_order = _load_summary_records(
        CHI2_SUMMARY_CSV, CHI2_SLIDE_TEX
    )
    chi2_per_bin_slide = _build_per_bin_chi2_slide(
        roadset_summary, per_bin, roadsets_order, pt_bins_order
    )
    pvalue_slide = _build_pvalue_slide(roadset_summary, roadsets_order)

    return (
        "\n"
        "% ==========================================\n"
        "% SECTION: SINGLE DIFFERENTIAL CROSS-SECTION VS PT (RUNS 2 & 3 VS RUN 3 ONLY)\n"
        "% ==========================================\n"
        r"\section{Single Differential Cross-Section vs $p_T$ (Runs 2 \& 3 vs Run 3 Only)}" "\n\n"
        r"\subsection{LH2 Single Differential Cross-Section vs $p_T$}" "\n"
        r"\begin{frame}{Run 2 and 3 Vs Run 3 Only: Single Differential Cross-Section vs $p_T$ (LH2)}" "\n"
        r"\begin{columns}[T, onlytextwidth]" "\n"
        r"    \begin{column}{0.49\textwidth}" "\n"
        r"        \centering" "\n"
        r"        \textbf{\scriptsize Run 2 and 3}\\[0.1cm]" "\n"
        f"        \\safeinclude[width=0.95\\textwidth,height=0.68\\textheight,keepaspectratio]{{{lh2_runs23}}}\n"
        r"    \end{column}" "\n"
        r"    \begin{column}{0.49\textwidth}" "\n"
        r"        \centering" "\n"
        r"        \textbf{\scriptsize Run 3 Only}\\[0.1cm]" "\n"
        f"        \\safeinclude[width=0.95\\textwidth,height=0.68\\textheight,keepaspectratio]{{{lh2_run3}}}\n"
        r"    \end{column}" "\n"
        r"\end{columns}" "\n"
        r"\end{frame}" "\n\n"
        r"\subsection{LD2 Single Differential Cross-Section vs $p_T$}" "\n"
        r"\begin{frame}{Run 2 and 3 Vs Run 3 Only: Single Differential Cross-Section vs $p_T$ (LD2)}" "\n"
        r"\begin{columns}[T, onlytextwidth]" "\n"
        r"    \begin{column}{0.49\textwidth}" "\n"
        r"        \centering" "\n"
        r"        \textbf{\scriptsize Run 2 and 3}\\[0.1cm]" "\n"
        f"        \\safeinclude[width=0.95\\textwidth,height=0.68\\textheight,keepaspectratio]{{{ld2_runs23}}}\n"
        r"    \end{column}" "\n"
        r"    \begin{column}{0.49\textwidth}" "\n"
        r"        \centering" "\n"
        r"        \textbf{\scriptsize Run 3 Only}\\[0.1cm]" "\n"
        f"        \\safeinclude[width=0.95\\textwidth,height=0.68\\textheight,keepaspectratio]{{{ld2_run3}}}\n"
        r"    \end{column}" "\n"
        r"\end{columns}" "\n"
        r"\end{frame}" "\n\n"
        r"\subsection{Roadset Consistency $\chi^2$ Test vs Weighted Average}" "\n"
        r"\begin{frame}{$\chi^2$ and $p$-Value Calculation Against Weighted-Average Hypothesis}" "\n"
        r"\small" "\n"
        r"Testing whether roadset $r \in \{\text{RS62},\,\text{RS67},\,\text{RS70}\}$ fluctuates statistically around the hypothesis $\bar{y}_i$ (weighted average) using the data point's uncertainty $\sigma_{\text{data},r,i}$ (without uncertainties on $\bar{y}_i$):" "\n"
        r"\begin{block}{\small 1. Per-Bin and Total $\chi^2$}" "\n"
        r"\vspace{-0.2cm}" "\n"
        r"\begin{equation*}" "\n"
        r"    \sigma_{\text{data},r,i} = \sigma_{\text{stat},r,i}, \qquad" "\n"
        r"    \chi^2_{r,i} = \left(\frac{y_{r,i} - \bar{y}_i}{\sigma_{\text{data},r,i}}\right)^2, \qquad" "\n"
        r"    \chi^2_r = \sum_{i=1}^{N_{\text{bins}}} \chi^2_{r,i}" "\n"
        r"\end{equation*}" "\n"
        r"\end{block}" "\n\n"
        r"\begin{block}{\small 2. Degrees of Freedom and $p$-Value}" "\n"
        r"With $\nu = \text{ndf} = N_{\text{bins}}$ degrees of freedom:" "\n"
        r"\vspace{-0.2cm}" "\n"
        r"\begin{equation*}" "\n"
        r"    p_r = \int_{\chi^2_r}^{\infty} f_{\chi^2_\nu}(t)\,dt = 1 - F_{\chi^2_\nu}(\chi^2_r), \qquad" "\n"
        r"    \frac{\chi^2_r}{\text{ndf}} = \frac{\chi^2_r}{\nu}" "\n"
        r"\end{equation*}" "\n"
        r"\end{block}" "\n"
        r"\begin{itemize}" "\n"
        r"    \item \textbf{We left out the systematic uncertainties because they are likely 100\% correlated between roadsets.}" "\n"
        r"\end{itemize}" "\n"
        r"\normalsize" "\n"
        r"\end{frame}" "\n\n"
        r"\begin{frame}{$\chi^{2}$ test comparison}" "\n"
        r"\begin{columns}[T, onlytextwidth]" "\n"
        r"    \begin{column}{0.49\textwidth}" "\n"
        r"        \centering" "\n"
        r"        \textbf{\scriptsize LH2 ($pp$)}\\[0.1cm]" "\n"
        f"        \\safeinclude[width=0.95\\textwidth,height=0.68\\textheight,keepaspectratio]{{{lh2_chi2_plot}}}\n"
        r"    \end{column}" "\n"
        r"    \begin{column}{0.49\textwidth}" "\n"
        r"        \centering" "\n"
        r"        \textbf{\scriptsize LD2 ($pd$)}\\[0.1cm]" "\n"
        f"        \\safeinclude[width=0.95\\textwidth,height=0.68\\textheight,keepaspectratio]{{{ld2_chi2_plot}}}\n"
        r"    \end{column}" "\n"
        r"\end{columns}" "\n"
        r"\end{frame}" "\n\n"
        f"{chi2_per_bin_slide}\n\n"
        f"{pvalue_slide}\n"
    )


def get_double_diff_pt_mass_slides() -> str:
    plot_base_dir = "/root/github/e906-development/src/xsec_pT_mass/Run_3_only"
    yield_slides_spec = [
        (r"Y^{\text{LH2}}_{\text{total}}", f"{plot_base_dir}/Y_total_LH2.pdf"),
        (r"Y^{\text{LH2}}_{\text{mix}}", f"{plot_base_dir}/Y_mix_LH2.pdf"),
        (r"Y^{\text{LD2}}_{\text{total}}", f"{plot_base_dir}/Y_total_LD2.pdf"),
        (r"Y^{\text{LD2}}_{\text{mix}}", f"{plot_base_dir}/Y_mix_LD2.pdf"),
        (r"Y^{\text{Flask}}_{\text{total}}", f"{plot_base_dir}/Y_total_Flask.pdf"),
        (r"Y^{\text{Flask}}_{\text{mix}}", f"{plot_base_dir}/Y_mix_Flask.pdf"),
    ]

    slides = [
        "\n",
        "% ==========================================\n",
        "% SECTION: DOUBLE DIFFERENTIAL CROSS-SECTION (PT, MASS)\n",
        "% ==========================================\n",
        r"\section{Double Differential Cross-Section ($p_T$, Mass)}" "\n\n",
        r"\begin{frame}[plain,c]" "\n",
        r"    \begin{center}" "\n",
        r"        \begin{beamercolorbox}[sep=12pt,center,shadow=true,rounded=true]{title}" "\n",
        r"            \usebeamerfont{title}\Large Determination of the DY Absolute Double Differential Cross-Section ($p_T$, Mass)\par" "\n",
        r"        \end{beamercolorbox}" "\n",
        r"    \end{center}" "\n",
        r"\end{frame}" "\n\n",
        r"\begin{frame}{Changes made}" "\n",
        r"\scriptsize" "\n",
        r"    \begin{itemize}" "\n",
        r"        \item Recalculated acceptance correction for each roadset using Kenichi's new MC files" "\n",
        r"        \vspace{0.1cm}" "\n",
        r"        \item Recalculated reconstruction efficiencies by using efficiency curves provided by Kenichi for each roadset for both LH2 and LD2 targets" "\n",
        r"    \end{itemize}" "\n",
        r"    \vspace{0.15cm}" "\n",
        r"    \begin{equation}" "\n",
        r"        \frac{\diffd^2\sigma_{pp}}{\diffd p_{T}\,\diffd M} = \frac{1}{\epsilon_{\text{acc}} \mathcal{L} \Delta p_{T} \Delta M}" "\n",
        r"        \left[" "\n",
        r"            \frac{Y^{\text{LH2}}_{\text{total}} - Y^{\text{LH2}}_{\text{mixed}}}{\langle\epsilon^{\text{LH2}}_{\text{signal}}\rangle}" "\n",
        r"            - \frac{I_{\text{LH2}}}{I_{\text{flask}}}" "\n",
        r"            \left( \frac{Y^{\text{flask}}_{\text{total}} - Y^{\text{flask}}_{\text{mixed}}}{\langle\epsilon^{\text{flask}}_{\text{signal}}\rangle} \right)" "\n",
        r"        \right]" "\n",
        r"        \label{eq:modified_cross_section_pt_mass_pp}" "\n",
        r"    \end{equation}" "\n",
        r"    \vspace{0.1em}" "\n",
        r"    \begin{eqnarray}" "\n",
        r"        \frac{\diffd^2\sigma_{pd}}{\diffd p_{T}\,\diffd M} &=& \frac{1}{\epsilon_{\text{acc}} \mathcal{L} \Delta p_{T} \Delta M}" "\n",
        r"        \left(" "\n",
        r"        \left[" "\n",
        r"            \frac{Y^{\text{LD2}}_{\text{total}} - Y^{\text{LD2}}_{\text{mixed}}}{\langle\epsilon^{\text{LD2}}_{\text{signal}}\rangle}" "\n",
        r"            - \frac{I_{\text{LD2}}}{I_{\text{flask}}}" "\n",
        r"            \left( \frac{Y^{\text{flask}}_{\text{total}} - Y^{\text{flask}}_{\text{mixed}}}{\langle\epsilon^{\text{flask}}_{\text{signal}}\rangle} \right)" "\n",
        r"        \right] \right. \nonumber \\" "\n",
        r"        & & \left. - \frac{T_{HD}}{T_{HH}} \frac{I_{\rm LD2}}{I_{\rm LH2}}\left[" "\n",
        r"            \frac{Y^{\text{LH2}}_{\text{total}} - Y^{\text{LH2}}_{\text{mixed}}}{\langle\epsilon^{\text{LH2}}_{\text{signal}}\rangle}" "\n",
        r"            - \frac{I_{\text{LH2}}}{I_{\text{flask}}}" "\n",
        r"            \left( \frac{Y^{\text{flask}}_{\text{total}} - Y^{\text{flask}}_{\text{mixed}}}{\langle\epsilon^{\text{flask}}_{\text{signal}}\rangle} \right)" "\n",
        r"        \right]" "\n",
        r"        \right)" "\n",
        r"        \label{eq:modified_cross_section_pt_mass_pd}" "\n",
        r"    \end{eqnarray}" "\n",
        r"\normalsize" "\n",
        r"\end{frame}" "\n\n",
    ]

    for slide_title, plot_path in yield_slides_spec:
        slides.append(
            f"\\begin{{frame}}{{{slide_title}}}\n"
            r"    \centering" "\n"
            f"    \\safeinclude[width=0.90\\textwidth,height=0.72\\textheight,keepaspectratio]{{{plot_path}}}\n"
            r"\end{frame}" "\n\n"
        )

    return "".join(slides)


def get_end_efficiency_and_corrected_slides() -> str:
    plot_base_dir = "/root/github/e906-development/src/xsec_pT_mass/Run_3_only"
    end_slides_spec = [
        (r"<\epsilon^{\text{LH2}}_{\text{Signal}}>", f"{plot_base_dir}/E_final_signal_LH2.pdf"),
        (r"<\epsilon^{\text{LD2}}_{\text{Signal}}>", f"{plot_base_dir}/E_final_signal_LD2.pdf"),
        (r"<\epsilon^{\text{Flask}}_{\text{Signal}}>", f"{plot_base_dir}/E_final_signal_Flask.pdf"),
        (r"Y^{\text{LH2}}_{\text{corrected}}", f"{plot_base_dir}/Y_corrected_LH2.pdf"),
        (r"Y^{\text{LD2}}_{\text{corrected}}", f"{plot_base_dir}/Y_corrected_LD2.pdf"),
        (r"Y^{\text{Flask}}_{\text{corrected}}", f"{plot_base_dir}/Y_corrected_Flask.pdf"),
        (r"Y^{\text{LH2}}_{\text{signal}}", f"{plot_base_dir}/Y_corrected_Subtracted_LH2.pdf"),
        (r"Y^{\text{LD2}}_{\text{signal}}", f"{plot_base_dir}/Y_corrected_Subtracted_LD2.pdf"),
    ]

    slides = [
        "\n",
        "% ==========================================\n",
        "% SECTION: SIGNAL EFFICIENCIES AND CORRECTED/SIGNAL YIELDS\n",
        "% ==========================================\n",
    ]

    for slide_title, plot_path in end_slides_spec:
        slides.append(
            f"\\begin{{frame}}{{{slide_title}}}\n"
            r"    \centering" "\n"
            f"    \\safeinclude[width=0.90\\textwidth,height=0.72\\textheight,keepaspectratio]{{{plot_path}}}\n"
            r"\end{frame}" "\n\n"
        )

    return "".join(slides)


def get_double_diff_xsec_pt_slides() -> str:
    plot_base_dir = "/root/github/e906-development/src/xsec_pT_mass/Run_3_only"
    pt_bins = [
        ("0.00", "0.32"),
        ("0.32", "0.49"),
        ("0.49", "0.63"),
        ("0.63", "0.77"),
        ("0.77", "0.95"),
        ("0.95", "1.18"),
        ("1.18", "1.80"),
    ]

    slides = [
        "\n",
        "% ==========================================\n",
        "% SECTION: DOUBLE DIFFERENTIAL CROSS-SECTION PLOTS VS MASS IN PT BINS\n",
        "% ==========================================\n",
    ]

    for target in ["LH2", "LD2"]:
        for pt_min, pt_max in pt_bins:
            plot_path = f"{plot_base_dir}/CrossSection_{target}_pT_{pt_min}_{pt_max}_GeoCenter.pdf"
            slide_title = f"{target} Cross-Section plot for {pt_min} < p_T < {pt_max} GeV"
            slides.append(
                f"\\begin{{frame}}{{{slide_title}}}\n"
                r"    \centering" "\n"
                f"    \\safeinclude[width=0.90\\textwidth,height=0.72\\textheight,keepaspectratio]{{{plot_path}}}\n"
                r"\end{frame}" "\n\n"
            )

    return "".join(slides)


def get_cross_section_ratio_pt_slides() -> str:
    plot_base_dir = "/root/github/e906-development/src/xsec_pT_mass/Run_3_only"
    pt_bins = [
        ("0.00", "0.32"),
        ("0.32", "0.49"),
        ("0.49", "0.63"),
        ("0.63", "0.77"),
        ("0.77", "0.95"),
        ("0.95", "1.18"),
        ("1.18", "1.80"),
    ]

    slides = [
        "\n",
        "% ==========================================\n",
        "% SECTION: CROSS-SECTION RATIO PLOTS VS MASS IN PT BINS\n",
        "% ==========================================\n",
    ]

    for pt_min, pt_max in pt_bins:
        plot_path = f"{plot_base_dir}/CrossSection_Ratio_LD2_over_2LH2_pT_{pt_min}_{pt_max}_GeoCenter.pdf"
        slide_title = rf"Cross-Section Ratio $\sigma_{{pd}}/2\sigma_{{pp}}$ {pt_min} < $p_T$ < {pt_max}"
        slides.append(
            f"\\begin{{frame}}{{{slide_title}}}\n"
            r"    \centering" "\n"
            f"    \\safeinclude[width=0.90\\textwidth,height=0.72\\textheight,keepaspectratio]{{{plot_path}}}\n"
            r"\end{frame}" "\n\n"
        )

    return "".join(slides)


def get_procedure_and_comparison_slides() -> str:
    procedure_slides = [
        ("Cross-Section Calculation Procedure (Individual Roadset)", "DY_CrossSection_Pipeline.pdf"),
        ("Cross-Section Calculation Procedure (Weighted Average)", "DY_WeightedAvg_Chi2_Pipeline.pdf"),
        ("Cross-Section Calculation Procedure (Merged-Roadsets)", "DY_2D_CrossSection_Pipeline.pdf"),
    ]

    comparison_slides = [
        (
            "Cross-Section Comparison (LH2)",
            "CrossSection_LH2_geom_vs_pT.pdf",
            "./singledifferential_xsec_plots_run3/CrossSection_AllRoadsets_LH2_geom_vs_pT.pdf",
        ),
        (
            "Cross-Section Comparison (LD2)",
            "CrossSection_LD2_geom_vs_pT.pdf",
            "./singledifferential_xsec_plots_run3/CrossSection_AllRoadsets_LD2_geom_vs_pT.pdf",
        ),
        (
            "Weighted Average Vs Merged Cross-Sections",
            "./weightedVsMergedXSecPlots/c_wavg_vs_mrg62_67_70_LH2_geom_stat_only.pdf",
            "./weightedVsMergedXSecPlots/c_wavg_vs_mrg62_67_70_LD2_geom_stat_only.pdf",
        ),
    ]

    slides = [
        "\n",
        "% ==========================================\n",
        "% SECTION: CALCULATION PROCEDURES AND CROSS-SECTION COMPARISONS\n",
        "% ==========================================\n",
        r"\section{Calculation Procedures and Cross-Section Comparisons}" "\n\n",
    ]

    for slide_title, diagram_path in procedure_slides:
        slides.append(
            f"\\begin{{frame}}{{{slide_title}}}\n"
            r"    \centering" "\n"
            f"    \\safeinclude[width=0.90\\textwidth,height=0.72\\textheight,keepaspectratio]{{{diagram_path}}}\n"
            r"\end{frame}" "\n\n"
        )

    for slide_title, left_plot, right_plot in comparison_slides:
        slides.append(
            f"\\begin{{frame}}{{{slide_title}}}\n"
            r"\begin{columns}[T, onlytextwidth]" "\n"
            r"    \begin{column}{0.49\textwidth}" "\n"
            r"        \centering" "\n"
            f"        \\safeinclude[width=0.95\\textwidth,height=0.70\\textheight,keepaspectratio]{{{left_plot}}}\n"
            r"    \end{column}" "\n"
            r"    \begin{column}{0.49\textwidth}" "\n"
            r"        \centering" "\n"
            f"        \\safeinclude[width=0.95\\textwidth,height=0.70\\textheight,keepaspectratio]{{{right_plot}}}\n"
            r"    \end{column}" "\n"
            r"\end{columns}" "\n"
            r"\end{frame}" "\n\n"
        )

    return "".join(slides)


def get_conclusions_and_next_steps_slide() -> str:
    return (
        "\n"
        "% ==========================================\n"
        "% SECTION: CONCLUSIONS AND NEXT STEPS\n"
        "% ==========================================\n"
        r"\section{Conclusions and Next Steps}" "\n\n"
        r"\begin{frame}{Conclusions and Next Steps}" "\n"
        r"    \begin{itemize}" "\n"
        r"        \setlength\itemsep{1em}" "\n"
        r"        \item Based on $\chi^2/\text{ndf}$ calculations and $p$-values, it is safe to drop the systematic due to the road dependancy" "\n"
        r"        \item Need to complete the cross-section plots by including unfolding (work on progress)" "\n"
        r"        \item Submitting the technote exclusive to run 3 results and request ``Preliminary'' approval" "\n"
        r"    \end{itemize}" "\n"
        r"\end{frame}" "\n"
    )


def main():
    # Target Bin Configuration
    XF_BINS = np.round(np.arange(-0.05, 0.90, 0.05), 2)

    # Configuration
    TEX_FILE = OUTPUT_TEX
    PLOT_TYPE = "GeoCenter"  # Matches the Canvas names generated by analyzer.py

    # Absolute path to where the plots are generated
    IMAGE_DIR = "/root/github/e906-development/src/CalculateDoubleDifferentialCrossSection/RS57-70_with_unfolding/"

    with open(TEX_FILE, "w", encoding="utf-8") as f:
        # --- PREAMBLE ---
        f.write(r"""\documentclass[aspectratio=169, 10pt]{beamer}

\usetheme{Madrid}
\usecolortheme{default}

\usepackage[utf8]{inputenc}
\usepackage[T1]{fontenc}
\usepackage{graphicx}
\usepackage{multicol}
\usepackage{multirow}
\usepackage{amsmath, amssymb}
\usepackage{booktabs}
\usepackage{longtable}
\usepackage{array}
\usepackage{hyperref}
\usepackage{xcolor}

\newcommand{\diffd}{\mathrm{d}}

\setbeamertemplate{navigation symbols}{}
\setbeamertemplate{caption}[numbered]

% Safe image inclusion helper: renders plot if present, or a placeholder box if missing
\newcommand{\safeinclude}[2][width=0.88\textwidth,height=0.70\textheight,keepaspectratio]{%
    \IfFileExists{#2}{%
        \includegraphics[#1]{#2}%
    }{%
        \fbox{\parbox[c][0.35\textheight][c]{0.88\textwidth}{\centering \tiny \textbf{File not found:}\\ \texttt{\detokenize{#2}}}}%
    }%
}

\title[Road-dependancy systematic]{The Systematic for the road dependancy and the double differential cross-section results (p_T, Mass)}
\author{Chatura Kuruppu}
\institute{New Mexico State University\\ \vspace{0.1cm} SeaQuest Experiment (E906)}
\date{\today}

\begin{document}

% --- TITLE SLIDE ---
\begin{frame}
    \titlepage
\end{frame}

% --- OVERVIEW SLIDE ---
\begin{frame}[fragile]{Overview and The Kinematic Phase Space}
    \begin{itemize}
        \item Necessity of road-dependancy systematic
        \item Double Differential Cross-Section results (pT, Mass)
    \end{itemize}
    
    \vspace{0.3cm}
    \textbf{Kinematic Phase Space:}
    \begin{small}
    \begin{verbatim}
MASS_BINS = [4.2, 4.5, 4.8, 5.1, 5.4, 5.7, 6.0, 6.3, 6.6, 6.9, 7.5, 8.8, 10.0]
PT_BINS   = [0.0, 0.32, 0.49, 0.63, 0.77, 0.95, 1.18, 1.8]
XF_BINS   = [0.00, 0.05, 0.10, ..., 0.80,]
    \end{verbatim}
    \end{small}
\end{frame}

% ==========================================
% SECTION: INPUT FILES USED
% ==========================================
\section{Events from Runs 2 and 3 (Input Files Used)}

% --- INPUT FILES SLIDE ---
\begin{frame}{Events from runs 2 and 3 (Input Files Used)}
\textbf{Note:} Currently using all the runs saved in runs 2 and 3.
\vspace{0.3cm}
\tiny\\
\textbf{Harsha's ROOT files:} \\
\texttt{/seaquest/users/harshaka/e906\_project/e906-root-ana/work\_gpvm/scripts/results\_runFinalTree/merged\_results\_e906\_mixing/:}
\begin{multicols}{2}
\begin{itemize}
    \item \texttt{merged\_RS57\_LH2\_1\_1138.root}
    \item \texttt{merged\_RS57\_LD2\_3\_1138.root}
    \item \texttt{merged\_RS57\_Empty\_2\_1138.root}
    \item \texttt{merged\_RS59\_LH2\_1\_465.root}
    \item \texttt{merged\_RS59\_LD2\_3\_466.root}
    \item \texttt{merged\_RS59\_Empty\_2\_466.root}
    \item \texttt{merged\_RS62\_LH2\_1\_1234.root}
    \item \texttt{merged\_RS62\_LD2\_3\_1237.root}
    \item \texttt{merged\_RS62\_Empty\_2\_1234.root}
    \item \texttt{merged\_RS70\_LH2\_1\_264.root}
    \item \texttt{merged\_RS70\_LD2\_3\_266.root}
    \item \texttt{merged\_RS70\_Empty\_2\_267.root}
\end{itemize}
\end{multicols}
\textbf{Abi's ROOT files:} \\
\texttt{/seaquest/users/apun/e906\_projects/rs67\_merged\_files/:}
\begin{multicols}{1}
\begin{itemize}
    \item \texttt{merged\_RS67\_3089LH2.root}
    \item \texttt{merged\_RS67\_3089LD2.root}
    \item \texttt{merged\_RS67\_3089flask.root}
\end{itemize}
\end{multicols}

\normalsize
\end{frame}

% ==========================================
% SECTION: EVENT SELECTION APPLIED
% ==========================================
\section{Event Selection Applied}

\begin{frame}{Event Selection Applied}
\scriptsize
\textbf{Chuck Cuts (\texttt{DocDB2111-V42})} with \texttt{beam\_offset} $= 1.6\text{ cm}$ if $runID \ge 11000$ else: $=0.4\text{ cm}$ and mass \texttt{cut} $= 4.2\text{ GeV}/c^2$:
\vspace{-0.15cm}
\begin{columns}[T, onlytextwidth]
    % Left Column: Dimuon & Single Track Cuts
    \begin{column}{0.49\textwidth}
        \begin{block}{\scriptsize Dimuon Cuts (\texttt{dimuon\_cut\_2111\_v42})}
            \tiny
            \begin{itemize}
                \item \textbf{Vertex:} $|dx| < 0.25$, $|dy - 1.6| < 0.22$, $-280 < dz < -5\text{ cm}$
                \item \textbf{Transverse Vertex:} $dx^2 + (dy - 1.6)^2 < 0.06\text{ cm}^2$
                \item \textbf{Momentum:} $|dp_x| < 1.8$, $|dp_y| < 2.0$, $dp_x^2 + dp_y^2 < 5.0\text{ (GeV}/c)^2$, $38 < dp_z < 116\text{ GeV}/c$
                \item \textbf{Kinematics:} $4.2 < \text{mass} < 8.8\text{ GeV}/c^2$, $-0.1 < x_F < 0.95$, $0.05 < x_T \le 0.58$, $|\cos\theta| < 0.5$
                \item \textbf{Fit \& Separation:} $|\text{trackSeparation}| < 270\text{ cm}$, $\chi^2_{\text{dimuon}} < 18$
            \end{itemize}
        \end{block}

        \begin{block}{\scriptsize Single Track Cuts (\texttt{track1\_cut} \& \texttt{track2\_cut}, $i=1,2$)}
            \tiny
            \begin{itemize}
                \item \textbf{Target/Dump $\chi^2$:} $\chi^2_{i,\text{target}} < 15$, $\chi^2_{i,\text{target}} < 1.5\chi^2_{i,\text{upstream}}$, $\chi^2_{i,\text{target}} < 1.5\chi^2_{i,\text{dump}}$
                \item \textbf{Track Quality:} $\text{nHits}_i > 13$, $\chi^2_i / (\text{nHits}_i - 5) < 12$, $-320 < z_{i,v} < -5\text{ cm}$
                \item \textbf{Apertures:} $x_{i,t}^2 + (y_{i,t} - 1.6)^2 < 320$, $16 < x_{i,d}^2 + (y_{i,d} - 1.6)^2 < 1100\text{ cm}^2$
                \item \textbf{Station 1 \& 3:} $9 < p_{z,i}^{\text{st1}} < 75$, $|p_{y,i}^{\text{st1}}| > 0.02\text{ GeV}/c$, $y_{i,\text{st1}}/y_{i,\text{st3}} < 1$, $y_{i,\text{st1}} \cdot y_{i,\text{st3}} > 0$
                \item \textbf{$\Delta p$ Matching:} $||p_{x,i}^{\text{st1}} - p_{x,i}^{\text{st3}}|0.416| < 0.008$, $|p_{y,i}^{\text{st1}} - p_{y,i}^{\text{st3}}| < 0.008$, $|p_{z,i}^{\text{st1}} - p_{z,i}^{\text{st3}}| < 0.08$
            \end{itemize}
        \end{block}
    \end{column}

    % Right Column: Combined Tracks, Occupancy, and Fiducial Cuts
    \begin{column}{0.49\textwidth}
        \begin{block}{\scriptsize Track Pair Cuts (\texttt{tracks\_cut\_2111\_v42})}
            \tiny
            \begin{itemize}
                \item $|\chi^2_{1,\text{target}} + \chi^2_{2,\text{target}} - \chi^2_{\text{dimuon}}| < 2.0$
                \item $y_{1,\text{st3}} \cdot y_{2,\text{st3}} < 0$ (opposite top/bottom halves, no beam offset)
                \item $\text{nHits}_1 + \text{nHits}_2 > 29$ and $\text{nHits1St1} + \text{nHits2St1} > 8$
                \item $|x_{1,\text{st1}} + x_{2,\text{st1}}| < 42\text{ cm}$
            \end{itemize}
        \end{block}

        \begin{block}{\scriptsize Occupancy Cuts (\texttt{occ\_cut\_2111\_v42})}
            \tiny
            \begin{itemize}
                \item $D_1 < 400$, $D_2 < 400$, $D_3 < 400$
                \item $D_1 + D_2 + D_3 < 1000$
                %\item \textit{Note:} Intensity cuts (\texttt{intensity\_cut\_2111\_v42}) are not applied.
            \end{itemize}
        \end{block}

        \begin{alertblock}{\scriptsize Additional Cuts Applied}
            \tiny
            \begin{itemize}
                \item \textbf{Kinematic Fid. Cut:} $(4.2 < \text{mass} < 8.8\text{ GeV}/c^2) \ \& \ (0.0 < x_F < 0.8) \ \& \ (0 < p_T < 1.8\text{ GeV}/c)$
                \item \textbf{L1 Trigger Match:} Track-level L1 trigger check for \texttt{roadID}
            \end{itemize}
        \end{alertblock}
    \end{column}
\end{columns}
\normalsize
\end{frame}

% --- POT VALUES SLIDE ---
\begin{frame}{Run 03 POT values Used}
\begin{table}
    \centering
    \renewcommand{\arraystretch}{1.3}
    \begin{tabular}{|c|c|c|c|}
        \hline
        \textbf{Roadset} & \textbf{LH2} & \textbf{LD2} & \textbf{Flask} \\ \hline
        %57 & $3.533324 \times 10^{16}$ & $1.768358 \times 10^{16}$ & $3.918550 \times 10^{15}$ \\ \hline
        %59 & $9.365986 \times 10^{15}$ & $4.319952 \times 10^{15}$ & $1.010350 \times 10^{15}$ \\ \hline
        62 & $5.281659 \times 10^{16}$ & $2.382899 \times 10^{16}$ & $1.097456 \times 10^{16}$ \\ \hline
        67 & $1.611435 \times 10^{17}$ & $7.694541 \times 10^{16}$ & $3.662417 \times 10^{16}$ \\ \hline
        70 & $1.785745 \times 10^{16}$ & $8.752588 \times 10^{15}$ & $3.841280 \times 10^{15}$ \\ \hline
    \end{tabular}
\end{table}
\vspace{0.3cm}
\footnotesize
\textbf{Note:} POT Values from runs mixed by Harsha in \href{https://seaquest-docdb.fnal.gov/cgi-bin/sso/ShowDocument?docid=11524}{DocDB 11524}.
\normalsize
\end{frame}
""")

        # --- SINGLE DIFFERENTIAL CROSS SECTION & CHI^2 SLIDES ---
        f.write(get_single_diff_xsec_slides())

        # --- DOUBLE DIFFERENTIAL CROSS SECTION (PT, MASS) SLIDES ---
        f.write(get_double_diff_pt_mass_slides())

        # --- END SIGNAL EFFICIENCY AND CORRECTED/SIGNAL YIELD SLIDES ---
        f.write(get_end_efficiency_and_corrected_slides())

        # --- DOUBLE DIFFERENTIAL CROSS SECTION PLOTS VS MASS IN PT BINS ---
        f.write(get_double_diff_xsec_pt_slides())

        # --- CROSS-SECTION RATIO PLOTS VS MASS IN PT BINS ---
        f.write(get_cross_section_ratio_pt_slides())

        # --- CALCULATION PROCEDURES AND CROSS-SECTION COMPARISONS ---
        f.write(get_procedure_and_comparison_slides())

        # --- CONCLUSIONS AND NEXT STEPS SLIDE ---
        f.write(get_conclusions_and_next_steps_slide())

        f.write("\n\\end{document}\n")

    print(f"Successfully generated beamer source: {TEX_FILE}")


if __name__ == "__main__":
    main()