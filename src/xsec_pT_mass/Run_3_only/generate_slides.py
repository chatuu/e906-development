#!/usr/bin/env python3
"""
Generate LaTeX Beamer presentation for SeaQuest E906 Double Differential
Cross-Section Measurements as a function of pT and Mass bins.
"""

from pathlib import Path
from typing import List, Tuple


def get_preamble() -> str:
    return r"""\documentclass[aspectratio=169, 10pt]{beamer}

\usetheme{Madrid}
\usecolortheme{default}

\usepackage[utf8]{inputenc}
\usepackage[T1]{fontenc}
\usepackage{lmodern}
\usepackage{amsmath, amssymb}
\usepackage{graphicx}
\usepackage{booktabs}
\usepackage{multicol}
\usepackage{hyperref}

\hypersetup{
    colorlinks=true,
    urlcolor=blue,
    linkcolor=white
}

% Clean navigation symbols
\setbeamertemplate{navigation symbols}{}
\setbeamertemplate{footline}[frame number]

% Metadata
\title[Double Diff. DY Cross-Section ($p_T$, Mass)]{Double Differential Cross-Section Measurements as a function of $p_T$ and Mass bins}
\author{Chatura Kuruppu}
\institute[NMSU]{New Mexico State University}
\date{\today}

\begin{document}

% ==========================================
% TITLE SLIDE
% ==========================================
\begin{frame}[plain]
    \titlepage
\end{frame}
"""


def get_overview_slide() -> str:
    return r"""
% ==========================================
% SECTION: OVERVIEW
% ==========================================
\section{Overview}

\begin{frame}{Overview}
    \begin{itemize}
        \item We presented the proposal to move forward with Run 3 data to the SeaQuest collaboration on 2026-11-17 (\href{https://seaquest-docdb.fnal.gov/cgi-bin/sso/RetrieveFile?docid=11679}{docDB 11679}).
        \item We intend to calculate following cross-section results with run 3 data:
        \begin{itemize}
            \item Single Differential cross-section as a function of $p_T$
            \item Double Differential cross-section as a function of Mass and $x_F$
            \item Double Differential cross-section as a function of Mass and $p_T$
        \end{itemize}
    \end{itemize}
\end{frame}
"""


def get_input_files_slide() -> str:
    return r"""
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
"""


def get_event_selection_slide() -> str:
    return r"""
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
"""


def get_pre_pt_slides(plot_dir: str = ".") -> str:
    pdf_files = [
        "Y_total_LH2.pdf",
        "Y_mix_LH2.pdf",
        "Y_total_LD2.pdf",
        "Y_mix_LD2.pdf",
        "Y_total_Flask.pdf",
        "Y_mix_Flask.pdf",
        "E_final_signal_LH2.pdf",
        "E_final_signal_LD2.pdf",
        "E_final_signal_Flask.pdf",
        "Y_corrected_Subtracted_LD2.pdf",
        "Y_corrected_Subtracted_LH2.pdf",
    ]

    base_dir = plot_dir.rstrip("/")
    lines = [
        "\n% ==========================================",
        "% SECTION: YIELDS, SIGNAL, AND SUBTRACTED PLOTS",
        "% ==========================================",
        "\\section{Yields, Signal, and Subtracted Plots}",
    ]

    for filename in pdf_files:
        stem = Path(filename).stem
        latex_title = stem.replace("_", r"\_")
        filepath = f"{base_dir}/{filename}" if plot_dir != "." else filename
        lines.append(
            f"""
\\begin{{frame}}{{{latex_title}}}
    \\centering
    \\includegraphics[width=0.92\\textwidth, height=0.82\\textheight, keepaspectratio]{{{filepath}}}
\\end{{frame}}"""
        )

    return "\n".join(lines)


def get_plot_slides(target: str, pt_bins: List[Tuple[str, str]], plot_dir: str = ".") -> str:
    base_dir = plot_dir.rstrip("/")
    lines = [
        "\n% ==========================================",
        f"% SECTION: {target} CROSS-SECTION PLOTS",
        "% ==========================================",
        f"\\section{{{target} Cross-Section Results}}",
    ]

    for pt_min, pt_max in pt_bins:
        filename = f"CrossSection_{target}_pT_{pt_min}_{pt_max}_GeoCenter_with_logo.pdf"
        filepath = f"{base_dir}/{filename}" if plot_dir != "." else filename
        frame_title = f"{target} ${pt_min} < p_T < {pt_max}$"
        lines.append(
            f"""
\\begin{{frame}}{{{frame_title}}}
    \\centering
    \\includegraphics[width=0.92\\textwidth, height=0.82\\textheight, keepaspectratio]{{{filepath}}}
\\end{{frame}}"""
        )

    return "\n".join(lines)


def get_closing() -> str:
    return r"""
\end{document}
"""


def build_tex(output_tex: str = "double_diff_xsec_pt_mass.tex", plot_dir: str = ".") -> None:
    pt_bins = [
        ("0.00", "0.32"),
        ("0.32", "0.49"),
        ("0.49", "0.63"),
        ("0.63", "0.77"),
        ("0.77", "0.95"),
        ("0.95", "1.18"),
        ("1.18", "1.80"),
    ]

    content_parts = [
        get_preamble(),
        get_overview_slide(),
        get_input_files_slide(),
        get_event_selection_slide(),
        get_pre_pt_slides(plot_dir=plot_dir),
        get_plot_slides("LH2", pt_bins, plot_dir=plot_dir),
        get_plot_slides("LD2", pt_bins, plot_dir=plot_dir),
        get_closing(),
    ]

    tex_path = Path(output_tex)
    tex_path.write_text("".join(content_parts), encoding="utf-8")
    print(f"[INFO] Successfully generated LaTeX file: {tex_path.resolve()}")


if __name__ == "__main__":
    build_tex(output_tex="double_diff_xsec_pt_mass.tex", plot_dir=".")