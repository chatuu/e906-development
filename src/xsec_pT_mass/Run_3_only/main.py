"""
main.py
Execution script orchestrating Drell-Yan Analysis.
"""

from rich.console import Console
from rich.progress import Progress, SpinnerColumn, BarColumn, TextColumn
import config
from analyzer import DYCrossSectionAnalyzer


def main():
    console = Console()

    # --- Input Files mapped by Roadset (RS62, RS67, RS70) ---
    lh2_files = {
        "RS62": "/root/github/e906-development/ROOTFiles/truncated_root_files/run_3/merged_RS62_3089_LH2_recoeff_hodoeff_unfolding_new.root",
        "RS67": "/root/github/e906-development/ROOTFiles/truncated_root_files/run_3/merged_RS67_3089_LH2_recoeff_hodoeff_unfolding_new.root",
        "RS70": "/root/github/e906-development/ROOTFiles/truncated_root_files/run_3/merged_RS70_3089_LH2_recoeff_hodoeff_unfolding_new.root",
    }

    ld2_files = {
        "RS62": "/root/github/e906-development/ROOTFiles/truncated_root_files/run_3/merged_RS62_3089_LD2_recoeff_hodoeff_unfolding_new.root",
        "RS67": "/root/github/e906-development/ROOTFiles/truncated_root_files/run_3/merged_RS67_3089_LD2_recoeff_hodoeff_unfolding_new.root",
        "RS70": "/root/github/e906-development/ROOTFiles/truncated_root_files/run_3/merged_RS70_3089_LD2_recoeff_hodoeff_unfolding_new.root",
    }

    flask_files = {
        "RS62": "/root/github/e906-development/ROOTFiles/truncated_root_files/run_3/merged_RS62_3089_Empty_recoeff_hodoeff_unfolding_new.root",
        "RS67": "/root/github/e906-development/ROOTFiles/truncated_root_files/run_3/merged_RS67_3089_Flask_recoeff_hodoeff_unfolding_new.root",
        "RS70": "/root/github/e906-development/ROOTFiles/truncated_root_files/run_3/merged_RS70_3089_Empty_recoeff_hodoeff_unfolding_new.root",
    }

    # 1. Print Config
    config.print_physics_constants()
    console.print("\n[bold blue]Initializing DY Cross-Section Analyzer for RS62-70...[/bold blue]")

    # 2. Setup Progress Bar for multi-stage processing
    with Progress(
        SpinnerColumn(),
        TextColumn("[progress.description]{task.description}"),
        BarColumn(),
        TextColumn("[progress.percentage]{task.percentage:>3.0f}%"),
        console=console
    ) as progress:

        # Define Tasks
        task_kin = progress.add_task("[cyan]Extracting Kinematics & Plotting Mass...", total=100)
        task_sub = progress.add_task("[magenta]Subtracting Yields & Flask Backgrounds...", total=100)
        task_xsec = progress.add_task("[green]Calculating Absolute Cross-Sections...", total=100)
        task_latex = progress.add_task("[yellow]Generating LaTeX Appendix...", total=100)

        # Stage 1: Instantiate OOP Analyzer with roadset-mapped files and efficiency NPZ curves
        analyzer = DYCrossSectionAnalyzer(
            lh2_files=lh2_files,
            ld2_files=ld2_files,
            flask_files=flask_files,
            acceptance_files=config.ACCEPTANCE_FILES,
            efficiency_npz_files=config.EFFICIENCY_NPZ_FILES,
            out_filename="All_XSec_Objects.root"
        )

        # Stage 2: Kinematics (Files are read, filtered, digitized per roadset/target curve, and concatenated here)
        analyzer.process_kinematics()
        progress.update(task_kin, completed=100)

        # Stage 3: Subtractions (Handled inside calculate_cross_sections)
        progress.update(task_sub, completed=100)

        # Stage 4: Cross Sections (Applies roadset-specific PoT-weighted acceptance corrections)
        analyzer.calculate_cross_sections()
        progress.update(task_xsec, completed=100)

        # Stage 5: LaTeX Generation
        analyzer.generate_latex_appendix()
        progress.update(task_latex, completed=100)

    # 3. Finalize
    analyzer.finalize()
    console.print("\n[bold green]✔ All histograms, tables, cross-section plots, and overlays generated successfully.[/bold green]")


if __name__ == "__main__":
    main()