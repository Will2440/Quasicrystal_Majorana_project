# Data Processing

## Overview
This folder <simulations/data_processing> contains dedicated scripts for making the data generated in <data_collection/> readable (conversion from folder of .bson files to usable DataFrames) and doing the necessary manipulation to make plots of interest or further calculations.

## Folder Contents
This folder contains the following scripts
- bson_unpacker.jl
  - This script contains the main function -- unpack_bason_standard() -- and its auxilliaries needed to unpack the structure of .bson files produced by the <data_collection> scripts.
- standard_plotting.jl
  - This script contains generic plotting functions for 1D lines and 2D heatmaps where the variables can be chosen on the function call using Symbols == the DataFrame Key for that variable.
  - There are further functions which execute standard applications of these generic functions in one go for a quick view of the results.
- abundance.jl
  - This script contains the essential code to calculate and save the adundance of MBS phase.
- ipr_fitting.jl
  - This script contains the essential code to generate N vs. ipr plots with different fits (exponential, 1/N or none) to datasets corresponding to different values of mu. This is useful to demonstrate state localisation.
- spectral_localiser_processing/plot_avg_x0_invariant_gap.jl
  - Creates side-by-side spectral-localiser invariant and gap heatmaps versus mu and log10(kappa), averaging equally over available x0 values; the gap color is log10(mean gap). Its defaults combine the matching app-data sweeps, preferring earlier directories and using later ones to fill missing observations. The plotted grid uses the first sweep's kappa values; cells still missing are filled with the nearest observed kappa at the same mu, measured in log10(kappa), only within one primary-grid step. The merged JLD2 grid records patched flags, donor kappas, and source bitmasks; the exact-coordinate union and coverage report are also saved.
- spectral_localiser_processing/analyze_mp_logodds_trends.jl
  - Compares original MP-versus-L trend phases with Theil-Sen slopes of `log((1+MP)/(-MP))` over the full saved mu grid, and plots the signed slopes and gradient-colored transition regions. It saves log- and linear-L variants for mu=1.85-1.90, including progression plots with either balanced sign halves or an asymmetric actual-gradient axis, plus a matching gradient colorbar. The default excludes MP values within `1e-6` of either bound, as well as values outside [-1, 0]; fewer than three usable sizes or a zero slope is unclassified. Output CSVs record exclusions, direction agreement, transition brackets (including unclassified points between endpoints), and sensitivity to several boundary tolerances. The default tolerance is a numerical cutoff, not a measured uncertainty.


## Usage Notes

- Run bson_unpacker.jl by itself to display the DataFrame in the terminal for a quick check.
- Use the unpack_bason_standard() function from bson_unpacker.jl in any other plotting or processing function to obtain the standard form of the DataFrame for that dataset in the present working memory of the script.
- Run the merged x0-averaged spectral-localiser heatmaps with `julia simulations/data_processing/spectral_localiser_processing/plot_avg_x0_invariant_gap.jl [data_directory ...] [--output output_directory]`. Directories are processed in order of precedence.
- Run the log-odds comparison with `julia simulations/data_processing/spectral_localiser_processing/analyze_mp_logodds_trends.jl [analysis_dir] [output_dir] [boundary_tolerance]`. All available sizes determine each slope; the selected transition plot omits L ranks 2, 5, 7, 9, 13, and 16 only from the displayed curves. The script reads the existing averaged-curve and original-diagnostic CSVs and saves separate outputs without changing them.