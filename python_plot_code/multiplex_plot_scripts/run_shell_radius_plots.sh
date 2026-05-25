#!/bin/bash
python3 run_plot_radius_wise_feature_group_plots.py --feature_type density >& log_plots_ratio_data_20230327_mean_density.txt
python3 run_plot_radius_wise_feature_group_plots.py --feature_type min >& log_plots_ratio_data_20230327_mean_of_min_distance.txt
python3 run_plot_radius_wise_feature_group_plots.py --feature_type mean >& log_plots_ratio_data_20230327_mean_of_mean_distance.txt
cat ../plots/consolidated/radius_wise_plots/sns_spatial_mean_of_*/pair*.csv > ../plots/consolidated/radius_wise_plots/all_pair_information.csv
echo "Done" 