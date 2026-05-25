#!/bin/bash
python3 run_multiplex_clustering_analysis.py --batch 4 --feature_type All >& log_plots_correlation_umap_20230719_All.txt
python3 run_multiplex_clustering_analysis.py --batch 4 --feature_type min_800 >& log_plots_correlation_umap_20230719_min_800.txt

python3 run_multiplex_clustering_analysis.py --batch 4 --feature_type mean_800 >& log_plots_correlation_umap_20230719_mean_800.txt
python3 run_multiplex_clustering_analysis.py --batch 4 --feature_type density_800 >& log_plots_correlation_umap_20230719_density_800.txt
python3 run_multiplex_clustering_analysis.py --batch 4 --feature_type min_200 >& log_plots_correlation_umap_20230719_min_200.txt
python3 run_multiplex_clustering_analysis.py --batch 4 --feature_type mean_200 >& log_plots_correlation_umap_20230719_mean_200.txt
python3 run_multiplex_clustering_analysis.py --batch 4 --feature_type density_200 >& log_plots_correlation_umap_20230719_density_200.txt
python3 run_multiplex_clustering_analysis.py --batch 4 --feature_type min_400 >& log_plots_correlation_umap_20230719_min_400.txt
python3 run_multiplex_clustering_analysis.py --batch 4 --feature_type mean_400 >& log_plots_correlation_umap_20230719_mean_400.txt
python3 run_multiplex_clustering_analysis.py --batch 4 --feature_type density_400 >& log_plots_correlation_umap_20230719_density_400.txt
python3 run_multiplex_clustering_analysis.py --batch 4 --feature_type min_1200 >& log_plots_correlation_umap_20230719_min_1200.txt
python3 run_multiplex_clustering_analysis.py --batch 4 --feature_type mean_1200 >& log_plots_correlation_umap_20230719_mean_1200.txt
python3 run_multiplex_clustering_analysis.py --batch 4 --feature_type density_1200 >& log_plots_correlation_umap_20230719_density_1200.txt
python3 run_multiplex_clustering_analysis.py --batch 4 --feature_type min_1600 >& log_plots_correlation_umap_20230719_min_1600.txt
python3 run_multiplex_clustering_analysis.py --batch 4 --feature_type mean_1600 >& log_plots_correlation_umap_20230719_mean_1600.txt
python3 run_multiplex_clustering_analysis.py --batch 4 --feature_type density_1600 >& log_plots_correlation_umap_20230719_density_1600.txt

# python3 run_multiplex_clustering_analysis.py --batch 4 --feature_type WSI >& log_plots_correlation_umap_20230719_WSI.txt

echo "Done"
