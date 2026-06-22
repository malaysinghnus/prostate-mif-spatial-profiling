#!/bin/bash
set -euo pipefail

python plot_figure_2a_primary_criteria.py \
  --csv /home/malays/gitlab2/multiplex_one/data_plot/phenotype_detection_method_ranking_202606022.csv \
  --out /home/malays/gitlab2/multiplex_one/data_plot/detection_method_plot/Figure_2a_primary_criteria.png