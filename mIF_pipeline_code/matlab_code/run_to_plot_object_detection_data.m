%Script to do plot object level statistics

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

clear all; close all; clc;



tStart = tic;

% % Code to consolidate peak and histogram data and parse for plotting later
histogram_data_path  = 'F:\OneDrive\temp\data_check\batch_1_to_3_check\histogram_data_20201207\';
% %  histogram_data_path  ='G:\Malay_Analysis_Prostate\batch_1_to_3_check\histogram_data_20201207\';
% parse_to_consolidate_histogram_data(histogram_data_path);

% Code to plot top pixel based data

% histogram_data_path  = 'F:\OneDrive\temp\data_check\batch_1_to_3_check\histogram_data_20201207\mean_cell_data_object_level_thresholding_via_top_percent\';
% histogram_data_path  ='G:\Malay_Analysis_Prostate\batch_1_to_3_check\histogram_data_20201207\mean_cell_data_object_level_thresholding_via_top_percent\';
%
% parse_plot_object_detection_data_GMM_non_zero(histogram_data_path);
% parse_plot_object_detection_data_GMM(histogram_data_path);
% parse_plot_object_detection_data_binary_thresholds(histogram_data_path);
% parse_plot_object_detection_data_trilevel_thresholds(histogram_data_path);


histogram_data_path  = 'F:\OneDrive\temp\data_check\batch_1_to_3_check\histogram_data_20201207\mean_cell_data_object_level_thresholding_improved\';
analyse_object_detection_data_merged_thresholds(histogram_data_path);
parse_plot_object_detection_data_merged_thresholds(histogram_data_path);


% %Code to plot peak and histogram data
% histogram_data_path  = 'F:\OneDrive\temp\data_check\batch_1_to_3_check\histogram_data_20201207\mean_cell_data_object_level_thresholding\';
% % histogram_data_path  ='G:\Malay_Analysis_Prostate\batch_1_to_3_check\histogram_data_20201207\mean_cell_data_object_level_thresholding\';
% parse_plot_object_detection_data(histogram_data_path);





tEnd = toc(tStart);
fprintf('Done for all images %d hours %d minutes and %2.2f seconds for slides.\n', floor(tEnd/3600),floor(rem(tEnd,3600)/60), rem(tEnd,60));
