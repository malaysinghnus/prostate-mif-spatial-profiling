%Script to plot various scatter plots one  after the other for overnight/weekend.
%Tophat 27 sigma 2 images are processed.
%Added option to plot original manual GMM plot as well
% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

clear all; close all; clc;

tStart_all = tic;




% for batch_id =1:2
% batch_id = 2;
%     %          pattern=["1023_17"];
kit_name = 'pdl1';
%     pattern=define_slide_list(batch_id,kit_name); %All patients
area_threshold_method = 'adaptive'; %0;%90000*x blocks
% pattern = ["10632_16_A15_S2_PDL1_20x"];

% threshold_type = 'mu_3sigma_moderate';
% run_detection_clean_scatter_plots_without_legend(batch_id,pattern,threshold_type);
% run_detection_clean_scatter_plots_prediction(batch_id,pattern,threshold_type,area_threshold_method);

% pattern = ["1023_17_S2_PDL1_20x","960_18_S2_PDL1_20x","2662_17_A17_S2_PDL1_20x","4334_17_S2_PDL1_20x","13427_12_A20_S2_PDL1_20x","19213_16_S2_PDL1_20x","23852_15_A14_S2_PDL1_20x","10632_16_A15_S2_PDL1_20x"];
%  pattern = ["1023_17_S2_PDL1_20x"];
% % pattern = ["23852_15_A14_S2_PDL1_20x"];
% batch_id = 1;
% threshold_type = 'mu_3sigma_moderate';
% run_detection_clean_scatter_plots_without_legend(batch_id,pattern,threshold_type);
% run_detection_clean_scatter_plots_prediction(batch_id,pattern,threshold_type,area_threshold_method);
% 
% pattern = ["P7745_A13_S2_PDL1_20x","P8718_A10_S2_PDL1_20x","P8539_A19_S2_PDL1_20x"];
% batch_id = 3;
% threshold_type = 'mu_3sigma_moderate';
% run_detection_clean_scatter_plots_without_legend(batch_id,pattern,threshold_type);
% run_detection_clean_scatter_plots_prediction(batch_id,pattern,threshold_type,area_threshold_method);

% pattern = ["1023_17_S2_PDL1_20x","23852_15_A14_S2_PDL1_20x"];


% pattern = ["1023_17","3703_16","896_17","14117_18","17825_18","4347_18","960_18","15298_18","17982_17_A21","11868_14",...
%     "13641_16_A11","15220_15_A18","20258_17_A23","3275_16_A9","13427_12_A20","22289_16_A28","7592_12_A10","994_16_A20","4371_14_A32","13116_18_A17"];
% batch_id = 1;
% % pattern = ["13641_16_A11","15220_15_A18","20258_17_A23","3275_16_A9","13427_12_A20","22289_16_A28","7592_12_A10","994_16_A20","4371_14_A32","13116_18_A17"];
% % pattern = [ "P7775_A17","P7715_A18","P7884_A16","P8364_A12","P8940_A18","P9734_A17","P9501_A19","P9568_A9","P8023_A16" "P8886_A10"];
% % batch_id = 1;
% 
% 
% threshold_type = 'manual_gmm';
% run_detection_clean_scatter_plots_without_legend(batch_id,pattern,threshold_type);
% threshold_type = 'moments';
% run_detection_clean_scatter_plots_without_legend(batch_id,pattern,threshold_type);
% threshold_type = 'mu_3sigma';
% run_detection_clean_scatter_plots_without_legend(batch_id,pattern,threshold_type);
% threshold_type = 'moments_tri_first_non_zero';
% run_detection_clean_scatter_plots_without_legend(batch_id,pattern,threshold_type);
% threshold_type = 'rosin_non_zero';
% run_detection_clean_scatter_plots_without_legend(batch_id,pattern,threshold_type);
% threshold_type = 'mu_3sigma_moderate';
% run_detection_clean_scatter_plots_without_legend(batch_id,pattern,threshold_type);
% threshold_type = 'mu_3sigma_strong';
% run_detection_clean_scatter_plots_without_legend(batch_id,pattern,threshold_type);
% 
% %20210429 plots for figures 
%  pattern = ["1023_17_S2_PDL1_20x","23852_15_A14_S2_PDL1_20x"];
% % pattern = ["1023_17_S2_PDL1_20x"];
% %  pattern = ["23852_15_A14_S2_PDL1_20x"];
% batch_id = 1;
% 
% %  pattern = ["1023_17_S2_PDL1_20x"];
% % batch_id = 1;

% threshold_type = 'rosin_non_zero';
% run_detection_clean_scatter_plots_overlaid_prediction(batch_id, pattern,threshold_type,area_threshold_method);
%  
% threshold_type = 'moments';
% run_detection_clean_scatter_plots_overlaid_prediction(batch_id, pattern,threshold_type,area_threshold_method);
% 
% threshold_type = 'mu_3sigma_moderate';
% run_detection_clean_scatter_plots_overlaid_prediction(batch_id, pattern,threshold_type,area_threshold_method);
% threshold_type = 'mu_3sigma_strong';
% run_detection_clean_scatter_plots_overlaid_prediction(batch_id, pattern,threshold_type,area_threshold_method);
% threshold_type = 'manual_gmm';
% run_detection_clean_scatter_plots_overlaid_prediction(batch_id, pattern,threshold_type,area_threshold_method);
% threshold_type = 'mu_3sigma';
% run_detection_clean_scatter_plots_overlaid_prediction(batch_id, pattern,threshold_type,area_threshold_method);
% threshold_type = 'moments_tri_first_non_zero';
% run_detection_clean_scatter_plots_overlaid_prediction(batch_id, pattern,threshold_type,area_threshold_method);


% "15298_18","896_17"

pattern = ["1023_17","3703_16","14117_18","17825_18","4347_18","960_18","17982_17_A21","11868_14",...
    "13641_16_A11","15220_15_A18","20258_17_A23","3275_16_A9","13427_12_A20","22289_16_A28","7592_12_A10","994_16_A20","4371_14_A32","13116_18_A17"];
batch_id = 1;

threshold_type = 'rosin_non_zero';
run_detection_clean_scatter_plots_overlaid_prediction(batch_id, pattern,threshold_type,area_threshold_method);


% pattern = ["13641_16_A11","15220_15_A18","20258_17_A23","3275_16_A9","13427_12_A20","22289_16_A28","7592_12_A10","994_16_A20","4371_14_A32","13116_18_A17"];
pattern = [ "P7775_A17","P7715_A18","P7884_A16","P8364_A12","P8940_A18","P9734_A17","P9501_A19","P9568_A9","P8023_A16" "P8886_A10"];
batch_id = 3;

threshold_type = 'rosin_non_zero';
run_detection_clean_scatter_plots_overlaid_prediction(batch_id, pattern,threshold_type,area_threshold_method);




tEnd = toc(tStart_all);
fprintf('Done for all images, time taken (hh:mm::ss) %s.\n', convert_tic_to_time(tEnd));