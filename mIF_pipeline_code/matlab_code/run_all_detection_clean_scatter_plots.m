%Script to plot various scatter plots one  after the other for overnight/weekend.
%Tophat 27 sigma 2 images are processed.
%Added option to plot original manual GMM plot as well
% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

clear all; close all; clc;

tStart_all = tic;


%202010211 Runs  using various detection methods


%Saving stats for Manual GMM original QPTIFF files first as this was not
%saved when Manual GMM features were computed initially.
%New implementations save this information by default
% %
% for batch_id =1:3
%     pattern=define_slide_list(batch_id,'all');
%     run_to_save_qupath_feature_enhanced_data(batch_id,pattern);
% end


area_threshold_method = 'adaptive'; %0;%90000*x blocks


for batch_id =1:3
    pattern=define_slide_list(batch_id,'all');
    
    threshold_type = 'manual_gmm';
    run_detection_clean_scatter_plots(batch_id,pattern,threshold_type);
    run_detection_clean_scatter_plots_prediction(batch_id,pattern,threshold_type,area_threshold_method);
    
    threshold_type = 'moments';
    run_detection_clean_scatter_plots(batch_id,pattern,threshold_type);
    run_detection_clean_scatter_plots_prediction(batch_id,pattern,threshold_type,area_threshold_method);
    
    threshold_type = 'mu_3sigma';
    run_detection_clean_scatter_plots(batch_id,pattern,threshold_type);
    run_detection_clean_scatter_plots_prediction(batch_id,pattern,threshold_type,area_threshold_method);
    
    threshold_type = 'moments_tri_first_non_zero';
    run_detection_clean_scatter_plots(batch_id,pattern,threshold_type);
    run_detection_clean_scatter_plots_prediction(batch_id,pattern,threshold_type,area_threshold_method);
    
    threshold_type = 'rosin_non_zero';
    run_detection_clean_scatter_plots(batch_id,pattern,threshold_type);
    run_detection_clean_scatter_plots_prediction(batch_id,pattern,threshold_type,area_threshold_method);
    
    threshold_type = 'mu_3sigma_moderate';
    run_detection_clean_scatter_plots(batch_id,pattern,threshold_type);
    run_detection_clean_scatter_plots_prediction(batch_id,pattern,threshold_type,area_threshold_method);
    
    threshold_type = 'mu_3sigma_strong';
    run_detection_clean_scatter_plots(batch_id,pattern,threshold_type);
    run_detection_clean_scatter_plots_prediction(batch_id,pattern,threshold_type,area_threshold_method);
end



tEnd = toc(tStart_all);
fprintf('\nAll done in %d hours %d minutes and %2.2f seconds\n', floor(tEnd/3600),floor(rem(tEnd,3600)/60), rem(tEnd,60));