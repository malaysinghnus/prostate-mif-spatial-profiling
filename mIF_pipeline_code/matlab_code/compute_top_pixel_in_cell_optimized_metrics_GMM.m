%Function to compute top percentage of pixels metrics.
%Data is Object Level
%INPUT
% cell_measurements: positive cell measurements
% percent: percentage of pixels to use
% output_gmm_file_name: output figure file name
%OUTPUT
% parsed_metric: all metrics are saved here in this struct

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function parsed_metric = compute_top_pixel_in_cell_optimized_metrics_GMM(mean_cell_measurements,percent,output_file_name,image_type)

    parsed_metric.count = length(mean_cell_measurements);
    parsed_metric.non_zero = true;
    parsed_metric.percent =  percent;

    parsed_metric.mean_median_x =  0:1:255;
    parsed_metric.entropy_x =  0:8/255:8;
    parsed_metric.detection_done=true;
    parsed_metric.bin_width_entropy = 8/255;
    parsed_metric.bin_width_mean_median = 1;


    output_gmm_file_name = strcat(output_file_name,  '_GMM_optimized',image_type);
    
    mean_cell_measurements_non_zero= mean_cell_measurements((mean_cell_measurements>0));


%     Parsing all the info
    parsed_metric_all_GMM_2_info = compute_optimized_thresholds_GMM_variable(mean_cell_measurements,output_gmm_file_name,2);
    parsed_metric_non_zero_GMM_2_info = compute_optimized_thresholds_GMM_variable(mean_cell_measurements_non_zero,strcat(output_gmm_file_name,'_non_zero'),2);

    
    
    parsed_metric_all_GMM_3_info = compute_optimized_thresholds_GMM_variable(mean_cell_measurements,output_gmm_file_name,3);
    parsed_metric_non_zero_GMM_3_info = compute_optimized_thresholds_GMM_variable(mean_cell_measurements_non_zero,strcat(output_gmm_file_name,'_non_zero'),3);
    
    
    parsed_metric.parsed_metric_all_GMM_2_info=parsed_metric_all_GMM_2_info;%
    parsed_metric.parsed_metric_non_zero_GMM_2_info = parsed_metric_non_zero_GMM_2_info;

    parsed_metric.parsed_metric_all_GMM_3_info=parsed_metric_all_GMM_3_info;%
    parsed_metric.parsed_metric_non_zero_GMM_3_info = parsed_metric_non_zero_GMM_3_info;

    
end