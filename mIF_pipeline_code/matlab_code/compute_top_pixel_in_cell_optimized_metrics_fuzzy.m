%Function to compute top percentage of pixels metrics.
%Data is Object Level
%INPUT
% cell_measurements: positive cell measurements
% percent: percentage of pixels to use
% output_gmm_file_name: output figure file name
%OUTPUT
% parsed_metric: all metrics are saved here in this struct

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function parsed_metric = compute_top_pixel_in_cell_optimized_metrics_fuzzy(mean_cell_measurements,percent,output_file_name,image_type)

    parsed_metric.count = length(mean_cell_measurements);
    parsed_metric.non_zero = true;
    parsed_metric.percent =  percent;

    parsed_metric.mean_median_x =  0:1:255;
    parsed_metric.entropy_x =  0:8/255:8;
    parsed_metric.detection_done=true;
    parsed_metric.bin_width_entropy = 8/255;
    parsed_metric.bin_width_mean_median = 1;


    output_fuzzy_file_name = strcat(output_file_name,  '_fuzzy_optimized',image_type);




    mean_cell_measurements_non_zero= mean_cell_measurements((mean_cell_measurements>0));


    %Parsing all the info
%     zero_flag = true; %All data
    parsed_metric_all_fuzzy_info = compute_fuzzy_clustering(mean_cell_measurements,output_fuzzy_file_name);

%     zero_flag = false; %Non Zero data


    parsed_metric_non_zero_fuzzy_info = compute_fuzzy_clustering(mean_cell_measurements_non_zero,strcat(output_fuzzy_file_name,'_non_zero'));

    parsed_metric.parsed_metric_all_fuzzy_info=parsed_metric_all_fuzzy_info;
    parsed_metric.parsed_metric_non_zero_fuzzy_info=parsed_metric_non_zero_fuzzy_info;


end