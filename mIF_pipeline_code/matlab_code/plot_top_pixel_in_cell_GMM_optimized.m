%Function to compute top percentage of pixels metrics.
%Data is Object Level
%INPUT
% cell_measurements: positive cell measurements
% percent: percentage of pixels to use
% output_gmm_file_name: output figure file name
%OUTPUT
% parsed_metric: all metrics are saved here in this struct

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function parsed_metric = plot_top_pixel_in_cell_GMM_optimized(cell_measurements,percent,output_gmm_file_name)

    parsed_metric.count = length(cell_measurements);
    parsed_metric.non_zero = true;
    parsed_metric.percent =  percent;

    parsed_metric.mean_median_x =  0:1:255;
    parsed_metric.entropy_x =  0:8/255:8;
    parsed_metric.detection_done=true;
    parsed_metric.bin_width_entropy = 8/255;
    parsed_metric.bin_width_mean_median = 1;





    mean_cell_measurements = zeros(parsed_metric.count,1);


    parfor index =1:length(cell_measurements)
        all_pixels =  cell_measurements(index);
        b = sort(all_pixels.PixelValues,'descend');
        b_index = 1:(percent*length(b));
        top_b = b(b_index);
        if(~isempty(top_b))
            mean_cell_measurements(index) = mean(top_b);
        end
    end
    parsed_metric.mean_cell_measurements=mean_cell_measurements;

    %Parsing all the info

    parsed_metric_all_info = compute_optimized_thresholds(mean_cell_measurements,output_gmm_file_name);

    
    mean_index_non_zero = (mean_cell_measurements>0);
    mean_cell_measurements_non_zero_info= mean_cell_measurements(mean_index_non_zero);
    parsed_metric_non_zero_info = compute_optimized_thresholds(mean_cell_measurements_non_zero_info,strcat(output_gmm_file_name,'_non_zero'));
    

    
    [otsu_data, moments_data,moments_GMM_data,default_GMM_data] = compute_threshold_metrics(mean_cell_measurements,parsed_metric_all_info);
    
    parsed_metric_all_info.otsu_data=otsu_data;
    parsed_metric_all_info.moments_data=moments_data;
    parsed_metric_all_info.moments_GMM_data=moments_GMM_data;
    parsed_metric_all_info.default_GMM_data=default_GMM_data;
   

    
    [otsu_data, moments_data,moments_GMM_data,default_GMM_data] = compute_threshold_metrics(mean_cell_measurements,parsed_metric_non_zero_info);
    
    parsed_metric_non_zero_info.otsu_data=otsu_data;
    parsed_metric_non_zero_info.moments_data=moments_data;
    parsed_metric_non_zero_info.moments_GMM_data=moments_GMM_data;
    parsed_metric_non_zero_info.default_GMM_data=default_GMM_data;

    parsed_metric.parsed_metric_all_info =  parsed_metric_all_info;
    parsed_metric.parsed_metric_non_zero_info =  parsed_metric_non_zero_info;    


end