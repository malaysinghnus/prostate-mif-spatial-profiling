%Function to compute optimized thresholds for a given set of mean cell
%measurements
%Data is Object Level
%INPUT
% mean_cell_measurements: cell measurements

%OUTPUT
% parsed_metric_info: all metrics are saved here in this struct

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020



function parsed_metric_info = compute_optimized_thresholds(mean_cell_measurements)

    xstart_mean_median = 0;
    bin_width_mean_median = 1;
    xend_mean_median = 255;

    parsed_metric_info.mean_median_x = xstart_mean_median:bin_width_mean_median:xend_mean_median;


    parsed_metric_info.count = length(mean_cell_measurements);

    %Mean metric
    parsed_metric_info.mean_cell_mean = mean(mean_cell_measurements);
    parsed_metric_info.mean_cell_std = std(mean_cell_measurements);
    parsed_metric_info.mean_cell_median = median(mean_cell_measurements);


    %     %Histogram
    %     h=histogram(mean_cell_measurements,'BinWidth',bin_width_mean_median,'BinLimits',[0 256]);
    %     parsed_metric.mean_cell_hist= h.Values;
    %     close all;

    mean_cell_measurements_gray = mean_cell_measurements/255.0;

    temp = imhist(mean_cell_measurements_gray);
    parsed_metric_info.mean_cell_hist = temp(:);
    
    [th1,th2] =  compute_moments_th_trilevel(parsed_metric_info.mean_cell_hist);
    parsed_metric_info.mean_cell_thres_otsu = int8(255*otsuthresh(parsed_metric_info.mean_cell_hist)); %[0 1] to [0 255]
    parsed_metric_info.mean_cell_thres_moments = int8(compute_moments_threshold_from_histogram(parsed_metric_info.mean_cell_hist));
    parsed_metric_info.mean_cell_thres_rosin = int8(compute_rosin_threshold_from_histogram(parsed_metric_info.mean_cell_hist));

    parsed_metric_info.mean_cell_thres_moments_trilevel_th1 = int8(th1);
    parsed_metric_info.mean_cell_thres_moments_trilevel_th2 = int8(th2);
    
    close all;



end