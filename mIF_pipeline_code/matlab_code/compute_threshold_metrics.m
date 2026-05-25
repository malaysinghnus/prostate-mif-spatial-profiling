%Function to compute  threshold metrics  for a given set of mean cell
%measurements
%Data is Object Level
%INPUT
% mean_cell_measurements: cell measurements
% parsed_metric_info: all metrics are saved here in this struct
%OUTPUT
% otsu_data: metric mu, sigma, intersection, fraction according to Otsu
% moments_data: metric mu, sigma, intersection, fraction according to Moments
% moments_GMM_data: metric mu, sigma, intersection, fraction according to moments GMM
% default_GMM_data: metric mu, sigma, intersection, fraction according to default GMM

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function [otsu_data, moments_data,moments_GMM_data,default_GMM_data] = compute_threshold_metrics(mean_cell_measurements,parsed_metric_info)


% 
%     parsed_metric_info.mean_cell_thres_otsu 
%     parsed_metric_info.mean_cell_thres_moments
% 
% 
%     parsed_metric_info.mean_cell_thres_moments_GMM_mean
%     parsed_metric_info.mean_cell_thres_default_GMM_mean 

    
    t_mean_cell_positive_index_otsu  = mean_cell_measurements >parsed_metric_info.mean_cell_thres_otsu;
    t_mean_cell_positive_index_moments  = mean_cell_measurements >parsed_metric_info.mean_cell_thres_moments;
    
    t_mean_cell_positive_index_moments_GMM  = mean_cell_measurements >parsed_metric_info.mean_cell_thres_moments_GMM_mean;
    t_mean_cell_positive_index_default_GMM = mean_cell_measurements >parsed_metric_info.mean_cell_thres_default_GMM_mean;

    mean_cell_measurements_otsu_positive = mean_cell_measurements(t_mean_cell_positive_index_otsu);
    mean_cell_measurements_otsu_negative =mean_cell_measurements(~t_mean_cell_positive_index_otsu);

    mean_cell_measurements_moments_positive = mean_cell_measurements(t_mean_cell_positive_index_moments);
    mean_cell_measurements_moments_negative =mean_cell_measurements(~t_mean_cell_positive_index_moments);


    mean_cell_measurements_moments_GMM_positive = mean_cell_measurements(t_mean_cell_positive_index_moments_GMM);
    mean_cell_measurements_moments_GMM_negative =mean_cell_measurements(~t_mean_cell_positive_index_moments_GMM);

    mean_cell_measurements_default_GMM_positive = mean_cell_measurements(t_mean_cell_positive_index_default_GMM);
    mean_cell_measurements_default_GMM_negative =mean_cell_measurements(~t_mean_cell_positive_index_default_GMM);


    otsu_data.positive_count= length(mean_cell_measurements_otsu_positive(:));    
    otsu_data.positive_mean= mean(mean_cell_measurements_otsu_positive(:));
    otsu_data.positive_std= std(mean_cell_measurements_otsu_positive(:));
    otsu_data.positive_fraction= otsu_data.positive_count/length(mean_cell_measurements(:));

    
    moments_data.positive_count= length(mean_cell_measurements_moments_positive(:));
    moments_data.positive_mean= mean(mean_cell_measurements_moments_positive(:));
    moments_data.positive_std= std(mean_cell_measurements_moments_positive(:));   
    moments_data.positive_fraction= moments_data.positive_count/length(mean_cell_measurements(:));



    moments_GMM_data.positive_count= length(mean_cell_measurements_moments_GMM_positive(:));
    moments_GMM_data.positive_mean= mean(mean_cell_measurements_moments_GMM_positive(:));
    moments_GMM_data.positive_std= std(mean_cell_measurements_moments_GMM_positive(:));   
    moments_GMM_data.positive_fraction= moments_GMM_data.positive_count/length(mean_cell_measurements(:));

    default_GMM_data.positive_count= length(mean_cell_measurements_default_GMM_positive(:));
    default_GMM_data.positive_mean= mean(mean_cell_measurements_default_GMM_positive(:));
    default_GMM_data.positive_std= std(mean_cell_measurements_default_GMM_positive(:));   
    default_GMM_data.positive_fraction= default_GMM_data.positive_count/length(mean_cell_measurements(:));    
    
    otsu_data.negative_count= length(mean_cell_measurements_otsu_negative(:));
    otsu_data.negative_mean= mean(mean_cell_measurements_otsu_negative(:));
    otsu_data.negative_std= std(mean_cell_measurements_otsu_negative(:));
    otsu_data.negative_fraction= otsu_data.negative_count/length(mean_cell_measurements(:));
    
    
    moments_data.negative_count= length(mean_cell_measurements_moments_negative(:));
    moments_data.negative_mean= mean(mean_cell_measurements_moments_negative(:));
    moments_data.negative_std= std(mean_cell_measurements_moments_negative(:));
    moments_data.negative_fraction= moments_data.negative_count/length(mean_cell_measurements(:));
    
    
    
    moments_GMM_data.negative_count= length(mean_cell_measurements_moments_GMM_negative(:));
    moments_GMM_data.negative_mean= mean(mean_cell_measurements_moments_GMM_negative(:));
    moments_GMM_data.negative_std= std(mean_cell_measurements_moments_GMM_negative(:));
    moments_GMM_data.negative_fraction= moments_GMM_data.negative_count/length(mean_cell_measurements(:));
    
    default_GMM_data.negative_count= length(mean_cell_measurements_default_GMM_negative(:));
    default_GMM_data.negative_mean= mean(mean_cell_measurements_default_GMM_negative(:));
    default_GMM_data.negative_std= std(mean_cell_measurements_default_GMM_negative(:));
    default_GMM_data.negative_fraction= default_GMM_data.negative_count/length(mean_cell_measurements(:));


    
    xstart_mean_median = 0;
    xend_mean_median = 255;
    bin_width_mean_median = 1;

    s_pos = otsu_data.positive_std;
    s_neg = otsu_data.negative_std;
    mu_pos = otsu_data.positive_mean;
    mu_neg = otsu_data.negative_mean;      
    otsu_data.intersection= calc_overlap_twonormal(s_pos,s_neg,mu_pos,mu_neg,xstart_mean_median,xend_mean_median,bin_width_mean_median);

    s_pos = moments_data.positive_std;
    s_neg = moments_data.negative_std;
    mu_pos = moments_data.positive_mean;
    mu_neg = moments_data.negative_mean;      
    moments_data.intersection= calc_overlap_twonormal(s_pos,s_neg,mu_pos,mu_neg,xstart_mean_median,xend_mean_median,bin_width_mean_median);


    s_pos = moments_GMM_data.positive_std;
    s_neg = moments_GMM_data.negative_std;
    mu_pos = moments_GMM_data.positive_mean;
    mu_neg = moments_GMM_data.negative_mean;      
    moments_GMM_data.intersection= calc_overlap_twonormal(s_pos,s_neg,mu_pos,mu_neg,xstart_mean_median,xend_mean_median,bin_width_mean_median);


    s_pos = default_GMM_data.positive_std;
    s_neg = default_GMM_data.negative_std;
    mu_pos = default_GMM_data.positive_mean;
    mu_neg = default_GMM_data.negative_mean;      
    default_GMM_data.intersection= calc_overlap_twonormal(s_pos,s_neg,mu_pos,mu_neg,xstart_mean_median,xend_mean_median,bin_width_mean_median);



end
