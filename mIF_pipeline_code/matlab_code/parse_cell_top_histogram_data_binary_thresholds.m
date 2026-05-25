%Function to parse top cell pixel histogram data and return row vector for table.
%INPUT
% slideID: slide ID
% kit_name: name of kit
% channel_name: channel name
% parsed_metric_improved_all: improved data binary histogram based
% threshold
% parsed_metric_improved_all_fuzzy: mu + 3 sigma
% metric_type: mean/media/entropy of pixels


%OUTPUT
% row_WSI as defined in WSI_names vector

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function row_WSI = parse_cell_top_histogram_data_binary_thresholds(slideID, kit_name, channel_name,percent,nuclei_information,parsed_metric_improved_all,parsed_metric_improved_all_fuzzy,...
    parsed_metric_improved_all_GMM,mean_cell_measurements_improved)
%
% WSI_names=["Slide_ID","kit_name", "channel_name",...
%     "Top_percentage", "Metric_type",...
%     "Improved_WSI_Cell_Otsu","Improved_WSI_Cell_Moments","Improved_WSI_Cell_Rosin","Improved_WSI_Cell_Mu_3sigma","Improved_WSI_Cell_Mu_3sigma_Moderate","Improved_WSI_Cell_GMM_two_default","Improved_WSI_Cell_GMM_two_Moments",...
%     "Improved_WSI_Cell_Count_Otsu","Improved_WSI_Cell_Count_Moments","Improved_WSI_Cell_Count_Rosin","Improved_WSI_Cell_Count_Mu_3sigma","Improved_WSI_Cell_Count_Mu_3sigma_Moderate","Improved_WSI_Cell_Count_GMM_two_default","Improved_WSI_Cell_Count_GMM_two_Moments",...
%     "Improved_WSI_Cell_Percentage_Otsu","Improved_WSI_Cell_Percentage_Moments","Improved_WSI_Cell_Percentage_Rosin","Improved_WSI_Cell_Percentage_Mu_3sigma","Improved_WSI_Cell_Percentage_Mu_3sigma_Moderate","Improved_WSI_Cell_Percentage_GMM_two_default","Improved_WSI_Cell_Percentage_GMM_two_Moments",...
%     "Improved_WSI_Cell_Density_Otsu","Improved_WSI_Cell_Density_Moments","Improved_WSI_Cell_Density_Rosin","Improved_WSI_Cell_Density_Mu_3sigma","Improved_WSI_Cell_Density_Mu_3sigma_Moderate","Improved_WSI_Cell_Density_GMM_two_default","Improved_WSI_Cell_Density_GMM_two_Moments",...
%     "Improved_WSI_Cell_mu_1_Otsu","Improved_WSI_Cell_mu_2_Otsu","Improved_WSI_Cell_s1_Otsu","Improved_WSI_Cell_s2_Otsu", "Improved_WSI_Cell_Intersection_Otsu",...
%     "Improved_WSI_Cell_mu_1_Moments","Improved_WSI_Cell_mu_2_Moments","Improved_WSI_Cell_s1_Moments","Improved_WSI_Cell_s2_Moments", "Improved_WSI_Cell_Intersection_Moments",...
%     "Improved_WSI_Cell_mu_1_Rosin","Improved_WSI_Cell_mu_2_Rosin","Improved_WSI_Cell_s1_Rosin","Improved_WSI_Cell_s2_Rosin", "Improved_WSI_Cell_Intersection_Rosin",...
%     "Improved_WSI_Cell_mu_1_Mu_3sigma","Improved_WSI_Cell_mu_2_Mu_3sigma","Improved_WSI_Cell_s1_Mu_3sigma","Improved_WSI_Cell_s2_Mu_3sigma", "Improved_WSI_Cell_Intersection_Mu_3sigma",...
%     "Improved_WSI_Cell_mu_1_Mu_3sigma_Moderate","Improved_WSI_Cell_mu_2_Mu_3sigma_Moderate","Improved_WSI_Cell_s1_Mu_3sigma_Moderate","Improved_WSI_Cell_s2_Mu_3sigma_Moderate", "Improved_WSI_Cell_Intersection_Mu_3sigma_Moderate",...
%     "Improved_WSI_Cell_mu_1_GMM_two_default","Improved_WSI_Cell_mu_2_GMM_two_default","Improved_WSI_Cell_s1_GMM_two_default","Improved_WSI_Cell_s2_GMM_two_default", "Improved_WSI_Cell_Intersection_GMM_two_default",...
%     "Improved_WSI_Cell_mu_1_GMM_two_Moments","Improved_WSI_Cell_mu_2_GMM_two_Moments","Improved_WSI_Cell_s1_GMM_two_Moments","Improved_WSI_Cell_s2_GMM_two_Moments", "Improved_WSI_Cell_Intersection_GMM_two_Moments",...
%     "Improved_WSI_Cell_Otsu_non_zero","Improved_WSI_Cell_Moments_non_zero","Improved_WSI_Cell_Rosin_non_zero","Improved_WSI_Cell_GMM_two_default_non_zero","Improved_WSI_Cell_GMM_two_Moments_non_zero",...
%     "Improved_WSI_Cell_Count_Otsu_non_zero","Improved_WSI_Cell_Count_Moments_non_zero","Improved_WSI_Cell_Count_Rosin_non_zero","Improved_WSI_Cell_Count_GMM_two_default_non_zero","Improved_WSI_Cell_Count_GMM_two_Moments_non_zero",...
%     "Improved_WSI_Cell_Percentage_Otsu_non_zero","Improved_WSI_Cell_Percentage_Moments_non_zero","Improved_WSI_Cell_Percentage_Rosin_non_zero","Improved_WSI_Cell_Percentage_GMM_two_default_non_zero","Improved_WSI_Cell_Percentage_GMM_two_Moments_non_zero",...
%     "Improved_WSI_Cell_Density_Otsu_non_zero","Improved_WSI_Cell_Density_Moments_non_zero","Improved_WSI_Cell_Density_Rosin_non_zero","Improved_WSI_Cell_Density_GMM_two_default_non_zero","Improved_WSI_Cell_Density_GMM_two_Moments_non_zero",...
%     "Improved_WSI_Cell_mu_1_Otsu_non_zero","Improved_WSI_Cell_mu_2_Otsu_non_zero","Improved_WSI_Cell_s1_Otsu_non_zero","Improved_WSI_Cell_s2_Otsu_non_zero","Improved_WSI_Cell_Intersection_Otsu_non_zero",...
%     "Improved_WSI_Cell_mu_1_Moments_non_zero","Improved_WSI_Cell_mu_2_Moments_non_zero","Improved_WSI_Cell_s1_Moments_non_zero","Improved_WSI_Cell_s2_Moments_non_zero", "Improved_WSI_Cell_Intersection_Moments_non_zero",...
%     "Improved_WSI_Cell_mu_1_Rosin_non_zero","Improved_WSI_Cell_mu_2_Rosin_non_zero","Improved_WSI_Cell_s1_Rosin_non_zero","Improved_WSI_Cell_s2_Rosin_non_zero", "Improved_WSI_Cell_Intersection_Rosin_non_zero",...
%     "Improved_WSI_Cell_mu_1_GMM_two_default_non_zero","Improved_WSI_Cell_mu_2_GMM_two_default_non_zero","Improved_WSI_Cell_s1_GMM_two_default_non_zero","Improved_WSI_Cell_s2_GMM_two_default_non_zero", "Improved_WSI_Cell_Intersection_GMM_two_default_non_zero",...
%     "Improved_WSI_Cell_mu_1_GMM_two_Moments_non_zero","Improved_WSI_Cell_mu_2_GMM_two_Moments_non_zero","Improved_WSI_Cell_s1_GMM_two_Moments_non_zero","Improved_WSI_Cell_s2_GMM_two_Moments_non_zero", "Improved_WSI_Cell_Intersection_GMM_two_Moments_non_zero",...
%     "Improved_WSI_Cell_GMM_two_default_AIC","Improved_WSI_Cell_GMM_two_Moments_AIC",...
%     "Improved_WSI_Cell_GMM_two_default_AIC_non_zero","Improved_WSI_Cell_GMM_two_Moments_AIC_non_zero",...
%     ];


    row_WSI{1} = slideID;
    row_WSI{2} = kit_name;
    row_WSI{3} = channel_name;
    row_WSI{4}= 100*percent;
    row_WSI{5} = 'mean';


    xstart_mean_median = 0;
    xend_mean_median = 255;
    bin_width_mean_median = 1;


    %All
    row_WSI{6} = parsed_metric_improved_all.parsed_metric_all_info.mean_cell_thres_otsu;
    row_WSI{7} = parsed_metric_improved_all.parsed_metric_all_info.mean_cell_thres_moments;
    if(percent<1)
        row_WSI{8} =0;
        row_WSI{9} =0;
        row_WSI{10} = 0;
        row_WSI{11} = 0;
        row_WSI{12} = 0;
    else

        row_WSI{8} = parsed_metric_improved_all.parsed_metric_all_info.mean_cell_thres_rosin;
        row_WSI{9} = parsed_metric_improved_all_fuzzy.parsed_metric_all_fuzzy_info.thrWeak1;
        row_WSI{10} = parsed_metric_improved_all_fuzzy.parsed_metric_all_fuzzy_info.thrModerate1;
        row_WSI{11} = parsed_metric_improved_all_GMM.parsed_metric_all_GMM_2_info.mean_cell_thres_default_GMM_mean;
        row_WSI{12} = parsed_metric_improved_all_GMM.parsed_metric_all_GMM_2_info.mean_cell_thres_moments_GMM_mean;
    end





    pos_otsu_cell_index =mean_cell_measurements_improved>parsed_metric_improved_all.parsed_metric_all_info.mean_cell_thres_otsu;
    pos_otsu_cell_count = sum(pos_otsu_cell_index);
    pos_otsu_measurements = mean_cell_measurements_improved(pos_otsu_cell_index);
    neg_otsu_measurements = mean_cell_measurements_improved(~pos_otsu_cell_index);

    pos_moments_cell_index =mean_cell_measurements_improved>parsed_metric_improved_all.parsed_metric_all_info.mean_cell_thres_moments;
    pos_moments_cell_count = sum(pos_moments_cell_index);
    pos_moments_measurements = mean_cell_measurements_improved(pos_moments_cell_index);
    neg_moments_measurements = mean_cell_measurements_improved(~pos_moments_cell_index);




    if(percent<1)
        pos_rosin_cell_count=0;
        pos_mu_3sigma_cell_count =0;
        pos_mu_3sigma_moderate_cell_count =0;
        pos_GMM_two_default_cell_count =0;
        pos_GMM_two_moments_cell_count =0;
    else

        pos_rosin_cell_index =mean_cell_measurements_improved>parsed_metric_improved_all.parsed_metric_all_info.mean_cell_thres_rosin;
        pos_rosin_cell_count = sum(pos_rosin_cell_index);
        pos_rosin_measurements = mean_cell_measurements_improved(pos_rosin_cell_index);
        neg_rosin_measurements = mean_cell_measurements_improved(~pos_rosin_cell_index);



        pos_mu_3sigma_cell_index =mean_cell_measurements_improved> parsed_metric_improved_all_fuzzy.parsed_metric_all_fuzzy_info.thrWeak1;
        pos_mu_3sigma_cell_count = sum(pos_mu_3sigma_cell_index);
        pos_mu_3sigma_measurements = mean_cell_measurements_improved(pos_mu_3sigma_cell_index);
        neg_mu_3sigma_measurements = mean_cell_measurements_improved(~pos_mu_3sigma_cell_index);

        pos_mu_3sigma_moderate_cell_index =mean_cell_measurements_improved> parsed_metric_improved_all_fuzzy.parsed_metric_all_fuzzy_info.thrModerate1;
        pos_mu_3sigma_moderate_cell_count = sum(pos_mu_3sigma_moderate_cell_index);
        pos_mu_3sigma_moderate_measurements = mean_cell_measurements_improved(pos_mu_3sigma_moderate_cell_index);
        neg_mu_3sigma_moderate_measurements = mean_cell_measurements_improved(~pos_mu_3sigma_moderate_cell_index);

        
        
        pos_GMM_two_default_cell_index =mean_cell_measurements_improved> parsed_metric_improved_all_GMM.parsed_metric_all_GMM_2_info.mean_cell_thres_default_GMM_mean;
        pos_GMM_two_default_cell_count = sum(pos_GMM_two_default_cell_index);
        pos_GMM_two_default_measurements = mean_cell_measurements_improved(pos_GMM_two_default_cell_index);
        neg_GMM_two_default_measurements = mean_cell_measurements_improved(~pos_GMM_two_default_cell_index);


        pos_GMM_two_moments_cell_index =mean_cell_measurements_improved> parsed_metric_improved_all_GMM.parsed_metric_all_GMM_2_info.mean_cell_thres_moments_GMM_mean;
        pos_GMM_two_moments_cell_count = sum(pos_GMM_two_moments_cell_index);
        pos_GMM_two_moments_measurements = mean_cell_measurements_improved(pos_GMM_two_moments_cell_index);
        neg_GMM_two_moments_measurements = mean_cell_measurements_improved(~pos_GMM_two_moments_cell_index);

    end


    row_WSI{13} = pos_otsu_cell_count;
    row_WSI{14} = pos_moments_cell_count;
    row_WSI{15} = pos_rosin_cell_count;
    row_WSI{16} = pos_mu_3sigma_cell_count;
    row_WSI{17} = pos_mu_3sigma_moderate_cell_count;
    row_WSI{18} = pos_GMM_two_default_cell_count;
    row_WSI{19} = pos_GMM_two_moments_cell_count;

    row_WSI{20} = pos_otsu_cell_count/nuclei_information.nuclei_count;
    row_WSI{21} = pos_moments_cell_count/nuclei_information.nuclei_count;
    row_WSI{22} = pos_rosin_cell_count/nuclei_information.nuclei_count;
    row_WSI{23} = pos_mu_3sigma_cell_count/nuclei_information.nuclei_count;
    row_WSI{24} = pos_mu_3sigma_moderate_cell_count/nuclei_information.nuclei_count;
    row_WSI{25} = pos_GMM_two_default_cell_count/nuclei_information.nuclei_count;
    row_WSI{26} = pos_GMM_two_moments_cell_count/nuclei_information.nuclei_count;

    row_WSI{27} = pos_otsu_cell_count/nuclei_information.total_tissue_area_in_mm;
    row_WSI{28} = pos_moments_cell_count/nuclei_information.total_tissue_area_in_mm;
    row_WSI{29} = pos_rosin_cell_count/nuclei_information.total_tissue_area_in_mm;
    row_WSI{30} = pos_mu_3sigma_cell_count/nuclei_information.total_tissue_area_in_mm;
    row_WSI{31} = pos_mu_3sigma_moderate_cell_count/nuclei_information.total_tissue_area_in_mm;
    row_WSI{32} = pos_GMM_two_default_cell_count/nuclei_information.total_tissue_area_in_mm;
    row_WSI{33} = pos_GMM_two_moments_cell_count/nuclei_information.total_tissue_area_in_mm;

    mu1_otsu = mean(pos_otsu_measurements(:));
    mu2_otsu = mean(neg_otsu_measurements(:));
    s1_otsu = std(pos_otsu_measurements(:));
    s2_otsu = std(neg_otsu_measurements(:));

    row_WSI{34} =mu1_otsu;
    row_WSI{35} = mu2_otsu;
    row_WSI{36} = s1_otsu;
    row_WSI{37} = s2_otsu;
    row_WSI{38} = calc_overlap_twonormal(s1_otsu,s2_otsu,mu1_otsu,mu2_otsu,xstart_mean_median,xend_mean_median,bin_width_mean_median);


    mu1_moments = mean(pos_moments_measurements(:));
    mu2_moments = mean(neg_moments_measurements(:));
    s1_moments = std(pos_moments_measurements(:));
    s2_moments = std(neg_moments_measurements(:));

    row_WSI{39} =mu1_moments;
    row_WSI{40} = mu2_moments;
    row_WSI{41} = s1_moments;
    row_WSI{42} = s2_moments;
    row_WSI{43} = calc_overlap_twonormal(s1_moments,s2_moments,mu1_moments,mu2_moments,xstart_mean_median,xend_mean_median,bin_width_mean_median);




    if(percent<1)

        mu1_rosin = 0;
        mu2_rosin = 0;
        s1_rosin = 0;
        s2_rosin = 0;
        in_rosin = 0;

        mu1_mu_3sigma = 0;
        mu2_mu_3sigma = 0;
        s1_mu_3sigma = 0;
        s2_mu_3sigma = 0;
        in_mu_3sigma = 0;
        
        
        mu1_mu_3sigma_moderate = 0;
        mu2_mu_3sigma_moderate = 0;
        s1_mu_3sigma_moderate = 0;
        s2_mu_3sigma_moderate = 0;
        in_mu_3sigma_moderate = 0;
        
        
        mu1_GMM_two_default = 0;
        mu2_GMM_two_default = 0;
        s1_GMM_two_default = 0;
        s2_GMM_two_default = 0;
        in_GMM_two_default = 0;

        mu1_GMM_two_moments = 0;
        mu2_GMM_two_moments = 0;
        s1_GMM_two_moments = 0;
        s2_GMM_two_moments = 0;
        in_GMM_two_moments = 0;




    else


        mu1_rosin = mean(pos_rosin_measurements(:));
        mu2_rosin = mean(neg_rosin_measurements(:));
        s1_rosin = std(pos_rosin_measurements(:));
        s2_rosin = std(neg_rosin_measurements(:));
        in_rosin = calc_overlap_twonormal(s1_rosin,s2_rosin,mu1_rosin,mu2_rosin,xstart_mean_median,xend_mean_median,bin_width_mean_median);
        [mu1_rosin,mu2_rosin, s1_rosin, s2_rosin, in_rosin] = update_nan_values(mu1_rosin,mu2_rosin, s1_rosin, s2_rosin, in_rosin);


        mu1_mu_3sigma = mean(pos_mu_3sigma_measurements(:));
        mu2_mu_3sigma = mean(neg_mu_3sigma_measurements(:));
        s1_mu_3sigma = std(pos_mu_3sigma_measurements(:));
        s2_mu_3sigma = std(neg_mu_3sigma_measurements(:));
        in_mu_3sigma = calc_overlap_twonormal(s1_mu_3sigma,s2_mu_3sigma,mu1_mu_3sigma,mu2_mu_3sigma,xstart_mean_median,xend_mean_median,bin_width_mean_median);
        [mu1_mu_3sigma,mu2_mu_3sigma, s1_mu_3sigma, s2_mu_3sigma, in_mu_3sigma] = update_nan_values(mu1_mu_3sigma,mu2_mu_3sigma, s1_mu_3sigma, s2_mu_3sigma, in_mu_3sigma);


        mu1_mu_3sigma_moderate = mean(pos_mu_3sigma_moderate_measurements(:));
        mu2_mu_3sigma_moderate = mean(neg_mu_3sigma_moderate_measurements(:));
        s1_mu_3sigma_moderate = std(pos_mu_3sigma_moderate_measurements(:));
        s2_mu_3sigma_moderate = std(neg_mu_3sigma_moderate_measurements(:));
        in_mu_3sigma_moderate = calc_overlap_twonormal(s1_mu_3sigma_moderate,s2_mu_3sigma_moderate,mu1_mu_3sigma_moderate,mu2_mu_3sigma_moderate,xstart_mean_median,xend_mean_median,bin_width_mean_median);
        [mu1_mu_3sigma_moderate,mu2_mu_3sigma_moderate, s1_mu_3sigma_moderate, s2_mu_3sigma_moderate, in_mu_3sigma_moderate] = update_nan_values(mu1_mu_3sigma_moderate,mu2_mu_3sigma_moderate, s1_mu_3sigma_moderate, s2_mu_3sigma_moderate, in_mu_3sigma_moderate);



        mu1_GMM_two_default= mean(pos_GMM_two_default_measurements(:));
        mu2_GMM_two_default = mean(neg_GMM_two_default_measurements(:));
        s1_GMM_two_default = std(pos_GMM_two_default_measurements(:));
        s2_GMM_two_default = std(neg_GMM_two_default_measurements(:));
        in_GMM_two_default = calc_overlap_twonormal(s1_GMM_two_default,s2_GMM_two_default,mu1_GMM_two_default,mu2_GMM_two_default,xstart_mean_median,xend_mean_median,bin_width_mean_median);
        [mu1_GMM_two_default,mu2_GMM_two_default, s1_GMM_two_default, s2_GMM_two_default, in_GMM_two_default] = update_nan_values(mu1_GMM_two_default,mu2_GMM_two_default, s1_GMM_two_default, s2_GMM_two_default, in_GMM_two_default);



        mu1_GMM_two_moments= mean(pos_GMM_two_moments_measurements(:));
        mu2_GMM_two_moments = mean(neg_GMM_two_moments_measurements(:));
        s1_GMM_two_moments = std(pos_GMM_two_moments_measurements(:));
        s2_GMM_two_moments = std(neg_GMM_two_moments_measurements(:));
        in_GMM_two_moments = calc_overlap_twonormal(s1_GMM_two_moments,s2_GMM_two_moments,mu1_GMM_two_moments,mu2_GMM_two_moments,xstart_mean_median,xend_mean_median,bin_width_mean_median);
        [mu1_GMM_two_moments,mu2_GMM_two_moments, s1_GMM_two_moments, s2_GMM_two_moments, in_GMM_two_moments] = update_nan_values(mu1_GMM_two_moments,mu2_GMM_two_moments, s1_GMM_two_moments, s2_GMM_two_moments, in_GMM_two_moments);
    end

    row_WSI{44} =mu1_rosin;
    row_WSI{45} = mu2_rosin;
    row_WSI{46} = s1_rosin;
    row_WSI{47} = s2_rosin;
    row_WSI{48} = in_rosin;

    row_WSI{49} =mu1_mu_3sigma;
    row_WSI{50} = mu2_mu_3sigma;
    row_WSI{51} = s1_mu_3sigma;
    row_WSI{52} = s2_mu_3sigma;
    row_WSI{53} = in_mu_3sigma;

    row_WSI{54} =mu1_mu_3sigma_moderate;
    row_WSI{55} = mu2_mu_3sigma_moderate;
    row_WSI{56} = s1_mu_3sigma_moderate;
    row_WSI{57} = s2_mu_3sigma_moderate;
    row_WSI{58} = in_mu_3sigma_moderate;
    
    
    row_WSI{59} =mu1_GMM_two_default;
    row_WSI{60} = mu2_GMM_two_default;
    row_WSI{61} = s1_GMM_two_default;
    row_WSI{62} = s2_GMM_two_default;
    row_WSI{63} = in_GMM_two_default;


    row_WSI{64} =mu1_GMM_two_moments;
    row_WSI{65} = mu2_GMM_two_moments;
    row_WSI{66} = s1_GMM_two_moments;
    row_WSI{67} = s2_GMM_two_moments;
    row_WSI{68} = in_GMM_two_moments;



    close all;

    %Non Zero
    row_WSI{69} = parsed_metric_improved_all.parsed_metric_non_zero_info.mean_cell_thres_otsu;
    row_WSI{70} = parsed_metric_improved_all.parsed_metric_non_zero_info.mean_cell_thres_moments;

    if(percent<1)
        row_WSI{71} = 0;
        row_WSI{72} = 0;
        row_WSI{73} = 0;
    else
        row_WSI{71} = parsed_metric_improved_all.parsed_metric_non_zero_info.mean_cell_thres_rosin;
        row_WSI{72} = parsed_metric_improved_all_GMM.parsed_metric_non_zero_GMM_2_info.mean_cell_thres_default_GMM_mean;
        row_WSI{73} = parsed_metric_improved_all_GMM.parsed_metric_non_zero_GMM_2_info.mean_cell_thres_moments_GMM_mean;
    end

    pos_non_zero_otsu_cell_index =mean_cell_measurements_improved>parsed_metric_improved_all.parsed_metric_non_zero_info.mean_cell_thres_otsu;
    pos_non_zero_otsu_cell_count = sum(pos_non_zero_otsu_cell_index);
    pos_non_zero_otsu_measurements = mean_cell_measurements_improved(pos_non_zero_otsu_cell_index);
    neg_non_zero_otsu_measurements = mean_cell_measurements_improved(~pos_non_zero_otsu_cell_index);

    pos_non_zero_moments_cell_index =mean_cell_measurements_improved>parsed_metric_improved_all.parsed_metric_non_zero_info.mean_cell_thres_moments;
    pos_non_zero_moments_cell_count = sum(pos_non_zero_moments_cell_index);
    pos_non_zero_moments_measurements = mean_cell_measurements_improved(pos_non_zero_moments_cell_index);
    neg_non_zero_moments_measurements = mean_cell_measurements_improved(~pos_non_zero_moments_cell_index);


    if(percent<1)
        pos_non_zero_rosin_cell_count =0;
        pos_non_zero_GMM_two_default_cell_count =0;
        pos_non_zero_GMM_two_moments_cell_count =0;

    else

        pos_non_zero_rosin_cell_index =mean_cell_measurements_improved>parsed_metric_improved_all.parsed_metric_non_zero_info.mean_cell_thres_rosin;
        pos_non_zero_rosin_cell_count = sum(pos_non_zero_rosin_cell_index);
        pos_non_zero_rosin_measurements = mean_cell_measurements_improved(pos_non_zero_rosin_cell_index);
        neg_non_zero_rosin_measurements = mean_cell_measurements_improved(~pos_non_zero_rosin_cell_index);

        pos_non_zero_GMM_two_default_cell_index =mean_cell_measurements_improved>parsed_metric_improved_all_GMM.parsed_metric_non_zero_GMM_2_info.mean_cell_thres_default_GMM_mean;
        pos_non_zero_GMM_two_default_cell_count = sum(pos_non_zero_GMM_two_default_cell_index);
        pos_non_zero_GMM_two_default_measurements = mean_cell_measurements_improved(pos_non_zero_GMM_two_default_cell_index);
        neg_non_zero_GMM_two_default_measurements = mean_cell_measurements_improved(~pos_non_zero_GMM_two_default_cell_index);

        pos_non_zero_GMM_two_moments_cell_index =mean_cell_measurements_improved>parsed_metric_improved_all_GMM.parsed_metric_non_zero_GMM_2_info.mean_cell_thres_moments_GMM_mean;
        pos_non_zero_GMM_two_moments_cell_count = sum(pos_non_zero_GMM_two_moments_cell_index);
        pos_non_zero_GMM_two_moments_measurements = mean_cell_measurements_improved(pos_non_zero_GMM_two_moments_cell_index);
        neg_non_zero_GMM_two_moments_measurements = mean_cell_measurements_improved(~pos_non_zero_GMM_two_moments_cell_index);

    end


    row_WSI{74} = pos_non_zero_otsu_cell_count;
    row_WSI{75} = pos_non_zero_moments_cell_count;
    row_WSI{76} = pos_non_zero_rosin_cell_count;
    row_WSI{77} = pos_non_zero_GMM_two_default_cell_count;
    row_WSI{78} = pos_non_zero_GMM_two_moments_cell_count;

    row_WSI{79} = pos_non_zero_otsu_cell_count/nuclei_information.nuclei_count;
    row_WSI{80} = pos_non_zero_moments_cell_count/nuclei_information.nuclei_count;
    row_WSI{81} = pos_non_zero_rosin_cell_count/nuclei_information.nuclei_count;
    row_WSI{82} = pos_non_zero_GMM_two_default_cell_count/nuclei_information.nuclei_count;
    row_WSI{83} = pos_non_zero_GMM_two_moments_cell_count/nuclei_information.nuclei_count;


    row_WSI{84} = pos_non_zero_otsu_cell_count/nuclei_information.total_tissue_area_in_mm;
    row_WSI{85} = pos_non_zero_moments_cell_count/nuclei_information.total_tissue_area_in_mm;
    row_WSI{86} = pos_non_zero_rosin_cell_count/nuclei_information.total_tissue_area_in_mm;
    row_WSI{87} = pos_non_zero_GMM_two_default_cell_count/nuclei_information.total_tissue_area_in_mm;
    row_WSI{88} = pos_non_zero_GMM_two_moments_cell_count/nuclei_information.total_tissue_area_in_mm;

    mu1_non_zero_otsu = mean(pos_non_zero_otsu_measurements(:));
    mu2_non_zero_otsu = mean(neg_non_zero_otsu_measurements(:));
    s1_non_zero_otsu = std(pos_non_zero_otsu_measurements(:));
    s2_non_zero_otsu = std(neg_non_zero_otsu_measurements(:));

    row_WSI{89} =mu1_non_zero_otsu;
    row_WSI{90} = mu2_non_zero_otsu;
    row_WSI{91} = s1_non_zero_otsu;
    row_WSI{92} = s2_non_zero_otsu;
    row_WSI{93} = calc_overlap_twonormal(s1_non_zero_otsu,s2_non_zero_otsu,mu1_non_zero_otsu,mu2_non_zero_otsu,xstart_mean_median,xend_mean_median,bin_width_mean_median);


    mu1_non_zero_moments = mean(pos_non_zero_moments_measurements(:));
    mu2_non_zero_moments = mean(neg_non_zero_moments_measurements(:));
    s1_non_zero_moments = std(pos_non_zero_moments_measurements(:));
    s2_non_zero_moments = std(neg_non_zero_moments_measurements(:));

    row_WSI{94} =mu1_non_zero_moments;
    row_WSI{95} = mu2_non_zero_moments;
    row_WSI{96} = s1_non_zero_moments;
    row_WSI{97} = s2_non_zero_moments;
    row_WSI{98} = calc_overlap_twonormal(s1_non_zero_moments,s2_non_zero_moments,mu1_non_zero_moments,mu2_non_zero_moments,xstart_mean_median,xend_mean_median,bin_width_mean_median);


    if(percent<1)

        mu1_non_zero_rosin =0;
        mu2_non_zero_rosin =0;
        s1_non_zero_rosin =0;
        s2_non_zero_rosin =0;
        in_non_zero_rosin =0;

        mu1_non_zero_GMM_two_default =0;
        mu2_non_zero_GMM_two_default =0;
        s1_non_zero_GMM_two_default =0;
        s2_non_zero_GMM_two_default =0;
        in_non_zero_GMM_two_default =0;

        mu1_non_zero_GMM_two_moments =0;
        mu2_non_zero_GMM_two_moments =0;
        s1_non_zero_GMM_two_moments =0;
        s2_non_zero_GMM_two_moments =0;
        in_non_zero_GMM_two_moments =0;

    else

        mu1_non_zero_rosin = mean(pos_non_zero_rosin_measurements(:));
        mu2_non_zero_rosin = mean(neg_non_zero_rosin_measurements(:));
        s1_non_zero_rosin = std(pos_non_zero_rosin_measurements(:));
        s2_non_zero_rosin = std(neg_non_zero_rosin_measurements(:));
        in_non_zero_rosin = calc_overlap_twonormal(s1_non_zero_rosin,s2_non_zero_rosin,mu1_non_zero_rosin,mu2_non_zero_rosin,xstart_mean_median,xend_mean_median,bin_width_mean_median);
        [mu1_non_zero_rosin,mu2_non_zero_rosin, s1_non_zero_rosin, s2_non_zero_rosin, in_non_zero_rosin] = update_nan_values(mu1_non_zero_rosin,mu2_non_zero_rosin, s1_non_zero_rosin, s2_non_zero_rosin, in_non_zero_rosin);


        mu1_non_zero_GMM_two_default = mean(pos_non_zero_GMM_two_default_measurements(:));
        mu2_non_zero_GMM_two_default = mean(neg_non_zero_GMM_two_default_measurements(:));
        s1_non_zero_GMM_two_default = std(pos_non_zero_GMM_two_default_measurements(:));
        s2_non_zero_GMM_two_default = std(neg_non_zero_GMM_two_default_measurements(:));
        in_non_zero_GMM_two_default = calc_overlap_twonormal(s1_non_zero_GMM_two_default,s2_non_zero_GMM_two_default,mu1_non_zero_GMM_two_default,mu2_non_zero_GMM_two_default,xstart_mean_median,xend_mean_median,bin_width_mean_median);
        [mu1_non_zero_GMM_two_default,mu2_non_zero_GMM_two_default, s1_non_zero_GMM_two_default, s2_non_zero_GMM_two_default, in_non_zero_GMM_two_default] = update_nan_values(mu1_non_zero_GMM_two_default,mu2_non_zero_GMM_two_default, s1_non_zero_GMM_two_default, s2_non_zero_GMM_two_default, in_non_zero_GMM_two_default);


        mu1_non_zero_GMM_two_moments = mean(pos_non_zero_GMM_two_moments_measurements(:));
        mu2_non_zero_GMM_two_moments = mean(neg_non_zero_GMM_two_moments_measurements(:));
        s1_non_zero_GMM_two_moments = std(pos_non_zero_GMM_two_moments_measurements(:));
        s2_non_zero_GMM_two_moments = std(neg_non_zero_GMM_two_moments_measurements(:));
        in_non_zero_GMM_two_moments = calc_overlap_twonormal(s1_non_zero_GMM_two_moments,s2_non_zero_GMM_two_moments,mu1_non_zero_GMM_two_moments,mu2_non_zero_GMM_two_moments,xstart_mean_median,xend_mean_median,bin_width_mean_median);
        [mu1_non_zero_GMM_two_moments,mu2_non_zero_GMM_two_moments, s1_non_zero_GMM_two_moments, s2_non_zero_GMM_two_moments, in_non_zero_GMM_two_moments] = update_nan_values(mu1_non_zero_GMM_two_moments,mu2_non_zero_GMM_two_moments, s1_non_zero_GMM_two_moments, s2_non_zero_GMM_two_moments, in_non_zero_GMM_two_moments);


    end


    row_WSI{99} =mu1_non_zero_rosin;
    row_WSI{100} = mu2_non_zero_rosin;
    row_WSI{101} = s1_non_zero_rosin;
    row_WSI{102} = s2_non_zero_rosin;
    row_WSI{103} = in_non_zero_rosin;

    row_WSI{104} =mu1_non_zero_GMM_two_default;
    row_WSI{105} = mu2_non_zero_GMM_two_default;
    row_WSI{106} = s1_non_zero_GMM_two_default;
    row_WSI{107} = s2_non_zero_GMM_two_default;
    row_WSI{108} =in_non_zero_GMM_two_default;

    row_WSI{109} =mu1_non_zero_GMM_two_moments;
    row_WSI{110} = mu2_non_zero_GMM_two_moments;
    row_WSI{111} = s1_non_zero_GMM_two_moments;
    row_WSI{112} = s2_non_zero_GMM_two_moments;
    row_WSI{113} =in_non_zero_GMM_two_moments;


    if(percent<1)

        row_WSI{114} =0;
        row_WSI{115}=0;

        row_WSI{116} =0;
        row_WSI{117}=0;
    else

        row_WSI{114} = parsed_metric_improved_all_GMM.parsed_metric_all_GMM_2_info.default_GMM_mean.AIC;
        row_WSI{115} = parsed_metric_improved_all_GMM.parsed_metric_all_GMM_2_info.GMM_mean.AIC;

        row_WSI{116} = parsed_metric_improved_all_GMM.parsed_metric_non_zero_GMM_2_info.default_GMM_mean.AIC;
        row_WSI{117} = parsed_metric_improved_all_GMM.parsed_metric_non_zero_GMM_2_info.GMM_mean.AIC;
    end
    close all;


end