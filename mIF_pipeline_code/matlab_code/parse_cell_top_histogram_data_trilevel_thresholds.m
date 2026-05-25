%Function to parse top cell pixel  histogram data and return row vector for table.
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

function   row_WSI = parse_cell_top_histogram_data_trilevel_thresholds(slideID, kit_name, channel_name,percent,nuclei_information,parsed_metric_improved_all,parsed_metric_improved_all_GMM,mean_cell_measurements_improved)


    %
    % WSI_names=["Slide_ID","kit_name", "channel_name",...
    %     "Top_percentage", "Metric_type",...
    %     "Improved_WSI_Cell_Moments_tri", "Improved_WSI_Cell_GMM_three_default","Improved_WSI_Cell_GMM_three_Moments",  ...
    %     "Improved_WSI_Cell_Moments_tri_2","Improved_WSI_Cell_GMM_three_default_2","Improved_WSI_Cell_GMM_three_Moments_2",...
    %     "Improved_WSI_Cell_Count_Moments_tri","Improved_WSI_Cell_Count_GMM_three_default","Improved_WSI_Cell_Count_GMM_three_Moments",...
    %     "Improved_WSI_Cell_Count_Moments_tri_2","Improved_WSI_Cell_Count_GMM_three_default_2","Improved_WSI_Cell_Count_GMM_three_Moments_2",...
    %     "Improved_WSI_Cell_Percentage_Moments_tri","Improved_WSI_Cell_Percentage_GMM_three_default","Improved_WSI_Cell_Percentage_GMM_three_Moments",...
    %     "Improved_WSI_Cell_Percentage_Moments_tri_2","Improved_WSI_Cell_Percentage_GMM_three_default_2","Improved_WSI_Cell_Percentage_GMM_three_Moments_2",......
    %     "Improved_WSI_Cell_Density_Moments_tri","Improved_WSI_Cell_Density_GMM_three_default","Improved_WSI_Cell_Density_GMM_three_Moments",...
    %     "Improved_WSI_Cell_Density_Moments_tri_2","Improved_WSI_Cell_Density_GMM_three_default_2","Improved_WSI_Cell_Density_GMM_three_Moments_2",...
    %     "Improved_WSI_Cell_mu_1_Moments_tri","Improved_WSI_Cell_mu_2_Moments_tri","Improved_WSI_Cell_s1_Moments_tri","Improved_WSI_Cell_s2_Moments_tri", "Improved_WSI_Cell_Intersection_Moments_tri",...
    %     "Improved_WSI_Cell_mu_1_GMM_three_default","Improved_WSI_Cell_mu_2_GMM_three_default","Improved_WSI_Cell_s1_GMM_three_default","Improved_WSI_Cell_s2_GMM_three_default", "Improved_WSI_Cell_Intersection_GMM_three_default",...
    %     "Improved_WSI_Cell_mu_1_GMM_three_Moments","Improved_WSI_Cell_mu_2_GMM_three_Moments","Improved_WSI_Cell_s1_GMM_three_Moments","Improved_WSI_Cell_s2_GMM_three_Moments", "Improved_WSI_Cell_Intersection_GMM_three_Moments",...
    %     "Improved_WSI_Cell_mu_1_Moments_tri_2","Improved_WSI_Cell_mu_2_Moments_tri_2","Improved_WSI_Cell_s1_Moments_tri_2","Improved_WSI_Cell_s2_Moments_tri_2", "Improved_WSI_Cell_Intersection_Moments_tri_2",...
    %     "Improved_WSI_Cell_mu_1_GMM_three_default_2","Improved_WSI_Cell_mu_2_GMM_three_default_2","Improved_WSI_Cell_s1_GMM_three_default_2","Improved_WSI_Cell_s2_GMM_three_default_2", "Improved_WSI_Cell_Intersection_GMM_three_default_2",...
    %     "Improved_WSI_Cell_mu_1_GMM_three_Moments_2","Improved_WSI_Cell_mu_2_GMM_three_Moments_2","Improved_WSI_Cell_s1_GMM_three_Moments_2","Improved_WSI_Cell_s2_GMM_three_Moments_2", "Improved_WSI_Cell_Intersection_GMM_three_Moments_2",...
    %     "Improved_WSI_Cell_Moments_tri_non_zero","Improved_WSI_Cell_GMM_three_default_non_zero","Improved_WSI_Cell_GMM_three_Moments_non_zero",...
    %     "Improved_WSI_Cell_Moments_tri_2_non_zero","Improved_WSI_Cell_GMM_three_default_2_non_zero","Improved_WSI_Cell_GMM_three_Moments_2_non_zero",...
    %     "Improved_WSI_Cell_Count_Moments_tri_non_zero","Improved_WSI_Cell_Count_GMM_three_default_non_zero","Improved_WSI_Cell_Count_GMM_three_Moments_non_zero",...
    %     "Improved_WSI_Cell_Count_Moments_tri_2_non_zero","Improved_WSI_Cell_Count_GMM_three_default_2_non_zero","Improved_WSI_Cell_Count_GMM_three_Moments_2_non_zero",...
    %     "Improved_WSI_Cell_Percentage_Moments_tri_non_zero","Improved_WSI_Cell_Percentage_GMM_three_default_non_zero","Improved_WSI_Cell_Percentage_GMM_three_Moments_non_zero",...
    %     "Improved_WSI_Cell_Percentage_Moments_tri_2_non_zero","Improved_WSI_Cell_Percentage_GMM_three_default_2_non_zero","Improved_WSI_Cell_Percentage_GMM_three_Moments_2_non_zero",......
    %     "Improved_WSI_Cell_Density_Moments_tri_non_zero","Improved_WSI_Cell_Density_GMM_three_default_non_zero","Improved_WSI_Cell_Density_GMM_three_Moments_non_zero",...
    %     "Improved_WSI_Cell_Density_Moments_tri_2_non_zero","Improved_WSI_Cell_Density_GMM_three_default_2_non_zero","Improved_WSI_Cell_Density_GMM_three_Moments_2_non_zero",...
    %     "Improved_WSI_Cell_mu_1_Moments_tri_non_zero","Improved_WSI_Cell_mu_2_Moments_tri_non_zero","Improved_WSI_Cell_s1_Moments_tri_non_zero","Improved_WSI_Cell_s2_Moments_tri_non_zero", "Improved_WSI_Cell_Intersection_Moments_tri_non_zero",...
    %     "Improved_WSI_Cell_mu_1_GMM_three_default_non_zero","Improved_WSI_Cell_mu_2_GMM_three_default_non_zero","Improved_WSI_Cell_s1_GMM_three_default_non_zero","Improved_WSI_Cell_s2_GMM_three_default_non_zero", "Improved_WSI_Cell_Intersection_GMM_three_default_non_zero",...
    %     "Improved_WSI_Cell_mu_1_GMM_three_Moments_non_zero","Improved_WSI_Cell_mu_2_GMM_three_Moments_non_zero","Improved_WSI_Cell_s1_GMM_three_Moments_non_zero","Improved_WSI_Cell_s2_GMM_three_Moments_non_zero", "Improved_WSI_Cell_Intersection_GMM_three_Moments_non_zero",...
    %     "Improved_WSI_Cell_mu_1_Moments_tri_2_non_zero","Improved_WSI_Cell_mu_2_Moments_tri_2_non_zero","Improved_WSI_Cell_s1_Moments_tri_2_non_zero","Improved_WSI_Cell_s2_Moments_tri_2_non_zero", "Improved_WSI_Cell_Intersection_Moments_tri_2_non_zero",...
    %     "Improved_WSI_Cell_mu_1_GMM_three_default_2_non_zero","Improved_WSI_Cell_mu_2_GMM_three_default_2_non_zero","Improved_WSI_Cell_s1_GMM_three_default_2_non_zero","Improved_WSI_Cell_s2_GMM_three_default_2_non_zero", "Improved_WSI_Cell_Intersection_GMM_three_default_2_non_zero",...
    %     "Improved_WSI_Cell_mu_1_GMM_three_Moments_2_non_zero","Improved_WSI_Cell_mu_2_GMM_three_Moments_2_non_zero","Improved_WSI_Cell_s1_GMM_three_Moments_2_non_zero","Improved_WSI_Cell_s2_GMM_three_Moments_2_non_zero", "Improved_WSI_Cell_Intersection_GMM_three_Moments_2_non_zero",...
    %     "Improved_WSI_Cell_GMM_three_default_AIC","Improved_WSI_Cell_GMM_three_Moments_AIC",...
    %     "Improved_WSI_Cell_GMM_three_default_AIC_non_zero","Improved_WSI_Cell_GMM_three_Moments_AIC_non_zero",...
    %     ];


    row_WSI{1} = slideID;
    row_WSI{2} = kit_name;
    row_WSI{3} = channel_name;
    row_WSI{4}= 100*percent;
    row_WSI{5} = 'mean';


    xstart_mean_median = 0;
    xend_mean_median = 255;
    bin_width_mean_median = 1;
    mean_median_x = xstart_mean_median:bin_width_mean_median:xend_mean_median;

    for ii = 6:117
        row_WSI{ii}=0;
    end

    if(percent<1)


        row_WSI{6} = parsed_metric_improved_all.parsed_metric_all_info.mean_cell_thres_moments_trilevel_th1;
        row_WSI{9} = parsed_metric_improved_all.parsed_metric_all_info.mean_cell_thres_moments_trilevel_th2;


        pos_Moments_tri_cell_index =mean_cell_measurements_improved>  parsed_metric_improved_all.parsed_metric_all_info.mean_cell_thres_moments_trilevel_th1;
        pos_Moments_tri_cell_count = sum(pos_Moments_tri_cell_index);
        pos_Moments_tri_measurements = mean_cell_measurements_improved(pos_Moments_tri_cell_index);
        neg_Moments_tri_measurements = mean_cell_measurements_improved(~pos_Moments_tri_cell_index);

        pos_Moments_tri_2_cell_index =mean_cell_measurements_improved>  parsed_metric_improved_all.parsed_metric_all_info.mean_cell_thres_moments_trilevel_th2;
        pos_Moments_tri_2_cell_count = sum(pos_Moments_tri_2_cell_index);
        pos_Moments_tri_2_measurements = mean_cell_measurements_improved(pos_Moments_tri_2_cell_index);
        neg_Moments_tri_2_measurements = mean_cell_measurements_improved(~pos_Moments_tri_2_cell_index);

        row_WSI{12} = pos_Moments_tri_cell_count;
        row_WSI{15} = pos_Moments_tri_2_cell_count;



        row_WSI{18} = pos_Moments_tri_cell_count/nuclei_information.nuclei_count;
        row_WSI{21} = pos_Moments_tri_2_cell_count/nuclei_information.nuclei_count;



        row_WSI{24} = pos_Moments_tri_cell_count/nuclei_information.total_tissue_area_in_mm;
        row_WSI{27} = pos_Moments_tri_2_cell_count/nuclei_information.total_tissue_area_in_mm;



        mu1_Moments_tri= mean(pos_Moments_tri_measurements(:));
        mu2_Moments_tri = mean(neg_Moments_tri_measurements(:));
        s1_Moments_tri  = std(pos_Moments_tri_measurements(:));
        s2_Moments_tri  = std(neg_Moments_tri_measurements(:));
        in_Moments_tri = calc_overlap_twonormal(s1_Moments_tri,s2_Moments_tri,mu1_Moments_tri,mu2_Moments_tri,xstart_mean_median,xend_mean_median,bin_width_mean_median);
        [mu1_Moments_tri,mu2_Moments_tri, s1_Moments_tri, s2_Moments_tri, in_Moments_tri] = update_nan_values(mu1_Moments_tri,mu2_Moments_tri, s1_Moments_tri, s2_Moments_tri, in_Moments_tri);


        mu1_Moments_tri_2= mean(pos_Moments_tri_2_measurements(:));
        mu2_Moments_tri_2 = mean(neg_Moments_tri_2_measurements(:));
        s1_Moments_tri_2  = std(pos_Moments_tri_2_measurements(:));
        s2_Moments_tri_2  = std(neg_Moments_tri_2_measurements(:));
        in_Moments_tri_2 = calc_overlap_twonormal(s1_Moments_tri_2,s2_Moments_tri_2,mu1_Moments_tri_2,mu2_Moments_tri_2,xstart_mean_median,xend_mean_median,bin_width_mean_median);
        [mu1_Moments_tri_2,mu2_Moments_tri_2, s1_Moments_tri_2, s2_Moments_tri_2, in_Moments_tri_2] = update_nan_values(mu1_Moments_tri_2,mu2_Moments_tri_2, s1_Moments_tri_2, s2_Moments_tri_2, in_Moments_tri_2);



        row_WSI{30}  =mu1_Moments_tri;
        row_WSI{31}  = mu2_Moments_tri;
        row_WSI{32}  = s1_Moments_tri;
        row_WSI{33}  = s2_Moments_tri;
        row_WSI{34}  = in_Moments_tri;


        row_WSI{45}  =mu1_Moments_tri_2;
        row_WSI{46}  = mu2_Moments_tri_2;
        row_WSI{47}  = s1_Moments_tri_2;
        row_WSI{48}  = s2_Moments_tri_2;
        row_WSI{49}  = in_Moments_tri_2;


        close all;

        %Non Zero

        row_WSI{60} = parsed_metric_improved_all.parsed_metric_non_zero_info.mean_cell_thres_moments_trilevel_th1;
        row_WSI{63} = parsed_metric_improved_all.parsed_metric_non_zero_info.mean_cell_thres_moments_trilevel_th2;


        pos_Moments_tri_cell_index =mean_cell_measurements_improved> parsed_metric_improved_all.parsed_metric_non_zero_info.mean_cell_thres_moments_trilevel_th1;
        pos_Moments_tri_cell_count = sum(pos_Moments_tri_cell_index);
        pos_Moments_tri_measurements = mean_cell_measurements_improved(pos_Moments_tri_cell_index);
        neg_Moments_tri_measurements = mean_cell_measurements_improved(~pos_Moments_tri_cell_index);

        pos_Moments_tri_2_cell_index =mean_cell_measurements_improved> parsed_metric_improved_all.parsed_metric_non_zero_info.mean_cell_thres_moments_trilevel_th2;
        pos_Moments_tri_2_cell_count = sum(pos_Moments_tri_2_cell_index);
        pos_Moments_tri_2_measurements = mean_cell_measurements_improved(pos_Moments_tri_2_cell_index);
        neg_Moments_tri_2_measurements = mean_cell_measurements_improved(~pos_Moments_tri_2_cell_index);





        row_WSI{66} = pos_Moments_tri_cell_count;
        row_WSI{69} = pos_Moments_tri_2_cell_count;



        row_WSI{72} = pos_Moments_tri_cell_count/nuclei_information.nuclei_count;
        row_WSI{75} = pos_Moments_tri_2_cell_count/nuclei_information.nuclei_count;


        row_WSI{78} = pos_Moments_tri_cell_count/nuclei_information.total_tissue_area_in_mm;
        row_WSI{81} = pos_Moments_tri_2_cell_count/nuclei_information.total_tissue_area_in_mm;



        mu1_Moments_tri= mean(pos_Moments_tri_measurements(:));
        mu2_Moments_tri = mean(neg_Moments_tri_measurements(:));
        s1_Moments_tri  = std(pos_Moments_tri_measurements(:));
        s2_Moments_tri  = std(neg_Moments_tri_measurements(:));
        in_Moments_tri = calc_overlap_twonormal(s1_Moments_tri,s2_Moments_tri,mu1_Moments_tri,mu2_Moments_tri,xstart_mean_median,xend_mean_median,bin_width_mean_median);
        [mu1_Moments_tri,mu2_Moments_tri, s1_Moments_tri, s2_Moments_tri, in_Moments_tri] = update_nan_values(mu1_Moments_tri,mu2_Moments_tri, s1_Moments_tri, s2_Moments_tri, in_Moments_tri);


        mu1_Moments_tri_2= mean(pos_Moments_tri_2_measurements(:));
        mu2_Moments_tri_2 = mean(neg_Moments_tri_2_measurements(:));
        s1_Moments_tri_2  = std(pos_Moments_tri_2_measurements(:));
        s2_Moments_tri_2  = std(neg_Moments_tri_2_measurements(:));
        in_Moments_tri_2 = calc_overlap_twonormal(s1_Moments_tri_2,s2_Moments_tri_2,mu1_Moments_tri_2,mu2_Moments_tri_2,xstart_mean_median,xend_mean_median,bin_width_mean_median);
        [mu1_Moments_tri_2,mu2_Moments_tri_2, s1_Moments_tri_2, s2_Moments_tri_2, in_Moments_tri_2] = update_nan_values(mu1_Moments_tri_2,mu2_Moments_tri_2, s1_Moments_tri_2, s2_Moments_tri_2, in_Moments_tri_2);



        row_WSI{84}  =mu1_Moments_tri;
        row_WSI{85}  = mu2_Moments_tri;
        row_WSI{86}  = s1_Moments_tri;
        row_WSI{87}  = s2_Moments_tri;
        row_WSI{88}  = in_Moments_tri;

        row_WSI{99}  =mu1_Moments_tri_2;
        row_WSI{100}  = mu2_Moments_tri_2;
        row_WSI{101}  = s1_Moments_tri_2;
        row_WSI{102}  = s2_Moments_tri_2;
        row_WSI{103}  = in_Moments_tri_2;


        close all;

    else

        %
        mu1 =parsed_metric_improved_all_GMM.parsed_metric_all_GMM_3_info.default_GMM_mean.mu(2);
        mu2 =parsed_metric_improved_all_GMM.parsed_metric_all_GMM_3_info.default_GMM_mean.mu(1);
        s1 =parsed_metric_improved_all_GMM.parsed_metric_all_GMM_3_info.default_GMM_mean.Sigma(2);
        s2 =parsed_metric_improved_all_GMM.parsed_metric_all_GMM_3_info.default_GMM_mean.Sigma(1);


        y_negative_mean = normpdf(mean_median_x,mu2,s2);
        y_positive_mean = normpdf(mean_median_x,mu1,s1);
        t_mean_cell_GMM_positive_index = y_positive_mean>y_negative_mean;

        default_crossing =mean_median_x(end);
        crossing_flag =0;
        x_index_pos = find(t_mean_cell_GMM_positive_index==1,1);
        if(~isempty(x_index_pos))
            default_crossing=mean_median_x(x_index_pos)-1;
            crossing_flag=1;
        end


        mu1 =parsed_metric_improved_all_GMM.parsed_metric_all_GMM_3_info.GMM_mean.mu(2);
        mu2 =parsed_metric_improved_all_GMM.parsed_metric_all_GMM_3_info.GMM_mean.mu(1);
        s1 =parsed_metric_improved_all_GMM.parsed_metric_all_GMM_3_info.GMM_mean.Sigma(2);
        s2 =parsed_metric_improved_all_GMM.parsed_metric_all_GMM_3_info.GMM_mean.Sigma(1);


        y_negative_mean = normpdf(mean_median_x,mu2,s2);
        y_positive_mean = normpdf(mean_median_x,mu1,s1);
        t_mean_cell_GMM_positive_index = y_positive_mean>y_negative_mean;

        moments_crossing =mean_median_x(end);
        crossing_flag =0;
        x_index_pos = find(t_mean_cell_GMM_positive_index==1,1);
        if(~isempty(x_index_pos))
            moments_crossing=mean_median_x(x_index_pos)-1;
            crossing_flag=1;
        end


        mu1 =parsed_metric_improved_all_GMM.parsed_metric_all_GMM_3_info.default_GMM_mean.mu(3);
        mu2 =parsed_metric_improved_all_GMM.parsed_metric_all_GMM_3_info.default_GMM_mean.mu(2);
        s1 =parsed_metric_improved_all_GMM.parsed_metric_all_GMM_3_info.default_GMM_mean.Sigma(3);
        s2 =parsed_metric_improved_all_GMM.parsed_metric_all_GMM_3_info.default_GMM_mean.Sigma(2);


        y_negative_mean = normpdf(mean_median_x,mu2,s2);
        y_positive_mean = normpdf(mean_median_x,mu1,s1);
        t_mean_cell_GMM_positive_index = y_positive_mean>y_negative_mean;

        default_crossing_2 =mean_median_x(end);
        crossing_flag =0;
        x_index_pos = find(t_mean_cell_GMM_positive_index==1,1);
        if(~isempty(x_index_pos))
            default_crossing_2=mean_median_x(x_index_pos)-1;
            crossing_flag=1;
        end


        mu1 =parsed_metric_improved_all_GMM.parsed_metric_all_GMM_3_info.GMM_mean.mu(3);
        mu2 =parsed_metric_improved_all_GMM.parsed_metric_all_GMM_3_info.GMM_mean.mu(2);
        s1 =parsed_metric_improved_all_GMM.parsed_metric_all_GMM_3_info.GMM_mean.Sigma(3);
        s2 =parsed_metric_improved_all_GMM.parsed_metric_all_GMM_3_info.GMM_mean.Sigma(2);


        y_negative_mean = normpdf(mean_median_x,mu2,s2);
        y_positive_mean = normpdf(mean_median_x,mu1,s1);
        t_mean_cell_GMM_positive_index = y_positive_mean>y_negative_mean;

        moments_crossing_2 =mean_median_x(end);
        crossing_flag =0;
        x_index_pos = find(t_mean_cell_GMM_positive_index==1,1);
        if(~isempty(x_index_pos))
            moments_crossing_2=mean_median_x(x_index_pos)-1;
            crossing_flag=1;
        end

        row_WSI{6} = parsed_metric_improved_all.parsed_metric_all_info.mean_cell_thres_moments_trilevel_th1;
        row_WSI{7} = default_crossing;
        row_WSI{8} = moments_crossing;

        row_WSI{9} = parsed_metric_improved_all.parsed_metric_all_info.mean_cell_thres_moments_trilevel_th2;
        row_WSI{10} = default_crossing_2;
        row_WSI{11} = moments_crossing_2;


        pos_Moments_tri_cell_index =mean_cell_measurements_improved>  parsed_metric_improved_all.parsed_metric_all_info.mean_cell_thres_moments_trilevel_th1;
        pos_Moments_tri_cell_count = sum(pos_Moments_tri_cell_index);
        pos_Moments_tri_measurements = mean_cell_measurements_improved(pos_Moments_tri_cell_index);
        neg_Moments_tri_measurements = mean_cell_measurements_improved(~pos_Moments_tri_cell_index);

        pos_Moments_tri_2_cell_index =mean_cell_measurements_improved>  parsed_metric_improved_all.parsed_metric_all_info.mean_cell_thres_moments_trilevel_th2;
        pos_Moments_tri_2_cell_count = sum(pos_Moments_tri_2_cell_index);
        pos_Moments_tri_2_measurements = mean_cell_measurements_improved(pos_Moments_tri_2_cell_index);
        neg_Moments_tri_2_measurements = mean_cell_measurements_improved(~pos_Moments_tri_2_cell_index);


        pos_GMM_three_default_cell_index =mean_cell_measurements_improved> default_crossing;
        pos_GMM_three_default_cell_count = sum(pos_GMM_three_default_cell_index);
        pos_GMM_three_default_measurements = mean_cell_measurements_improved(pos_GMM_three_default_cell_index);
        neg_GMM_three_default_measurements = mean_cell_measurements_improved(~pos_GMM_three_default_cell_index);


        pos_GMM_three_moments_cell_index =mean_cell_measurements_improved> moments_crossing;
        pos_GMM_three_moments_cell_count = sum(pos_GMM_three_moments_cell_index);
        pos_GMM_three_moments_measurements = mean_cell_measurements_improved(pos_GMM_three_moments_cell_index);
        neg_GMM_three_moments_measurements = mean_cell_measurements_improved(~pos_GMM_three_moments_cell_index);


        pos_GMM_three_default_2_cell_index =mean_cell_measurements_improved> default_crossing_2;
        pos_GMM_three_default_2_cell_count = sum(pos_GMM_three_default_2_cell_index);
        pos_GMM_three_default_2_measurements = mean_cell_measurements_improved(pos_GMM_three_default_2_cell_index);
        neg_GMM_three_default_2_measurements = mean_cell_measurements_improved(~pos_GMM_three_default_2_cell_index);


        pos_GMM_three_moments_2_cell_index =mean_cell_measurements_improved> moments_crossing_2;
        pos_GMM_three_moments_2_cell_count = sum(pos_GMM_three_moments_2_cell_index);
        pos_GMM_three_moments_2_measurements = mean_cell_measurements_improved(pos_GMM_three_moments_2_cell_index);
        neg_GMM_three_moments_2_measurements = mean_cell_measurements_improved(~pos_GMM_three_moments_2_cell_index);

        row_WSI{12} = pos_Moments_tri_cell_count;
        row_WSI{13} = pos_GMM_three_default_cell_count;
        row_WSI{14} = pos_GMM_three_moments_cell_count;
        row_WSI{15} = pos_Moments_tri_2_cell_count;
        row_WSI{16} = pos_GMM_three_default_2_cell_count;
        row_WSI{17} = pos_GMM_three_moments_2_cell_count;



        row_WSI{18} = pos_Moments_tri_cell_count/nuclei_information.nuclei_count;
        row_WSI{19} = pos_GMM_three_default_cell_count/nuclei_information.nuclei_count;
        row_WSI{20} = pos_GMM_three_moments_cell_count/nuclei_information.nuclei_count;
        row_WSI{21} = pos_Moments_tri_2_cell_count/nuclei_information.nuclei_count;
        row_WSI{22} = pos_GMM_three_default_2_cell_count/nuclei_information.nuclei_count;
        row_WSI{23} = pos_GMM_three_moments_2_cell_count/nuclei_information.nuclei_count;



        row_WSI{24} = pos_Moments_tri_cell_count/nuclei_information.total_tissue_area_in_mm;
        row_WSI{25} = pos_GMM_three_default_cell_count/nuclei_information.total_tissue_area_in_mm;
        row_WSI{26} = pos_GMM_three_moments_cell_count/nuclei_information.total_tissue_area_in_mm;
        row_WSI{27} = pos_Moments_tri_2_cell_count/nuclei_information.total_tissue_area_in_mm;
        row_WSI{28} = pos_GMM_three_default_2_cell_count/nuclei_information.total_tissue_area_in_mm;
        row_WSI{29} = pos_GMM_three_moments_2_cell_count/nuclei_information.total_tissue_area_in_mm;



        mu1_Moments_tri= mean(pos_Moments_tri_measurements(:));
        mu2_Moments_tri = mean(neg_Moments_tri_measurements(:));
        s1_Moments_tri  = std(pos_Moments_tri_measurements(:));
        s2_Moments_tri  = std(neg_Moments_tri_measurements(:));
        in_Moments_tri = calc_overlap_twonormal(s1_Moments_tri,s2_Moments_tri,mu1_Moments_tri,mu2_Moments_tri,xstart_mean_median,xend_mean_median,bin_width_mean_median);
        [mu1_Moments_tri,mu2_Moments_tri, s1_Moments_tri, s2_Moments_tri, in_Moments_tri] = update_nan_values(mu1_Moments_tri,mu2_Moments_tri, s1_Moments_tri, s2_Moments_tri, in_Moments_tri);


        mu1_Moments_tri_2= mean(pos_Moments_tri_2_measurements(:));
        mu2_Moments_tri_2 = mean(neg_Moments_tri_2_measurements(:));
        s1_Moments_tri_2  = std(pos_Moments_tri_2_measurements(:));
        s2_Moments_tri_2  = std(neg_Moments_tri_2_measurements(:));
        in_Moments_tri_2 = calc_overlap_twonormal(s1_Moments_tri_2,s2_Moments_tri_2,mu1_Moments_tri_2,mu2_Moments_tri_2,xstart_mean_median,xend_mean_median,bin_width_mean_median);
        [mu1_Moments_tri_2,mu2_Moments_tri_2, s1_Moments_tri_2, s2_Moments_tri_2, in_Moments_tri_2] = update_nan_values(mu1_Moments_tri_2,mu2_Moments_tri_2, s1_Moments_tri_2, s2_Moments_tri_2, in_Moments_tri_2);



        mu1_GMM_three_default= mean(pos_GMM_three_default_measurements(:));
        mu2_GMM_three_default = mean(neg_GMM_three_default_measurements(:));
        s1_GMM_three_default  = std(pos_GMM_three_default_measurements(:));
        s2_GMM_three_default  = std(neg_GMM_three_default_measurements(:));
        in_GMM_three_default = calc_overlap_twonormal(s1_GMM_three_default,s2_GMM_three_default,mu1_GMM_three_default,mu2_GMM_three_default,xstart_mean_median,xend_mean_median,bin_width_mean_median);
        [mu1_GMM_three_default,mu2_GMM_three_default, s1_GMM_three_default, s2_GMM_three_default, in_GMM_three_default] = update_nan_values(mu1_GMM_three_default,mu2_GMM_three_default, s1_GMM_three_default, s2_GMM_three_default, in_GMM_three_default);

        mu1_GMM_three_moments= mean(pos_GMM_three_moments_measurements(:));
        mu2_GMM_three_moments = mean(neg_GMM_three_moments_measurements(:));
        s1_GMM_three_moments  = std(pos_GMM_three_moments_measurements(:));
        s2_GMM_three_moments  = std(neg_GMM_three_moments_measurements(:));
        in_GMM_three_moments = calc_overlap_twonormal(s1_GMM_three_moments,s2_GMM_three_moments,mu1_GMM_three_moments,mu2_GMM_three_moments,xstart_mean_median,xend_mean_median,bin_width_mean_median);
        [mu1_GMM_three_moments,mu2_GMM_three_moments, s1_GMM_three_moments, s2_GMM_three_moments, in_GMM_three_moments] = update_nan_values(mu1_GMM_three_moments,mu2_GMM_three_moments, s1_GMM_three_moments, s2_GMM_three_moments, in_GMM_three_moments);


        mu1_GMM_three_default_2= mean(pos_GMM_three_default_2_measurements(:));
        mu2_GMM_three_default_2 = mean(neg_GMM_three_default_2_measurements(:));
        s1_GMM_three_default_2  = std(pos_GMM_three_default_2_measurements(:));
        s2_GMM_three_default_2  = std(neg_GMM_three_default_2_measurements(:));
        in_GMM_three_default_2 = calc_overlap_twonormal(s1_GMM_three_default_2,s2_GMM_three_default_2,mu1_GMM_three_default_2,mu2_GMM_three_default_2,xstart_mean_median,xend_mean_median,bin_width_mean_median);
        [mu1_GMM_three_default_2,mu2_GMM_three_default_2, s1_GMM_three_default_2, s2_GMM_three_default_2, in_GMM_three_default_2] = update_nan_values(mu1_GMM_three_default_2,mu2_GMM_three_default_2, s1_GMM_three_default_2, s2_GMM_three_default_2, in_GMM_three_default_2);

        mu1_GMM_three_moments_2= mean(pos_GMM_three_moments_2_measurements(:));
        mu2_GMM_three_moments_2 = mean(neg_GMM_three_moments_2_measurements(:));
        s1_GMM_three_moments_2  = std(pos_GMM_three_moments_2_measurements(:));
        s2_GMM_three_moments_2  = std(neg_GMM_three_moments_2_measurements(:));
        in_GMM_three_moments_2 = calc_overlap_twonormal(s1_GMM_three_moments_2,s2_GMM_three_moments_2,mu1_GMM_three_moments_2,mu2_GMM_three_moments_2,xstart_mean_median,xend_mean_median,bin_width_mean_median);
        [mu1_GMM_three_moments_2,mu2_GMM_three_moments_2, s1_GMM_three_moments_2, s2_GMM_three_moments_2, in_GMM_three_moments_2] = update_nan_values(mu1_GMM_three_moments_2,mu2_GMM_three_moments_2, s1_GMM_three_moments_2, s2_GMM_three_moments_2, in_GMM_three_moments_2);


        row_WSI{30}  =mu1_Moments_tri;
        row_WSI{31}  = mu2_Moments_tri;
        row_WSI{32}  = s1_Moments_tri;
        row_WSI{33}  = s2_Moments_tri;
        row_WSI{34}  = in_Moments_tri;

        row_WSI{35}  =mu1_GMM_three_default;
        row_WSI{36}  = mu2_GMM_three_default;
        row_WSI{37}  = s1_GMM_three_default;
        row_WSI{38}  = s2_GMM_three_default;
        row_WSI{39}  = in_GMM_three_default;

        row_WSI{40}  =mu1_GMM_three_moments;
        row_WSI{41}  = mu2_GMM_three_moments;
        row_WSI{42}  = s1_GMM_three_moments;
        row_WSI{43}  = s2_GMM_three_moments;
        row_WSI{44}  = in_GMM_three_moments;

        row_WSI{45}  =mu1_Moments_tri_2;
        row_WSI{46}  = mu2_Moments_tri_2;
        row_WSI{47}  = s1_Moments_tri_2;
        row_WSI{48}  = s2_Moments_tri_2;
        row_WSI{49}  = in_Moments_tri_2;


        row_WSI{50}  =mu1_GMM_three_default_2;
        row_WSI{51}  = mu2_GMM_three_default_2;
        row_WSI{52}  = s1_GMM_three_default_2;
        row_WSI{53}  = s2_GMM_three_default_2;
        row_WSI{54}  = in_GMM_three_default_2;


        row_WSI{55}  =mu1_GMM_three_moments_2;
        row_WSI{56}  = mu2_GMM_three_moments_2;
        row_WSI{57}  = s1_GMM_three_moments_2;
        row_WSI{58}  = s2_GMM_three_moments_2;
        row_WSI{59}  = in_GMM_three_moments_2;

        close all;

        %Non Zero

        mu1 =parsed_metric_improved_all_GMM.parsed_metric_non_zero_GMM_3_info.default_GMM_mean.mu(2);
        mu2 =parsed_metric_improved_all_GMM.parsed_metric_non_zero_GMM_3_info.default_GMM_mean.mu(1);
        s1 =parsed_metric_improved_all_GMM.parsed_metric_non_zero_GMM_3_info.default_GMM_mean.Sigma(2);
        s2 =parsed_metric_improved_all_GMM.parsed_metric_non_zero_GMM_3_info.default_GMM_mean.Sigma(1);

        y_negative_mean = normpdf(mean_median_x,mu2,s2);
        y_positive_mean = normpdf(mean_median_x,mu1,s1);
        t_mean_cell_GMM_positive_index = y_positive_mean>y_negative_mean;

        default_crossing =mean_median_x(end);
        crossing_flag =0;
        x_index_pos = find(t_mean_cell_GMM_positive_index==1,1);
        if(~isempty(x_index_pos))
            default_crossing=mean_median_x(x_index_pos)-1;
            crossing_flag=1;
        end

        mu1 =parsed_metric_improved_all_GMM.parsed_metric_non_zero_GMM_3_info.GMM_mean.mu(2);
        mu2 =parsed_metric_improved_all_GMM.parsed_metric_non_zero_GMM_3_info.GMM_mean.mu(1);
        s1 =parsed_metric_improved_all_GMM.parsed_metric_non_zero_GMM_3_info.GMM_mean.Sigma(2);
        s2 =parsed_metric_improved_all_GMM.parsed_metric_non_zero_GMM_3_info.GMM_mean.Sigma(1);


        y_negative_mean = normpdf(mean_median_x,mu2,s2);
        y_positive_mean = normpdf(mean_median_x,mu1,s1);
        t_mean_cell_GMM_positive_index = y_positive_mean>y_negative_mean;

        moments_crossing =mean_median_x(end);
        crossing_flag =0;
        x_index_pos = find(t_mean_cell_GMM_positive_index==1,1);
        if(~isempty(x_index_pos))
            moments_crossing=mean_median_x(x_index_pos)-1;
            crossing_flag=1;
        end

        mu1 =parsed_metric_improved_all_GMM.parsed_metric_non_zero_GMM_3_info.default_GMM_mean.mu(3);
        mu2 =parsed_metric_improved_all_GMM.parsed_metric_non_zero_GMM_3_info.default_GMM_mean.mu(2);
        s1 =parsed_metric_improved_all_GMM.parsed_metric_non_zero_GMM_3_info.default_GMM_mean.Sigma(3);
        s2 =parsed_metric_improved_all_GMM.parsed_metric_non_zero_GMM_3_info.default_GMM_mean.Sigma(2);


        y_negative_mean = normpdf(mean_median_x,mu2,s2);
        y_positive_mean = normpdf(mean_median_x,mu1,s1);
        t_mean_cell_GMM_positive_index = y_positive_mean>y_negative_mean;

        default_crossing_2 =mean_median_x(end);
        crossing_flag =0;
        x_index_pos = find(t_mean_cell_GMM_positive_index==1,1);
        if(~isempty(x_index_pos))
            default_crossing_2=mean_median_x(x_index_pos)-1;
            crossing_flag=1;
        end

        mu1 =parsed_metric_improved_all_GMM.parsed_metric_non_zero_GMM_3_info.GMM_mean.mu(3);
        mu2 =parsed_metric_improved_all_GMM.parsed_metric_non_zero_GMM_3_info.GMM_mean.mu(2);
        s1 =parsed_metric_improved_all_GMM.parsed_metric_non_zero_GMM_3_info.GMM_mean.Sigma(3);
        s2 =parsed_metric_improved_all_GMM.parsed_metric_non_zero_GMM_3_info.GMM_mean.Sigma(2);


        y_negative_mean = normpdf(mean_median_x,mu2,s2);
        y_positive_mean = normpdf(mean_median_x,mu1,s1);
        t_mean_cell_GMM_positive_index = y_positive_mean>y_negative_mean;

        moments_crossing_2 =mean_median_x(end);
        crossing_flag =0;
        x_index_pos = find(t_mean_cell_GMM_positive_index==1,1);
        if(~isempty(x_index_pos))
            moments_crossing_2=mean_median_x(x_index_pos)-1;
            crossing_flag=1;
        end



        row_WSI{60} = parsed_metric_improved_all.parsed_metric_non_zero_info.mean_cell_thres_moments_trilevel_th1;
        row_WSI{61} = default_crossing;
        row_WSI{62} = moments_crossing;

        row_WSI{63} = parsed_metric_improved_all.parsed_metric_non_zero_info.mean_cell_thres_moments_trilevel_th2;
        row_WSI{64} = default_crossing_2;
        row_WSI{65} = moments_crossing_2;


        pos_Moments_tri_cell_index =mean_cell_measurements_improved> parsed_metric_improved_all.parsed_metric_non_zero_info.mean_cell_thres_moments_trilevel_th1;
        pos_Moments_tri_cell_count = sum(pos_Moments_tri_cell_index);
        pos_Moments_tri_measurements = mean_cell_measurements_improved(pos_Moments_tri_cell_index);
        neg_Moments_tri_measurements = mean_cell_measurements_improved(~pos_Moments_tri_cell_index);

        pos_Moments_tri_2_cell_index =mean_cell_measurements_improved> parsed_metric_improved_all.parsed_metric_non_zero_info.mean_cell_thres_moments_trilevel_th2;
        pos_Moments_tri_2_cell_count = sum(pos_Moments_tri_2_cell_index);
        pos_Moments_tri_2_measurements = mean_cell_measurements_improved(pos_Moments_tri_2_cell_index);
        neg_Moments_tri_2_measurements = mean_cell_measurements_improved(~pos_Moments_tri_2_cell_index);





        pos_GMM_three_default_cell_index =mean_cell_measurements_improved> default_crossing;
        pos_GMM_three_default_cell_count = sum(pos_GMM_three_default_cell_index);
        pos_GMM_three_default_measurements = mean_cell_measurements_improved(pos_GMM_three_default_cell_index);
        neg_GMM_three_default_measurements = mean_cell_measurements_improved(~pos_GMM_three_default_cell_index);


        pos_GMM_three_moments_cell_index =mean_cell_measurements_improved> moments_crossing;
        pos_GMM_three_moments_cell_count = sum(pos_GMM_three_moments_cell_index);
        pos_GMM_three_moments_measurements = mean_cell_measurements_improved(pos_GMM_three_moments_cell_index);
        neg_GMM_three_moments_measurements = mean_cell_measurements_improved(~pos_GMM_three_moments_cell_index);

        pos_GMM_three_default_2_cell_index =mean_cell_measurements_improved> default_crossing_2;
        pos_GMM_three_default_2_cell_count = sum(pos_GMM_three_default_2_cell_index);
        pos_GMM_three_default_2_measurements = mean_cell_measurements_improved(pos_GMM_three_default_2_cell_index);
        neg_GMM_three_default_2_measurements = mean_cell_measurements_improved(~pos_GMM_three_default_2_cell_index);

        pos_GMM_three_moments_2_cell_index =mean_cell_measurements_improved> moments_crossing_2;
        pos_GMM_three_moments_2_cell_count = sum(pos_GMM_three_moments_2_cell_index);
        pos_GMM_three_moments_2_measurements = mean_cell_measurements_improved(pos_GMM_three_moments_2_cell_index);
        neg_GMM_three_moments_2_measurements = mean_cell_measurements_improved(~pos_GMM_three_moments_2_cell_index);


        row_WSI{66} = pos_Moments_tri_cell_count;

        row_WSI{67} = pos_GMM_three_default_cell_count;
        row_WSI{68} = pos_GMM_three_moments_cell_count;
        row_WSI{69} = pos_Moments_tri_2_cell_count;
        row_WSI{70} = pos_GMM_three_default_2_cell_count;
        row_WSI{71} = pos_GMM_three_moments_2_cell_count;



        row_WSI{72} = pos_Moments_tri_cell_count/nuclei_information.nuclei_count;
        row_WSI{73} = pos_GMM_three_default_cell_count/nuclei_information.nuclei_count;
        row_WSI{74} = pos_GMM_three_moments_cell_count/nuclei_information.nuclei_count;
        row_WSI{75} = pos_Moments_tri_2_cell_count/nuclei_information.nuclei_count;
        row_WSI{76} = pos_GMM_three_default_2_cell_count/nuclei_information.nuclei_count;
        row_WSI{77} = pos_GMM_three_moments_2_cell_count/nuclei_information.nuclei_count;


        row_WSI{78} = pos_Moments_tri_cell_count/nuclei_information.total_tissue_area_in_mm;

        row_WSI{79} = pos_GMM_three_default_cell_count/nuclei_information.total_tissue_area_in_mm;
        row_WSI{80} = pos_GMM_three_moments_cell_count/nuclei_information.total_tissue_area_in_mm;
        row_WSI{81} = pos_Moments_tri_2_cell_count/nuclei_information.total_tissue_area_in_mm;
        row_WSI{82} = pos_GMM_three_default_2_cell_count/nuclei_information.total_tissue_area_in_mm;
        row_WSI{83} = pos_GMM_three_moments_2_cell_count/nuclei_information.total_tissue_area_in_mm;



        mu1_Moments_tri= mean(pos_Moments_tri_measurements(:));
        mu2_Moments_tri = mean(neg_Moments_tri_measurements(:));
        s1_Moments_tri  = std(pos_Moments_tri_measurements(:));
        s2_Moments_tri  = std(neg_Moments_tri_measurements(:));
        in_Moments_tri = calc_overlap_twonormal(s1_Moments_tri,s2_Moments_tri,mu1_Moments_tri,mu2_Moments_tri,xstart_mean_median,xend_mean_median,bin_width_mean_median);
        [mu1_Moments_tri,mu2_Moments_tri, s1_Moments_tri, s2_Moments_tri, in_Moments_tri] = update_nan_values(mu1_Moments_tri,mu2_Moments_tri, s1_Moments_tri, s2_Moments_tri, in_Moments_tri);


        mu1_Moments_tri_2= mean(pos_Moments_tri_2_measurements(:));
        mu2_Moments_tri_2 = mean(neg_Moments_tri_2_measurements(:));
        s1_Moments_tri_2  = std(pos_Moments_tri_2_measurements(:));
        s2_Moments_tri_2  = std(neg_Moments_tri_2_measurements(:));
        in_Moments_tri_2 = calc_overlap_twonormal(s1_Moments_tri_2,s2_Moments_tri_2,mu1_Moments_tri_2,mu2_Moments_tri_2,xstart_mean_median,xend_mean_median,bin_width_mean_median);
        [mu1_Moments_tri_2,mu2_Moments_tri_2, s1_Moments_tri_2, s2_Moments_tri_2, in_Moments_tri_2] = update_nan_values(mu1_Moments_tri_2,mu2_Moments_tri_2, s1_Moments_tri_2, s2_Moments_tri_2, in_Moments_tri_2);

        mu1_GMM_three_default= mean(pos_GMM_three_default_measurements(:));
        mu2_GMM_three_default = mean(neg_GMM_three_default_measurements(:));
        s1_GMM_three_default  = std(pos_GMM_three_default_measurements(:));
        s2_GMM_three_default  = std(neg_GMM_three_default_measurements(:));
        in_GMM_three_default = calc_overlap_twonormal(s1_GMM_three_default,s2_GMM_three_default,mu1_GMM_three_default,mu2_GMM_three_default,xstart_mean_median,xend_mean_median,bin_width_mean_median);
        [mu1_GMM_three_default,mu2_GMM_three_default, s1_GMM_three_default, s2_GMM_three_default, in_GMM_three_default] = update_nan_values(mu1_GMM_three_default,mu2_GMM_three_default, s1_GMM_three_default, s2_GMM_three_default, in_GMM_three_default);

        mu1_GMM_three_moments= mean(pos_GMM_three_moments_measurements(:));
        mu2_GMM_three_moments = mean(neg_GMM_three_moments_measurements(:));
        s1_GMM_three_moments  = std(pos_GMM_three_moments_measurements(:));
        s2_GMM_three_moments  = std(neg_GMM_three_moments_measurements(:));
        in_GMM_three_moments = calc_overlap_twonormal(s1_GMM_three_moments,s2_GMM_three_moments,mu1_GMM_three_moments,mu2_GMM_three_moments,xstart_mean_median,xend_mean_median,bin_width_mean_median);
        [mu1_GMM_three_moments,mu2_GMM_three_moments, s1_GMM_three_moments, s2_GMM_three_moments, in_GMM_three_moments] = update_nan_values(mu1_GMM_three_moments,mu2_GMM_three_moments, s1_GMM_three_moments, s2_GMM_three_moments, in_GMM_three_moments);


        mu1_GMM_three_default_2= mean(pos_GMM_three_default_2_measurements(:));
        mu2_GMM_three_default_2 = mean(neg_GMM_three_default_2_measurements(:));
        s1_GMM_three_default_2  = std(pos_GMM_three_default_2_measurements(:));
        s2_GMM_three_default_2  = std(neg_GMM_three_default_2_measurements(:));
        in_GMM_three_default_2 = calc_overlap_twonormal(s1_GMM_three_default_2,s2_GMM_three_default_2,mu1_GMM_three_default_2,mu2_GMM_three_default_2,xstart_mean_median,xend_mean_median,bin_width_mean_median);
        [mu1_GMM_three_default_2,mu2_GMM_three_default_2, s1_GMM_three_default_2, s2_GMM_three_default_2, in_GMM_three_default_2] = update_nan_values(mu1_GMM_three_default_2,mu2_GMM_three_default_2, s1_GMM_three_default_2, s2_GMM_three_default_2, in_GMM_three_default_2);



        mu1_GMM_three_moments_2= mean(pos_GMM_three_moments_2_measurements(:));
        mu2_GMM_three_moments_2 = mean(neg_GMM_three_moments_2_measurements(:));
        s1_GMM_three_moments_2  = std(pos_GMM_three_moments_2_measurements(:));
        s2_GMM_three_moments_2  = std(neg_GMM_three_moments_2_measurements(:));
        in_GMM_three_moments_2 = calc_overlap_twonormal(s1_GMM_three_moments_2,s2_GMM_three_moments_2,mu1_GMM_three_moments_2,mu2_GMM_three_moments_2,xstart_mean_median,xend_mean_median,bin_width_mean_median);
        [mu1_GMM_three_moments_2,mu2_GMM_three_moments_2, s1_GMM_three_moments_2, s2_GMM_three_moments_2, in_GMM_three_moments_2] = update_nan_values(mu1_GMM_three_moments_2,mu2_GMM_three_moments_2, s1_GMM_three_moments_2, s2_GMM_three_moments_2, in_GMM_three_moments_2);



        row_WSI{84}  =mu1_Moments_tri;
        row_WSI{85}  = mu2_Moments_tri;
        row_WSI{86}  = s1_Moments_tri;
        row_WSI{87}  = s2_Moments_tri;
        row_WSI{88}  = in_Moments_tri;

        row_WSI{89}  =mu1_GMM_three_default;
        row_WSI{90}  = mu2_GMM_three_default;
        row_WSI{91}  = s1_GMM_three_default;
        row_WSI{92}  = s2_GMM_three_default;
        row_WSI{93}  = in_GMM_three_default;

        row_WSI{94}  =mu1_GMM_three_moments;
        row_WSI{95}  = mu2_GMM_three_moments;
        row_WSI{96}  = s1_GMM_three_moments;
        row_WSI{97}  = s2_GMM_three_moments;
        row_WSI{98}  = in_GMM_three_moments;

        row_WSI{99}  =mu1_Moments_tri_2;
        row_WSI{100}  = mu2_Moments_tri_2;
        row_WSI{101}  = s1_Moments_tri_2;
        row_WSI{102}  = s2_Moments_tri_2;
        row_WSI{103}  = in_Moments_tri_2;


        row_WSI{104}  =mu1_GMM_three_default_2;
        row_WSI{105}  = mu2_GMM_three_default_2;
        row_WSI{106}  = s1_GMM_three_default_2;
        row_WSI{107}  = s2_GMM_three_default_2;
        row_WSI{108}  = in_GMM_three_default_2;

        row_WSI{109}  =mu1_GMM_three_moments_2;
        row_WSI{110}  = mu2_GMM_three_moments_2;
        row_WSI{111}  = s1_GMM_three_moments_2;
        row_WSI{112}  = s2_GMM_three_moments_2;
        row_WSI{113}  = in_GMM_three_moments_2;

        row_WSI{114} = parsed_metric_improved_all_GMM.parsed_metric_all_GMM_3_info.default_GMM_mean.AIC;
        row_WSI{115} = parsed_metric_improved_all_GMM.parsed_metric_all_GMM_3_info.GMM_mean.AIC;

        row_WSI{116} = parsed_metric_improved_all_GMM.parsed_metric_non_zero_GMM_3_info.default_GMM_mean.AIC;
        row_WSI{117} = parsed_metric_improved_all_GMM.parsed_metric_non_zero_GMM_3_info.GMM_mean.AIC;

        close all;
    end

end