%Function to parse top cell pixel  histogram data and return row vector for table.
%INPUT
% slideID: slide ID
% kit_name: name of kit
% channel_name: channel name
% parsed_metric_original_all: histogram of original data
% parsed_metric_improved_all: histogram of improved data
% metric_type: mean/media/entropy of pixels


%OUTPUT
% row_WSI as defined in WSI_names vector

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function   row_WSI = parse_cell_top_histogram_data(slideID, kit_name, channel_name,percent,parsed_metric_original_all_non_GMM,parsed_metric_improved_all_non_GMM,parsed_metric_original_all,parsed_metric_improved_all,metric_type)

    %
    %     WSI_names=["Slide_ID","kit_name", "channel_name",...
    %             "Top_percentage", "Metric_type",...
    %             "WSI_Cell_Otsu","WSI_Cell_Moments",    ...
    %             "WSI_Cell_N_peaks",...
    %             "WSI_Cell_N_peaks_less_eq_Otsu","WSI_Cell_N_peaks_less_eq_Moments",...
    %             "WSI_Cell_Hist_PDF_Intersection_Otsu","WSI_Cell_Hist_PDF_Intersection_Moments",    ...
    %             "WSI_Cell_Percentage_signal_less_eq_Otsu","WSI_Cell_Percentage_signal_less_eq_Moments", ...
    %             "WSI_Cell_mu_1_Moments","WSI_Cell_mu_2_Moments","WSI_Cell_s1_Moments","WSI_Cell_s2_Moments", "WSI_Cell_Intersection_Moments",...
    %             "WSI_Cell_mu_1_Otsu","WSI_Cell_mu_2_Otsu","WSI_Cell_s1_Otsu","WSI_Cell_s2_Otsu", "WSI_Cell_Intersection_Otsu",...
    %             "WSI_Cell_mu_1_GMM","WSI_Cell_mu_2_GMM","WSI_Cell_s1_GMM","WSI_Cell_s2_GMM", "WSI_Cell_Intersection_GMM",...
    %             "WSI_Cell_proportion_1_GMM","WSI_Cell_proportion_2_GMM","WSI_Cell_converged_GMM","WSI_Cell_AIC_GMM","WSI_Cell_BIC_GMM","WSI_Cell_crossing_GMM","WSI_Cell_crossing_flag_GMM"...
    %             "WSI_Cell_mu_1_GMM_moments","WSI_Cell_mu_2_GMM_moments","WSI_Cell_s1_GMM_moments","WSI_Cell_s2_GMM_moments", "WSI_Cell_Intersection_GMM_moments",...
    %             "WSI_Cell_proportion_1_GMM_moments","WSI_Cell_proportion_2_GMM_moments","WSI_Cell_converged_GMM_moments","WSI_Cell_AIC_GMM_moments","WSI_Cell_BIC_GMM_moments","WSI_Cell_crossing_GMM_moments","WSI_Cell_crossing_flag_GMM_moments"...
    %             "Improved_WSI_Cell_Otsu","Improved_WSI_Cell_Moments",    ...
    %             "Improved_WSI_Cell_N_peaks",...
    %             "Improved_WSI_Cell_N_peaks_less_eq_Otsu","Improved_WSI_Cell_N_peaks_less_eq_Moments",...
    %             "Improved_WSI_Cell_Hist_PDF_Intersection_Otsu","Improved_WSI_Cell_Hist_PDF_Intersection_Moments",    ...
    %             "Improved_WSI_Cell_Percentage_signal_less_eq_Otsu","Improved_WSI_Cell_Percentage_signal_less_eq_Moments", ...
    %             "Improved_WSI_Cell_mu_1_Moments","Improved_WSI_Cell_mu_2_Moments","Improved_WSI_Cell_s1_Moments","Improved_WSI_Cell_s2_Moments", "Improved_WSI_Cell_Intersection_Moments",...
    %             "Improved_WSI_Cell_mu_1_Otsu","Improved_WSI_Cell_mu_2_Otsu","Improved_WSI_Cell_s1_Otsu","Improved_WSI_Cell_s2_Otsu", "Improved_WSI_Cell_Intersection_Otsu",...
    %             "Improved_WSI_Cell_mu_1_GMM","Improved_WSI_Cell_mu_2_GMM","Improved_WSI_Cell_s1_GMM","Improved_WSI_Cell_s2_GMM", "Improved_WSI_Cell_Intersection_GMM",...
    %             "Improved_WSI_Cell_proportion_1_GMM","Improved_WSI_Cell_proportion_2_GMM","Improved_WSI_Cell_converged_GMM","Improved_WSI_Cell_AIC_GMM","Improved_WSI_Cell_BIC_GMM","Improved_WSI_Cell_crossing_GMM","Improved_WSI_Cell_crossing_flag_GMM",...
    %             "Improved_WSI_Cell_mu_1_GMM_moments","Improved_WSI_Cell_mu_2_GMM_moments","Improved_WSI_Cell_s1_GMM_moments","Improved_WSI_Cell_s2_GMM_moments", "Improved_WSI_Cell_Intersection_GMM_moments",...
    %             "Improved_WSI_Cell_proportion_1_GMM_moments","Improved_WSI_Cell_proportion_2_GMM_moments","Improved_WSI_Cell_converged_GMM_moments","Improved_WSI_Cell_AIC_GMM_moments","Improved_WSI_Cell_BIC_GMM_moments",...
    %             "Improved_WSI_Cell_crossing_GMM_moments","Improved_WSI_Cell_crossing_flag_GMM_moments",...
    %             ];
    %
    %


    row_WSI{1} = slideID;
    row_WSI{2} = kit_name;
    row_WSI{3} = channel_name;
    row_WSI{4}= 100*percent;
    row_WSI{5} = metric_type;

    switch metric_type
        case 'mean'


            xstart_mean_median = 0;
            xend_mean_median = 255;
            bin_width_mean_median = 1;


            %Original
            row_WSI{6} = parsed_metric_original_all_non_GMM.mean_cell_otsu_thres;
            row_WSI{7} = parsed_metric_original_all_non_GMM.mean_cell_moments_thres;


            [pk_y_original,lk_x_original] = findpeaks(parsed_metric_original_all_non_GMM.mean_cell_hist,parsed_metric_original_all_non_GMM.mean_median_x);
            row_WSI{8}=length(lk_x_original);
            row_WSI{9}=sum(lk_x_original<=parsed_metric_original_all_non_GMM.mean_cell_otsu_thres);
            row_WSI{10}=sum(lk_x_original<=parsed_metric_original_all_non_GMM.mean_cell_moments_thres);


            min_vec = min(parsed_metric_original_all_non_GMM.mean_cell_measurements_otsu_positive_pdf,parsed_metric_original_all_non_GMM.mean_cell_measurements_otsu_negative_pdf);
            row_WSI{11} = sum(min_vec(:))*bin_width_mean_median;

            min_vec = min(parsed_metric_original_all_non_GMM.mean_cell_measurements_moments_positive_pdf,parsed_metric_original_all_non_GMM.mean_cell_measurements_moments_negative_pdf);
            row_WSI{12} = sum(min_vec(:))*bin_width_mean_median;
            row_WSI{13} = 100*(parsed_metric_original_all_non_GMM.mean_cell_measurements_otsu_negative_count)/parsed_metric_original_all_non_GMM.count;
            row_WSI{14} = 100*(parsed_metric_original_all_non_GMM.mean_cell_measurements_moments_negative_count)/parsed_metric_original_all_non_GMM.count;


            mu1 = parsed_metric_original_all_non_GMM.mean_cell_measurements_moments_positive_mean;
            mu2 = parsed_metric_original_all_non_GMM.mean_cell_measurements_moments_negative_mean;
            s1 = parsed_metric_original_all_non_GMM.mean_cell_measurements_moments_positive_std;
            s2 = parsed_metric_original_all_non_GMM.mean_cell_measurements_moments_negative_std;

            row_WSI{15}  =mu1;
            row_WSI{16}  = mu2;
            row_WSI{17}  = s1;
            row_WSI{18}  = s2;
            row_WSI{19}  = calc_overlap_twonormal(s1,s2,mu1,mu2,xstart_mean_median,xend_mean_median,bin_width_mean_median);

            mu1 = parsed_metric_original_all_non_GMM.mean_cell_measurements_otsu_positive_mean;
            mu2 = parsed_metric_original_all_non_GMM.mean_cell_measurements_otsu_negative_mean;
            s1 = parsed_metric_original_all_non_GMM.mean_cell_measurements_otsu_positive_std;
            s2 = parsed_metric_original_all_non_GMM.mean_cell_measurements_otsu_negative_std;

            row_WSI{20}  =mu1;
            row_WSI{21}  = mu2;
            row_WSI{22}  = s1;
            row_WSI{23}  = s2;
            row_WSI{24}  = calc_overlap_twonormal(s1,s2,mu1,mu2,xstart_mean_median,xend_mean_median,bin_width_mean_median);

            close all;

            s1 = parsed_metric_original_all.default_GMM_mean.Sigma(2);
            s2 = parsed_metric_original_all.default_GMM_mean.Sigma(1);
            mu1 = parsed_metric_original_all.default_GMM_mean.mu(2);
            mu2 = parsed_metric_original_all.default_GMM_mean.mu(1);

            row_WSI{25}  =mu1;
            row_WSI{26}  = mu2;
            row_WSI{27}  = s1;
            row_WSI{28}  = s2;
            %  intersection
            row_WSI{29}=  calc_overlap_twonormal(s1,s2,mu1,mu2,xstart_mean_median,xend_mean_median,bin_width_mean_median);

            %             row_WSI{29}=parsed_metric_original_all.default_GMM_mean.intersection;
            row_WSI{30}=parsed_metric_original_all.default_GMM_mean.ComponentProportion(2);
            row_WSI{31}=parsed_metric_original_all.default_GMM_mean.ComponentProportion(1);
            row_WSI{32}=parsed_metric_original_all.default_GMM_mean.Converged;
            row_WSI{33}=parsed_metric_original_all.default_GMM_mean.AIC;
            row_WSI{34}=parsed_metric_original_all.default_GMM_mean.BIC;

            %crossing

            y_negative_mean = normpdf(parsed_metric_original_all.mean_median_x,mu2,s2);
            y_positive_mean = normpdf(parsed_metric_original_all.mean_median_x,mu1,s1);
            t_mean_cell_GMM_positive_index = y_positive_mean>y_negative_mean;

            row_WSI{35} =parsed_metric_original_all.mean_median_x(end);
            row_WSI{36}=0;
            x_index_pos = find(t_mean_cell_GMM_positive_index==1,1);
            if(~isempty(x_index_pos))
                row_WSI{35}=parsed_metric_original_all.mean_median_x(x_index_pos);
                row_WSI{36}=1;
            end

            
            row_WSI{30} = sum(parsed_metric_original_all.mean_cell_hist(row_WSI{35}+1:end))/parsed_metric_original_all.count;
            row_WSI{31}= 1-row_WSI{30};

                       %             row_WSI{35}=parsed_metric_original_all.default_GMM_mean.crossing;
            %             row_WSI{36}=parsed_metric_original_all.default_GMM_mean.crossing_flag;

            s1 = parsed_metric_original_all.GMM_mean.Sigma(2);
            s2 = parsed_metric_original_all.GMM_mean.Sigma(1);
            mu1 = parsed_metric_original_all.GMM_mean.mu(2);
            mu2 = parsed_metric_original_all.GMM_mean.mu(1);

            row_WSI{37}  =mu1;
            row_WSI{38}  = mu2;
            row_WSI{39}  = s1;
            row_WSI{40}  = s2;
            %             row_WSI{41}  =parsed_metric_original_all.GMM_mean.intersection;
            %  intersection
            row_WSI{41}=  calc_overlap_twonormal(s1,s2,mu1,mu2,xstart_mean_median,xend_mean_median,bin_width_mean_median);

            row_WSI{42}=parsed_metric_original_all.GMM_mean.ComponentProportion(2);
            row_WSI{43}=parsed_metric_original_all.GMM_mean.ComponentProportion(1);
            row_WSI{44}=parsed_metric_original_all.GMM_mean.Converged;
            row_WSI{45}=parsed_metric_original_all.GMM_mean.AIC;
            row_WSI{46}=parsed_metric_original_all.GMM_mean.BIC;
            %             row_WSI{47}=parsed_metric_original_all.GMM_mean.crossing;
            %             row_WSI{48}=parsed_metric_original_all.GMM_mean.crossing_flag;

            %crossing

            y_negative_mean = normpdf(parsed_metric_original_all.mean_median_x,mu2,s2);
            y_positive_mean = normpdf(parsed_metric_original_all.mean_median_x,mu1,s1);
            t_mean_cell_GMM_positive_index = y_positive_mean>y_negative_mean;

            row_WSI{47} =parsed_metric_original_all.mean_median_x(end);
            row_WSI{48}=0;
            x_index_pos = find(t_mean_cell_GMM_positive_index==1,1);
            if(~isempty(x_index_pos))
                row_WSI{47}=parsed_metric_original_all.mean_median_x(x_index_pos);
                row_WSI{48}=1;
            end           
            
            row_WSI{42} = sum(parsed_metric_original_all.mean_cell_hist(row_WSI{47}+1:end))/parsed_metric_original_all.count;
            row_WSI{43}= 1-row_WSI{42};
            
                        %Improved

            row_WSI{49} = parsed_metric_improved_all_non_GMM.mean_cell_otsu_thres;
            row_WSI{50} = parsed_metric_improved_all_non_GMM.mean_cell_moments_thres;

            [pk_y_improved,lk_x_improved] = findpeaks(parsed_metric_improved_all_non_GMM.mean_cell_hist,parsed_metric_improved_all_non_GMM.mean_median_x);
            row_WSI{51}=length(lk_x_improved);
            row_WSI{52}=sum(lk_x_improved<=parsed_metric_improved_all_non_GMM.mean_cell_otsu_thres);
            row_WSI{53}=sum(lk_x_improved<=parsed_metric_improved_all_non_GMM.mean_cell_moments_thres);

            min_vec = min(parsed_metric_improved_all_non_GMM.mean_cell_measurements_otsu_positive_pdf,parsed_metric_improved_all_non_GMM.mean_cell_measurements_otsu_negative_pdf);
            row_WSI{54} = sum(min_vec(:))*bin_width_mean_median;

            min_vec = min(parsed_metric_improved_all_non_GMM.mean_cell_measurements_moments_positive_pdf,parsed_metric_improved_all_non_GMM.mean_cell_measurements_moments_negative_pdf);
            row_WSI{55} = sum(min_vec(:))*bin_width_mean_median;
            row_WSI{56} = 100*(parsed_metric_improved_all_non_GMM.mean_cell_measurements_otsu_negative_count)/parsed_metric_improved_all_non_GMM.count;
            row_WSI{57} = 100*(parsed_metric_improved_all_non_GMM.mean_cell_measurements_moments_negative_count)/parsed_metric_improved_all_non_GMM.count;


            mu1 = parsed_metric_improved_all_non_GMM.mean_cell_measurements_moments_positive_mean;
            mu2 = parsed_metric_improved_all_non_GMM.mean_cell_measurements_moments_negative_mean;
            s1 = parsed_metric_improved_all_non_GMM.mean_cell_measurements_moments_positive_std;
            s2 = parsed_metric_improved_all_non_GMM.mean_cell_measurements_moments_negative_std;

            row_WSI{58}  =mu1;
            row_WSI{59}  = mu2;
            row_WSI{60}  = s1;
            row_WSI{61}  = s2;
            row_WSI{62}  = calc_overlap_twonormal(s1,s2,mu1,mu2,xstart_mean_median,xend_mean_median,bin_width_mean_median);

            mu1 = parsed_metric_improved_all_non_GMM.mean_cell_measurements_otsu_positive_mean;
            mu2 = parsed_metric_improved_all_non_GMM.mean_cell_measurements_otsu_negative_mean;
            s1 = parsed_metric_improved_all_non_GMM.mean_cell_measurements_otsu_positive_std;
            s2 = parsed_metric_improved_all_non_GMM.mean_cell_measurements_otsu_negative_std;

            row_WSI{63}  =mu1;
            row_WSI{64}  = mu2;
            row_WSI{65}  = s1;
            row_WSI{66}  = s2;
            row_WSI{67}  = calc_overlap_twonormal(s1,s2,mu1,mu2,xstart_mean_median,xend_mean_median,bin_width_mean_median);

            s1 = parsed_metric_improved_all.default_GMM_mean.Sigma(2);
            s2 = parsed_metric_improved_all.default_GMM_mean.Sigma(1);
            mu1 = parsed_metric_improved_all.default_GMM_mean.mu(2);
            mu2 = parsed_metric_improved_all.default_GMM_mean.mu(1);

            row_WSI{68}  =mu1;
            row_WSI{69}  = mu2;
            row_WSI{70}  = s1;
            row_WSI{71}  = s2;
            %             row_WSI{72}  = parsed_metric_improved_all.default_GMM_mean.intersection;
            %  intersection
            row_WSI{72}=  calc_overlap_twonormal(s1,s2,mu1,mu2,xstart_mean_median,xend_mean_median,bin_width_mean_median);

            row_WSI{73}=parsed_metric_improved_all.default_GMM_mean.ComponentProportion(2);
            row_WSI{74}=parsed_metric_improved_all.default_GMM_mean.ComponentProportion(1);
            row_WSI{75}=parsed_metric_improved_all.default_GMM_mean.Converged;
            row_WSI{76}=parsed_metric_improved_all.default_GMM_mean.AIC;
            row_WSI{77}=parsed_metric_improved_all.default_GMM_mean.BIC;


            %crossing

            y_negative_mean = normpdf(parsed_metric_improved_all.mean_median_x,mu2,s2);
            y_positive_mean = normpdf(parsed_metric_improved_all.mean_median_x,mu1,s1);
            t_mean_cell_GMM_positive_index = y_positive_mean>y_negative_mean;

            row_WSI{78} =parsed_metric_improved_all.mean_median_x(end);
            row_WSI{79}=0;
            x_index_pos = find(t_mean_cell_GMM_positive_index==1,1);
            if(~isempty(x_index_pos))
                row_WSI{78}=parsed_metric_improved_all.mean_median_x(x_index_pos);
                row_WSI{79}=1;
            end

            row_WSI{73} = sum(parsed_metric_improved_all.mean_cell_hist(row_WSI{78}+1:end))/parsed_metric_improved_all.count;
            row_WSI{74}= 1-row_WSI{73};
            
            %             row_WSI{78}=parsed_metric_improved_all.default_GMM_mean.crossing;
            %             row_WSI{79}=parsed_metric_improved_all.default_GMM_mean.crossing_flag;

            s1 = parsed_metric_improved_all.GMM_mean.Sigma(2);
            s2 = parsed_metric_improved_all.GMM_mean.Sigma(1);
            mu1 = parsed_metric_improved_all.GMM_mean.mu(2);
            mu2 = parsed_metric_improved_all.GMM_mean.mu(1);

            row_WSI{80}  =mu1;
            row_WSI{81}  = mu2;
            row_WSI{82}  = s1;
            row_WSI{83}  = s2;
            %             row_WSI{84}  = parsed_metric_improved_all.GMM_mean.intersection;
            %  intersection
            row_WSI{84}=  calc_overlap_twonormal(s1,s2,mu1,mu2,xstart_mean_median,xend_mean_median,bin_width_mean_median);

            row_WSI{85}=parsed_metric_improved_all.GMM_mean.ComponentProportion(2);
            row_WSI{86}=parsed_metric_improved_all.GMM_mean.ComponentProportion(1);
            row_WSI{87}=parsed_metric_improved_all.GMM_mean.Converged;
            row_WSI{88}=parsed_metric_improved_all.GMM_mean.AIC;
            row_WSI{89}=parsed_metric_improved_all.GMM_mean.BIC;

            %crossing

            y_negative_mean = normpdf(parsed_metric_improved_all.mean_median_x,mu2,s2);
            y_positive_mean = normpdf(parsed_metric_improved_all.mean_median_x,mu1,s1);
            t_mean_cell_GMM_positive_index = y_positive_mean>y_negative_mean;

            row_WSI{90} =parsed_metric_improved_all.mean_median_x(end);
            row_WSI{91}=0;
            x_index_pos = find(t_mean_cell_GMM_positive_index==1,1);
            if(~isempty(x_index_pos))
                row_WSI{90}=parsed_metric_improved_all.mean_median_x(x_index_pos);
                row_WSI{91}=1;
            end

            row_WSI{85} = sum(parsed_metric_improved_all.mean_cell_hist(row_WSI{90}+1:end))/parsed_metric_improved_all.count;
            row_WSI{86}= 1-row_WSI{85};

            %             row_WSI{90}= parsed_metric_improved_all.GMM_mean.crossing;
            %             row_WSI{91}= parsed_metric_improved_all.GMM_mean.crossing_flag;

            close all;


        case 'median'
            xstart_mean_median = 0;
            xend_mean_median = 255;
            bin_width_mean_median = 1;

            %Original
            row_WSI{6} = parsed_metric_original_all_non_GMM.median_cell_otsu_thres;
            row_WSI{7} = parsed_metric_original_all_non_GMM.median_cell_moments_thres;


            [pk_y_original,lk_x_original] = findpeaks(parsed_metric_original_all_non_GMM.median_cell_hist,parsed_metric_original_all_non_GMM.mean_median_x);
            row_WSI{8}=length(lk_x_original);
            row_WSI{9}=sum(lk_x_original<=parsed_metric_original_all_non_GMM.median_cell_otsu_thres);
            row_WSI{10}=sum(lk_x_original<=parsed_metric_original_all_non_GMM.median_cell_moments_thres);


            min_vec = min(parsed_metric_original_all_non_GMM.median_cell_measurements_otsu_positive_pdf,parsed_metric_original_all_non_GMM.median_cell_measurements_otsu_negative_pdf);
            row_WSI{11} = sum(min_vec(:))*bin_width_mean_median;

            min_vec = min(parsed_metric_original_all_non_GMM.median_cell_measurements_moments_positive_pdf,parsed_metric_original_all_non_GMM.median_cell_measurements_moments_negative_pdf);
            row_WSI{12} = sum(min_vec(:))*bin_width_mean_median;
            row_WSI{13} = 100*(parsed_metric_original_all_non_GMM.median_cell_measurements_otsu_negative_count)/parsed_metric_original_all_non_GMM.count;
            row_WSI{14} = 100*(parsed_metric_original_all_non_GMM.median_cell_measurements_moments_negative_count)/parsed_metric_original_all_non_GMM.count;


            mu1 = parsed_metric_original_all_non_GMM.median_cell_measurements_moments_positive_mean;
            mu2 = parsed_metric_original_all_non_GMM.median_cell_measurements_moments_negative_mean;
            s1 = parsed_metric_original_all_non_GMM.median_cell_measurements_moments_positive_std;
            s2 = parsed_metric_original_all_non_GMM.median_cell_measurements_moments_negative_std;

            row_WSI{15}  =mu1;
            row_WSI{16}  = mu2;
            row_WSI{17}  = s1;
            row_WSI{18}  = s2;
            row_WSI{19}  = calc_overlap_twonormal(s1,s2,mu1,mu2,xstart_mean_median,xend_mean_median,bin_width_mean_median);

            mu1 = parsed_metric_original_all_non_GMM.median_cell_measurements_otsu_positive_mean;
            mu2 = parsed_metric_original_all_non_GMM.median_cell_measurements_otsu_negative_mean;
            s1 = parsed_metric_original_all_non_GMM.median_cell_measurements_otsu_positive_std;
            s2 = parsed_metric_original_all_non_GMM.median_cell_measurements_otsu_negative_std;

            row_WSI{20}  =mu1;
            row_WSI{21}  = mu2;
            row_WSI{22}  = s1;
            row_WSI{23}  = s2;
            row_WSI{24}  = calc_overlap_twonormal(s1,s2,mu1,mu2,xstart_mean_median,xend_mean_median,bin_width_mean_median);

            close all;

            s1 = parsed_metric_original_all.default_GMM_median.Sigma(2);
            s2 = parsed_metric_original_all.default_GMM_median.Sigma(1);
            mu1 = parsed_metric_original_all.default_GMM_median.mu(2);
            mu2 = parsed_metric_original_all.default_GMM_median.mu(1);

            row_WSI{25}  =mu1;
            row_WSI{26}  = mu2;
            row_WSI{27}  = s1;
            row_WSI{28}  = s2;
            %  intersection
            row_WSI{29}=  calc_overlap_twonormal(s1,s2,mu1,mu2,xstart_mean_median,xend_mean_median,bin_width_mean_median);

            %             row_WSI{29}=parsed_metric_original_all.default_GMM_median.intersection;
            row_WSI{30}=parsed_metric_original_all.default_GMM_median.ComponentProportion(2);
            row_WSI{31}=parsed_metric_original_all.default_GMM_median.ComponentProportion(1);
            row_WSI{32}=parsed_metric_original_all.default_GMM_median.Converged;
            row_WSI{33}=parsed_metric_original_all.default_GMM_median.AIC;
            row_WSI{34}=parsed_metric_original_all.default_GMM_median.BIC;

            %crossing

            y_negative_median = normpdf(parsed_metric_original_all.mean_median_x,mu2,s2);
            y_positive_median = normpdf(parsed_metric_original_all.mean_median_x,mu1,s1);
            t_median_cell_GMM_positive_index = y_positive_median>y_negative_median;

            row_WSI{35} =parsed_metric_original_all.mean_median_x(end);
            row_WSI{36}=0;
            x_index_pos = find(t_median_cell_GMM_positive_index==1,1);
            if(~isempty(x_index_pos))
                row_WSI{35}=parsed_metric_original_all.mean_median_x(x_index_pos);
                row_WSI{36}=1;
            end

            
            row_WSI{30} = sum(parsed_metric_original_all.median_cell_hist(row_WSI{35}+1:end))/parsed_metric_original_all.count;
            row_WSI{31}= 1-row_WSI{30};

                       %             row_WSI{35}=parsed_metric_original_all.default_GMM_median.crossing;
            %             row_WSI{36}=parsed_metric_original_all.default_GMM_median.crossing_flag;

            s1 = parsed_metric_original_all.GMM_median.Sigma(2);
            s2 = parsed_metric_original_all.GMM_median.Sigma(1);
            mu1 = parsed_metric_original_all.GMM_median.mu(2);
            mu2 = parsed_metric_original_all.GMM_median.mu(1);

            row_WSI{37}  =mu1;
            row_WSI{38}  = mu2;
            row_WSI{39}  = s1;
            row_WSI{40}  = s2;
            %             row_WSI{41}  =parsed_metric_original_all.GMM_median.intersection;
            %  intersection
            row_WSI{41}=  calc_overlap_twonormal(s1,s2,mu1,mu2,xstart_mean_median,xend_mean_median,bin_width_mean_median);

            row_WSI{42}=parsed_metric_original_all.GMM_median.ComponentProportion(2);
            row_WSI{43}=parsed_metric_original_all.GMM_median.ComponentProportion(1);
            row_WSI{44}=parsed_metric_original_all.GMM_median.Converged;
            row_WSI{45}=parsed_metric_original_all.GMM_median.AIC;
            row_WSI{46}=parsed_metric_original_all.GMM_median.BIC;
            %             row_WSI{47}=parsed_metric_original_all.GMM_median.crossing;
            %             row_WSI{48}=parsed_metric_original_all.GMM_median.crossing_flag;

            %crossing

            y_negative_median = normpdf(parsed_metric_original_all.mean_median_x,mu2,s2);
            y_positive_median = normpdf(parsed_metric_original_all.mean_median_x,mu1,s1);
            t_median_cell_GMM_positive_index = y_positive_median>y_negative_median;

            row_WSI{47} =parsed_metric_original_all.mean_median_x(end);
            row_WSI{48}=0;
            x_index_pos = find(t_median_cell_GMM_positive_index==1,1);
            if(~isempty(x_index_pos))
                row_WSI{47}=parsed_metric_original_all.mean_median_x(x_index_pos);
                row_WSI{48}=1;
            end           
            
            row_WSI{42} = sum(parsed_metric_original_all.median_cell_hist(row_WSI{47}+1:end))/parsed_metric_original_all.count;
            row_WSI{43}= 1-row_WSI{42};
            
                        %Improved

            row_WSI{49} = parsed_metric_improved_all_non_GMM.median_cell_otsu_thres;
            row_WSI{50} = parsed_metric_improved_all_non_GMM.median_cell_moments_thres;

            [pk_y_improved,lk_x_improved] = findpeaks(parsed_metric_improved_all_non_GMM.median_cell_hist,parsed_metric_improved_all_non_GMM.mean_median_x);
            row_WSI{51}=length(lk_x_improved);
            row_WSI{52}=sum(lk_x_improved<=parsed_metric_improved_all_non_GMM.median_cell_otsu_thres);
            row_WSI{53}=sum(lk_x_improved<=parsed_metric_improved_all_non_GMM.median_cell_moments_thres);

            min_vec = min(parsed_metric_improved_all_non_GMM.median_cell_measurements_otsu_positive_pdf,parsed_metric_improved_all_non_GMM.median_cell_measurements_otsu_negative_pdf);
            row_WSI{54} = sum(min_vec(:))*bin_width_mean_median;

            min_vec = min(parsed_metric_improved_all_non_GMM.median_cell_measurements_moments_positive_pdf,parsed_metric_improved_all_non_GMM.median_cell_measurements_moments_negative_pdf);
            row_WSI{55} = sum(min_vec(:))*bin_width_mean_median;
            row_WSI{56} = 100*(parsed_metric_improved_all_non_GMM.median_cell_measurements_otsu_negative_count)/parsed_metric_improved_all_non_GMM.count;
            row_WSI{57} = 100*(parsed_metric_improved_all_non_GMM.median_cell_measurements_moments_negative_count)/parsed_metric_improved_all_non_GMM.count;


            mu1 = parsed_metric_improved_all_non_GMM.median_cell_measurements_moments_positive_mean;
            mu2 = parsed_metric_improved_all_non_GMM.median_cell_measurements_moments_negative_mean;
            s1 = parsed_metric_improved_all_non_GMM.median_cell_measurements_moments_positive_std;
            s2 = parsed_metric_improved_all_non_GMM.median_cell_measurements_moments_negative_std;

            row_WSI{58}  =mu1;
            row_WSI{59}  = mu2;
            row_WSI{60}  = s1;
            row_WSI{61}  = s2;
            row_WSI{62}  = calc_overlap_twonormal(s1,s2,mu1,mu2,xstart_mean_median,xend_mean_median,bin_width_mean_median);

            mu1 = parsed_metric_improved_all_non_GMM.median_cell_measurements_otsu_positive_mean;
            mu2 = parsed_metric_improved_all_non_GMM.median_cell_measurements_otsu_negative_mean;
            s1 = parsed_metric_improved_all_non_GMM.median_cell_measurements_otsu_positive_std;
            s2 = parsed_metric_improved_all_non_GMM.median_cell_measurements_otsu_negative_std;

            row_WSI{63}  =mu1;
            row_WSI{64}  = mu2;
            row_WSI{65}  = s1;
            row_WSI{66}  = s2;
            row_WSI{67}  = calc_overlap_twonormal(s1,s2,mu1,mu2,xstart_mean_median,xend_mean_median,bin_width_mean_median);

            s1 = parsed_metric_improved_all.default_GMM_median.Sigma(2);
            s2 = parsed_metric_improved_all.default_GMM_median.Sigma(1);
            mu1 = parsed_metric_improved_all.default_GMM_median.mu(2);
            mu2 = parsed_metric_improved_all.default_GMM_median.mu(1);

            row_WSI{68}  =mu1;
            row_WSI{69}  = mu2;
            row_WSI{70}  = s1;
            row_WSI{71}  = s2;
            %             row_WSI{72}  = parsed_metric_improved_all.default_GMM_median.intersection;
            %  intersection
            row_WSI{72}=  calc_overlap_twonormal(s1,s2,mu1,mu2,xstart_mean_median,xend_mean_median,bin_width_mean_median);

            row_WSI{73}=parsed_metric_improved_all.default_GMM_median.ComponentProportion(2);
            row_WSI{74}=parsed_metric_improved_all.default_GMM_median.ComponentProportion(1);
            row_WSI{75}=parsed_metric_improved_all.default_GMM_median.Converged;
            row_WSI{76}=parsed_metric_improved_all.default_GMM_median.AIC;
            row_WSI{77}=parsed_metric_improved_all.default_GMM_median.BIC;


            %crossing

            y_negative_median = normpdf(parsed_metric_improved_all.mean_median_x,mu2,s2);
            y_positive_median = normpdf(parsed_metric_improved_all.mean_median_x,mu1,s1);
            t_median_cell_GMM_positive_index = y_positive_median>y_negative_median;

            row_WSI{78} =parsed_metric_improved_all.mean_median_x(end);
            row_WSI{79}=0;
            x_index_pos = find(t_median_cell_GMM_positive_index==1,1);
            if(~isempty(x_index_pos))
                row_WSI{78}=parsed_metric_improved_all.mean_median_x(x_index_pos);
                row_WSI{79}=1;
            end

            row_WSI{73} = sum(parsed_metric_improved_all.median_cell_hist(row_WSI{78}+1:end))/parsed_metric_improved_all.count;
            row_WSI{74}= 1-row_WSI{73};
            
            %             row_WSI{78}=parsed_metric_improved_all.default_GMM_median.crossing;
            %             row_WSI{79}=parsed_metric_improved_all.default_GMM_median.crossing_flag;

            s1 = parsed_metric_improved_all.GMM_median.Sigma(2);
            s2 = parsed_metric_improved_all.GMM_median.Sigma(1);
            mu1 = parsed_metric_improved_all.GMM_median.mu(2);
            mu2 = parsed_metric_improved_all.GMM_median.mu(1);

            row_WSI{80}  =mu1;
            row_WSI{81}  = mu2;
            row_WSI{82}  = s1;
            row_WSI{83}  = s2;
            %             row_WSI{84}  = parsed_metric_improved_all.GMM_median.intersection;
            %  intersection
            row_WSI{84}=  calc_overlap_twonormal(s1,s2,mu1,mu2,xstart_mean_median,xend_mean_median,bin_width_mean_median);

            row_WSI{85}=parsed_metric_improved_all.GMM_median.ComponentProportion(2);
            row_WSI{86}=parsed_metric_improved_all.GMM_median.ComponentProportion(1);
            row_WSI{87}=parsed_metric_improved_all.GMM_median.Converged;
            row_WSI{88}=parsed_metric_improved_all.GMM_median.AIC;
            row_WSI{89}=parsed_metric_improved_all.GMM_median.BIC;

            %crossing

            y_negative_median = normpdf(parsed_metric_improved_all.mean_median_x,mu2,s2);
            y_positive_median = normpdf(parsed_metric_improved_all.mean_median_x,mu1,s1);
            t_median_cell_GMM_positive_index = y_positive_median>y_negative_median;

            row_WSI{90} =parsed_metric_improved_all.mean_median_x(end);
            row_WSI{91}=0;
            x_index_pos = find(t_median_cell_GMM_positive_index==1,1);
            if(~isempty(x_index_pos))
                row_WSI{90}=parsed_metric_improved_all.mean_median_x(x_index_pos);
                row_WSI{91}=1;
            end

            row_WSI{85} = sum(parsed_metric_improved_all.median_cell_hist(row_WSI{90}+1:end))/parsed_metric_improved_all.count;
            row_WSI{86}= 1-row_WSI{85};

            %             row_WSI{90}= parsed_metric_improved_all.GMM_median.crossing;
            %             row_WSI{91}= parsed_metric_improved_all.GMM_median.crossing_flag;

            close all;



        case 'entropy'
            xstart_entropy = 0;
            xend_entropy = 8;
            bin_width_entropy = 8/255;

            %Original
            row_WSI{6} = parsed_metric_original_all_non_GMM.entropy_cell_otsu_thres;
            row_WSI{7} = parsed_metric_original_all_non_GMM.entropy_cell_moments_thres;


            [pk_y_original,lk_x_original] = findpeaks(parsed_metric_original_all_non_GMM.entropy_cell_hist,parsed_metric_original_all_non_GMM.entropy_x);
            row_WSI{8}=length(lk_x_original);
            row_WSI{9}=sum(lk_x_original<=parsed_metric_original_all_non_GMM.entropy_cell_otsu_thres);
            row_WSI{10}=sum(lk_x_original<=parsed_metric_original_all_non_GMM.entropy_cell_moments_thres);


            min_vec = min(parsed_metric_original_all_non_GMM.entropy_cell_measurements_otsu_positive_pdf,parsed_metric_original_all_non_GMM.entropy_cell_measurements_otsu_negative_pdf);
            row_WSI{11} = sum(min_vec(:))*bin_width_entropy;

            min_vec = min(parsed_metric_original_all_non_GMM.entropy_cell_measurements_moments_positive_pdf,parsed_metric_original_all_non_GMM.entropy_cell_measurements_moments_negative_pdf);
            row_WSI{12} = sum(min_vec(:))*bin_width_entropy;
            row_WSI{13} = 100*(parsed_metric_original_all_non_GMM.entropy_cell_measurements_otsu_negative_count)/parsed_metric_original_all_non_GMM.count;
            row_WSI{14} = 100*(parsed_metric_original_all_non_GMM.entropy_cell_measurements_moments_negative_count)/parsed_metric_original_all_non_GMM.count;


            mu1 = parsed_metric_original_all_non_GMM.entropy_cell_measurements_moments_positive_mean;
            mu2 = parsed_metric_original_all_non_GMM.entropy_cell_measurements_moments_negative_mean;
            s1 = parsed_metric_original_all_non_GMM.entropy_cell_measurements_moments_positive_std;
            s2 = parsed_metric_original_all_non_GMM.entropy_cell_measurements_moments_negative_std;

            row_WSI{15}  =mu1;
            row_WSI{16}  = mu2;
            row_WSI{17}  = s1;
            row_WSI{18}  = s2;
            row_WSI{19}  = calc_overlap_twonormal(s1,s2,mu1,mu2,xstart_entropy,xend_entropy,bin_width_entropy);

            mu1 = parsed_metric_original_all_non_GMM.entropy_cell_measurements_otsu_positive_mean;
            mu2 = parsed_metric_original_all_non_GMM.entropy_cell_measurements_otsu_negative_mean;
            s1 = parsed_metric_original_all_non_GMM.entropy_cell_measurements_otsu_positive_std;
            s2 = parsed_metric_original_all_non_GMM.entropy_cell_measurements_otsu_negative_std;

            row_WSI{20}  =mu1;
            row_WSI{21}  = mu2;
            row_WSI{22}  = s1;
            row_WSI{23}  = s2;
            row_WSI{24}  = calc_overlap_twonormal(s1,s2,mu1,mu2,xstart_entropy,xend_entropy,bin_width_entropy);

            close all;

            s1 = parsed_metric_original_all.default_GMM_entropy.Sigma(2);
            s2 = parsed_metric_original_all.default_GMM_entropy.Sigma(1);
            mu1 = parsed_metric_original_all.default_GMM_entropy.mu(2);
            mu2 = parsed_metric_original_all.default_GMM_entropy.mu(1);

            row_WSI{25}  =mu1;
            row_WSI{26}  = mu2;
            row_WSI{27}  = s1;
            row_WSI{28}  = s2;
            %  intersection
            row_WSI{29}=  calc_overlap_twonormal(s1,s2,mu1,mu2,xstart_entropy,xend_entropy,bin_width_entropy);

            %             row_WSI{29}=parsed_metric_original_all.default_GMM_entropy.intersection;
            row_WSI{30}=parsed_metric_original_all.default_GMM_entropy.ComponentProportion(2);
            row_WSI{31}=parsed_metric_original_all.default_GMM_entropy.ComponentProportion(1);
            row_WSI{32}=parsed_metric_original_all.default_GMM_entropy.Converged;
            row_WSI{33}=parsed_metric_original_all.default_GMM_entropy.AIC;
            row_WSI{34}=parsed_metric_original_all.default_GMM_entropy.BIC;

            %crossing

            y_negative_entropy = normpdf(parsed_metric_original_all.entropy_x,mu2,s2);
            y_positive_entropy = normpdf(parsed_metric_original_all.entropy_x,mu1,s1);
            t_entropy_cell_GMM_positive_index = y_positive_entropy>y_negative_entropy;

            row_WSI{35} =parsed_metric_original_all.entropy_x(end);
            row_WSI{36}=0;
            x_index_pos = find(t_entropy_cell_GMM_positive_index==1,1);
            if(~isempty(x_index_pos))
                row_WSI{35}=parsed_metric_original_all.entropy_x(x_index_pos);
                row_WSI{36}=1;
            end

            
            row_WSI{30} = sum(parsed_metric_original_all.entropy_cell_hist(x_index_pos+1:end))/parsed_metric_original_all.count;
            row_WSI{31}= 1-row_WSI{30};

                       %             row_WSI{35}=parsed_metric_original_all.default_GMM_entropy.crossing;
            %             row_WSI{36}=parsed_metric_original_all.default_GMM_entropy.crossing_flag;

            s1 = parsed_metric_original_all.GMM_entropy.Sigma(2);
            s2 = parsed_metric_original_all.GMM_entropy.Sigma(1);
            mu1 = parsed_metric_original_all.GMM_entropy.mu(2);
            mu2 = parsed_metric_original_all.GMM_entropy.mu(1);

            row_WSI{37}  =mu1;
            row_WSI{38}  = mu2;
            row_WSI{39}  = s1;
            row_WSI{40}  = s2;
            %             row_WSI{41}  =parsed_metric_original_all.GMM_entropy.intersection;
            %  intersection
            row_WSI{41}=  calc_overlap_twonormal(s1,s2,mu1,mu2,xstart_entropy,xend_entropy,bin_width_entropy);

            row_WSI{42}=parsed_metric_original_all.GMM_entropy.ComponentProportion(2);
            row_WSI{43}=parsed_metric_original_all.GMM_entropy.ComponentProportion(1);
            row_WSI{44}=parsed_metric_original_all.GMM_entropy.Converged;
            row_WSI{45}=parsed_metric_original_all.GMM_entropy.AIC;
            row_WSI{46}=parsed_metric_original_all.GMM_entropy.BIC;
            %             row_WSI{47}=parsed_metric_original_all.GMM_entropy.crossing;
            %             row_WSI{48}=parsed_metric_original_all.GMM_entropy.crossing_flag;

            %crossing

            y_negative_entropy = normpdf(parsed_metric_original_all.entropy_x,mu2,s2);
            y_positive_entropy = normpdf(parsed_metric_original_all.entropy_x,mu1,s1);
            t_entropy_cell_GMM_positive_index = y_positive_entropy>y_negative_entropy;

            row_WSI{47} =parsed_metric_original_all.entropy_x(end);
            row_WSI{48}=0;
            x_index_pos = find(t_entropy_cell_GMM_positive_index==1,1);
            if(~isempty(x_index_pos))
                row_WSI{47}=parsed_metric_original_all.entropy_x(x_index_pos);
                row_WSI{48}=1;
            end           
            
            row_WSI{42} = sum(parsed_metric_original_all.entropy_cell_hist(x_index_pos+1:end))/parsed_metric_original_all.count;
            row_WSI{43}= 1-row_WSI{42};
            
                        %Improved

            row_WSI{49} = parsed_metric_improved_all_non_GMM.entropy_cell_otsu_thres;
            row_WSI{50} = parsed_metric_improved_all_non_GMM.entropy_cell_moments_thres;

            [pk_y_improved,lk_x_improved] = findpeaks(parsed_metric_improved_all_non_GMM.entropy_cell_hist,parsed_metric_improved_all_non_GMM.entropy_x);
            row_WSI{51}=length(lk_x_improved);
            row_WSI{52}=sum(lk_x_improved<=parsed_metric_improved_all_non_GMM.entropy_cell_otsu_thres);
            row_WSI{53}=sum(lk_x_improved<=parsed_metric_improved_all_non_GMM.entropy_cell_moments_thres);

            min_vec = min(parsed_metric_improved_all_non_GMM.entropy_cell_measurements_otsu_positive_pdf,parsed_metric_improved_all_non_GMM.entropy_cell_measurements_otsu_negative_pdf);
            row_WSI{54} = sum(min_vec(:))*bin_width_entropy;

            min_vec = min(parsed_metric_improved_all_non_GMM.entropy_cell_measurements_moments_positive_pdf,parsed_metric_improved_all_non_GMM.entropy_cell_measurements_moments_negative_pdf);
            row_WSI{55} = sum(min_vec(:))*bin_width_entropy;
            row_WSI{56} = 100*(parsed_metric_improved_all_non_GMM.entropy_cell_measurements_otsu_negative_count)/parsed_metric_improved_all_non_GMM.count;
            row_WSI{57} = 100*(parsed_metric_improved_all_non_GMM.entropy_cell_measurements_moments_negative_count)/parsed_metric_improved_all_non_GMM.count;


            mu1 = parsed_metric_improved_all_non_GMM.entropy_cell_measurements_moments_positive_mean;
            mu2 = parsed_metric_improved_all_non_GMM.entropy_cell_measurements_moments_negative_mean;
            s1 = parsed_metric_improved_all_non_GMM.entropy_cell_measurements_moments_positive_std;
            s2 = parsed_metric_improved_all_non_GMM.entropy_cell_measurements_moments_negative_std;

            row_WSI{58}  =mu1;
            row_WSI{59}  = mu2;
            row_WSI{60}  = s1;
            row_WSI{61}  = s2;
            row_WSI{62}  = calc_overlap_twonormal(s1,s2,mu1,mu2,xstart_entropy,xend_entropy,bin_width_entropy);

            mu1 = parsed_metric_improved_all_non_GMM.entropy_cell_measurements_otsu_positive_mean;
            mu2 = parsed_metric_improved_all_non_GMM.entropy_cell_measurements_otsu_negative_mean;
            s1 = parsed_metric_improved_all_non_GMM.entropy_cell_measurements_otsu_positive_std;
            s2 = parsed_metric_improved_all_non_GMM.entropy_cell_measurements_otsu_negative_std;

            row_WSI{63}  =mu1;
            row_WSI{64}  = mu2;
            row_WSI{65}  = s1;
            row_WSI{66}  = s2;
            row_WSI{67}  = calc_overlap_twonormal(s1,s2,mu1,mu2,xstart_entropy,xend_entropy,bin_width_entropy);

            s1 = parsed_metric_improved_all.default_GMM_entropy.Sigma(2);
            s2 = parsed_metric_improved_all.default_GMM_entropy.Sigma(1);
            mu1 = parsed_metric_improved_all.default_GMM_entropy.mu(2);
            mu2 = parsed_metric_improved_all.default_GMM_entropy.mu(1);

            row_WSI{68}  =mu1;
            row_WSI{69}  = mu2;
            row_WSI{70}  = s1;
            row_WSI{71}  = s2;
            %             row_WSI{72}  = parsed_metric_improved_all.default_GMM_entropy.intersection;
            %  intersection
            row_WSI{72}=  calc_overlap_twonormal(s1,s2,mu1,mu2,xstart_entropy,xend_entropy,bin_width_entropy);

            row_WSI{73}=parsed_metric_improved_all.default_GMM_entropy.ComponentProportion(2);
            row_WSI{74}=parsed_metric_improved_all.default_GMM_entropy.ComponentProportion(1);
            row_WSI{75}=parsed_metric_improved_all.default_GMM_entropy.Converged;
            row_WSI{76}=parsed_metric_improved_all.default_GMM_entropy.AIC;
            row_WSI{77}=parsed_metric_improved_all.default_GMM_entropy.BIC;


            %crossing

            y_negative_entropy = normpdf(parsed_metric_improved_all.entropy_x,mu2,s2);
            y_positive_entropy = normpdf(parsed_metric_improved_all.entropy_x,mu1,s1);
            t_entropy_cell_GMM_positive_index = y_positive_entropy>y_negative_entropy;

            row_WSI{78} =parsed_metric_improved_all.entropy_x(end);
            row_WSI{79}=0;
            x_index_pos = find(t_entropy_cell_GMM_positive_index==1,1);
            if(~isempty(x_index_pos))
                row_WSI{78}=parsed_metric_improved_all.entropy_x(x_index_pos);
                row_WSI{79}=1;
            end

            row_WSI{73} = sum(parsed_metric_improved_all.entropy_cell_hist(x_index_pos+1:end))/parsed_metric_improved_all.count;
            row_WSI{74}= 1-row_WSI{73};
            
            %             row_WSI{78}=parsed_metric_improved_all.default_GMM_entropy.crossing;
            %             row_WSI{79}=parsed_metric_improved_all.default_GMM_entropy.crossing_flag;

            s1 = parsed_metric_improved_all.GMM_entropy.Sigma(2);
            s2 = parsed_metric_improved_all.GMM_entropy.Sigma(1);
            mu1 = parsed_metric_improved_all.GMM_entropy.mu(2);
            mu2 = parsed_metric_improved_all.GMM_entropy.mu(1);

            row_WSI{80}  =mu1;
            row_WSI{81}  = mu2;
            row_WSI{82}  = s1;
            row_WSI{83}  = s2;
            %             row_WSI{84}  = parsed_metric_improved_all.GMM_entropy.intersection;
            %  intersection
            row_WSI{84}=  calc_overlap_twonormal(s1,s2,mu1,mu2,xstart_entropy,xend_entropy,bin_width_entropy);

            row_WSI{85}=parsed_metric_improved_all.GMM_entropy.ComponentProportion(2);
            row_WSI{86}=parsed_metric_improved_all.GMM_entropy.ComponentProportion(1);
            row_WSI{87}=parsed_metric_improved_all.GMM_entropy.Converged;
            row_WSI{88}=parsed_metric_improved_all.GMM_entropy.AIC;
            row_WSI{89}=parsed_metric_improved_all.GMM_entropy.BIC;

            %crossing

            y_negative_entropy = normpdf(parsed_metric_improved_all.entropy_x,mu2,s2);
            y_positive_entropy = normpdf(parsed_metric_improved_all.entropy_x,mu1,s1);
            t_entropy_cell_GMM_positive_index = y_positive_entropy>y_negative_entropy;

            row_WSI{90} =parsed_metric_improved_all.entropy_x(end);
            row_WSI{91}=0;
            x_index_pos = find(t_entropy_cell_GMM_positive_index==1,1);
            if(~isempty(x_index_pos))
                row_WSI{90}=parsed_metric_improved_all.entropy_x(x_index_pos);
                row_WSI{91}=1;
            end

            row_WSI{85} = sum(parsed_metric_improved_all.entropy_cell_hist(x_index_pos+1:end))/parsed_metric_improved_all.count;
            row_WSI{86}= 1-row_WSI{85};

            %             row_WSI{90}= parsed_metric_improved_all.GMM_entropy.crossing;
            %             row_WSI{91}= parsed_metric_improved_all.GMM_entropy.crossing_flag;

            close all;


    end

end