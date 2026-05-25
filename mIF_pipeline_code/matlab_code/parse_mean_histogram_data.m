%Function to parse mean cell histogram data and return row vector for table.
%INPUT
% slideID: slide ID
% kit_name: name of kit
% channel_name: channel name
% histogram_original: histogram of original data
% histogram_improved: histogram of improved data
% otsu_thres_original: otsu threshold for histogram_original
% otsu_thres_improved: otsu threshold for histogram_improved
% moments_thres_original: moments threshold for histogram_original
% moments_thres_improved: moments threshold for histogram_improved
% manual_threshold:manual threshold
% lk_original: location of peaks in histogram_original
% lk_improved: location of peaks in histogram_improved
%OUTPUT
% row_WSI as defined in WSI_names vector

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function row_WSI = parse_mean_histogram_data(slideID, kit_name, channel_name,...
                    histogram_original,histogram_improved,...
                otsu_thres_original,otsu_thres_improved,...
                moments_thres_original,moments_thres_improved,...
                manual_threshold,...
                lk_original,lk_improved)

%             
%             WSI_names=["Slide_ID","kit_name", "channel_name",...
%                 "WSI_Cell_Manual",...
%                 "WSI_Cell_Otsu","WSI_Cell_Moments",    "WSI_Cell_N_peaks",...
%                 "WSI_Cell_N_peaks_less_eq_Manual",...
%                 "WSI_Cell_N_peaks_less_eq_Otsu","WSI_Cell_N_peaks_less_eq_Moments",    "WSI_Cell_N_peaks_less_eq_30","WSI_Cell_N_peaks_less_eq_50","WSI_Cell_N_peaks_less_eq_100",...
%                 "WSI_Cell_Percentage_signal_less_eq_Manual",...
%                 "WSI_Cell_Percentage_signal_less_eq_Otsu","WSI_Cell_Percentage_signal_less_eq_Moments",    "WSI_Cell_Percentage_signal_less_eq_30","WSI_Cell_Percentage_signal_less_eq_50","WSI_Cell_Percentage_signal_less_eq_100",...
%                 "Improved_WSI_Cell_Otsu","Improved_WSI_Cell_Moments",    "Improved_WSI_Cell_N_peaks",...
%                 "Improved_WSI_Cell_N_peaks_less_eq_Otsu","Improved_WSI_Cell_N_peaks_less_eq_Moments",    "Improved_WSI_Cell_N_peaks_less_eq_30","Improved_WSI_Cell_N_peaks_less_eq_50","Improved_WSI_Cell_N_peaks_less_eq_100",...
%                 "Improved_WSI_Cell_Percentage_signal_less_eq_Otsu","Improved_WSI_Cell_Percentage_signal_less_eq_Moments",    "Improved_WSI_Cell_Percentage_signal_less_eq_30","Improved_WSI_Cell_Percentage_signal_less_eq_50","Improved_WSI_Cell_Percentage_signal_less_eq_100",...
%                 "WSI_Cell_min_width","WSI_Cell_max_width","WSI_Cell_mean_width","WSI_Cell_std_width",...
%                 "Improved_WSI_Cell_min_width","Improved_WSI_Cell_max_width","Improved_WSI_Cell_mean_width","Improved_WSI_Cell_std_width"];

    

    
    
    all_index  =[1:256];
    
    row_WSI{1} = slideID;
    row_WSI{2} = kit_name;
    row_WSI{3} = channel_name;
    
    row_WSI{4} = manual_threshold;
    row_WSI{5} = otsu_thres_original;
    row_WSI{6} = moments_thres_original;
    row_WSI{7} = length(lk_original);
    
    lk_pixel_manual_index = lk_original<=manual_threshold;
    lk_pixel_otsu_index = lk_original<=otsu_thres_original;
    lk_pixel_moments_index = lk_original<=moments_thres_original;
    lk_pixel_30_index = lk_original<=30;
    lk_pixel_50_index = lk_original<=50;
    lk_pixel_100_index = lk_original<=100;

    %Peak count
    row_WSI{8} = sum(lk_pixel_manual_index(:));
    row_WSI{9} = sum(lk_pixel_otsu_index(:));
    row_WSI{10} = sum(lk_pixel_moments_index(:));
    row_WSI{11} = sum(lk_pixel_30_index(:));
    row_WSI{12} = sum(lk_pixel_50_index(:));
    row_WSI{13} = sum(lk_pixel_100_index(:));


    % percentage signal
    signal_loc_less_manual = histogram_original(all_index<=manual_threshold+1);
    percentage_signal_less_manual= 100*sum(signal_loc_less_manual(:))/sum(histogram_original(:));

    
    signal_loc_less_otsu = histogram_original(all_index<=otsu_thres_original+1);
    percentage_signal_less_otsu = 100*sum(signal_loc_less_otsu(:))/sum(histogram_original(:));

    signal_loc_less_moments = histogram_original(all_index<=moments_thres_original+1);
    percentage_signal_less_moments = 100*sum(signal_loc_less_moments(:))/sum(histogram_original(:));

    signal_loc_less_30 =  histogram_original(all_index<=31);
    percentage_signal_less_30 = 100*sum(signal_loc_less_30(:))/sum(histogram_original(:));

    signal_loc_less_50 = histogram_original(all_index<=51);
    percentage_signal_less_50 = 100*sum(signal_loc_less_50(:))/sum(histogram_original(:));

    signal_loc_less_100 = histogram_original(all_index<=31);
    percentage_signal_less_100 = 100*sum(signal_loc_less_100(:))/sum(histogram_original(:));

    %Percentage
    row_WSI{14} = percentage_signal_less_manual;
    row_WSI{15} = percentage_signal_less_otsu;
    row_WSI{16} = percentage_signal_less_moments;
    row_WSI{17} = percentage_signal_less_30;
    row_WSI{18} = percentage_signal_less_50;
    row_WSI{19} = percentage_signal_less_100;





    row_WSI{20} = otsu_thres_improved;
    row_WSI{21} = moments_thres_improved;
    row_WSI{22} = length(lk_improved);


    lk_pixel_otsu_index = lk_improved<=otsu_thres_improved;
    lk_pixel_moments_index = lk_improved<=moments_thres_improved;
    lk_pixel_30_index = lk_improved<=30;
    lk_pixel_50_index = lk_improved<=50;
    lk_pixel_100_index = lk_improved<=100;

    %Peak count
    row_WSI{23} = sum(lk_pixel_otsu_index(:));
    row_WSI{24} = sum(lk_pixel_moments_index(:));
    row_WSI{25} = sum(lk_pixel_30_index(:));
    row_WSI{26} = sum(lk_pixel_50_index(:));
    row_WSI{27} = sum(lk_pixel_100_index(:));


    % percentage signal
    signal_loc_less_otsu = histogram_improved(all_index<=otsu_thres_improved+1);
    percentage_signal_less_otsu = 100*sum(signal_loc_less_otsu(:))/sum(histogram_improved(:));

    signal_loc_less_moments = histogram_improved(all_index<=moments_thres_improved+1);
    percentage_signal_less_moments = 100*sum(signal_loc_less_moments(:))/sum(histogram_improved(:));

    signal_loc_less_30 = histogram_improved(all_index<=31);
    percentage_signal_less_30 = 100*sum(signal_loc_less_30(:))/sum(histogram_improved(:));

    signal_loc_less_50 = histogram_improved(all_index<=51);
    percentage_signal_less_50 = 100*sum(signal_loc_less_50(:))/sum(histogram_improved(:));

    signal_loc_less_100 = histogram_improved(all_index<=101);
    percentage_signal_less_100 = 100*sum(signal_loc_less_100(:))/sum(histogram_improved(:));

    %Percentage
    row_WSI{28} = percentage_signal_less_otsu;
    row_WSI{29} = percentage_signal_less_moments;
    row_WSI{30} = percentage_signal_less_30;
    row_WSI{31} = percentage_signal_less_50;
    row_WSI{32} = percentage_signal_less_100;


    
    [min_width_original, max_width_original,mean_width_original,std_width_original] =  compute_peak_width_metric(lk_original);
    
    row_WSI{33} = min_width_original;
    row_WSI{34} = max_width_original;
    row_WSI{35} = mean_width_original;    
    row_WSI{36} = std_width_original;
   
    
    [min_width_improved, max_width_improved,mean_width_improved,std_width_improved] =  compute_peak_width_metric(lk_improved);


    row_WSI{37} = min_width_improved;
    row_WSI{38} = max_width_improved;
    row_WSI{39} = mean_width_improved;
    row_WSI{40} = std_width_improved;

end