%Function to parse histogram data and return row vector for table.
%INPUT
% slideID: slide ID
% kit_name: name of kit
% channel_name: channel name
% pixel_histogram: histogram of original data
% masked_pixel_histogram: histogram of original data inside cell mask
% improved_pixel_histogram: histogram of improved data after background removal
% improved_masked_pixel_histogram: histogram of improved data inside cell mask
% otsu_thres_pixel: otsu threshold for pixel histogram
% moments_thres_pixel: moments threshold for pixel histogram
% otsu_thres_masked: otsu threshold for masked pixel histogram
% moments_thres_masked: moments threshold for masked pixel histogram
% otsu_thres_improved:  otsu threshold for improved pixel histogram
% moments_thres_improved:   moments threshold for improved pixel histogram
% otsu_thres_improved_masked: otsu threshold for improved masked pixel histogram
% moments_thres_improved_masked:  moments threshold for improved masked pixel histogram
% lk_pixel_histogram: loccation of peaks in pixel histogram
% lk_masked_pixel_histogram: location of peaks in masked pixel histogram
% lk_improved_pixel_histogram: location of peaks in improved pixel histogram
% lk_improved_masked_pixel_histogram: location of peaks in improved masked histogram
%OUTPUT
% row_WSI as defined in WSI_names vector

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function row_WSI = parse_histogram_data(slideID, kit_name, channel_name,...
    pixel_histogram,masked_pixel_histogram,improved_pixel_histogram,improved_masked_pixel_histogram,...
    otsu_thres_pixel, moments_thres_pixel,...
    otsu_thres_masked, moments_thres_masked,...
    otsu_thres_improved, moments_thres_improved,...
    otsu_thres_improved_masked,moments_thres_improved_masked,...
    lk_pixel_histogram,...
    lk_masked_pixel_histogram,...
    lk_improved_pixel_histogram,...
    lk_improved_masked_pixel_histogram)
 

%     WSI_names=["Slide_ID","kit_name", "channel_name",...
%         "WSI_Otsu","WSI_Moments",    "WSI_N_peaks",...
%         "WSI_N_peaks_less_eq_Otsu","WSI_N_peaks_less_eq_Moments",    "WSI_N_peaks_less_eq_30","WSI_N_peaks_less_eq_50","WSI_N_peaks_less_eq_100",...
%         "WSI_Percentage_peaks_less_eq_Otsu","WSI_Percentage_peaks_less_eq_Moments",    "WSI_Percentage_peaks_less_eq_30","WSI_Percentage_peaks_less_eq_50","WSI_Percentage_peaks_less_eq_100",...
%         "WSI_Cell_Otsu","WSI_Cell_Moments",    "WSI_Cell_N_peaks",...
%         "WSI_Cell_N_peaks_less_eq_Otsu","WSI_Cell_N_peaks_less_eq_Moments",    "WSI_Cell_N_peaks_less_eq_30","WSI_Cell_N_peaks_less_eq_50","WSI_Cell_N_peaks_less_eq_100",...
%         "WSI_Cell_Percentage_peaks_less_eq_Otsu","WSI_Cell_Percentage_peaks_less_eq_Moments",    "WSI_Cell_Percentage_peaks_less_eq_30","WSI_Cell_Percentage_peaks_less_eq_50","WSI_Cell_Percentage_peaks_less_eq_100",...%
%         "Improved_WSI_Otsu","Improved_WSI_Moments",    "Improved_WSI_N_peaks",...
%         "Improved_WSI_N_peaks_less_eq_Otsu","Improved_WSI_N_peaks_less_eq_Moments",    "Improved_WSI_N_peaks_less_eq_30","Improved_WSI_N_peaks_less_eq_50","Improved_WSI_N_peaks_less_eq_100",...
%         "Improved_WSI_Percentage_peaks_less_eq_Otsu","Improved_WSI_Percentage_peaks_less_eq_Moments",    "Improved_WSI_Percentage_peaks_less_eq_30","Improved_WSI_Percentage_peaks_less_eq_50","Improved_WSI_Percentage_peaks_less_eq_100",...
%         "Improved_WSI_Cell_Otsu","Improved_WSI_Cell_Moments",    "Improved_WSI_Cell_N_peaks",...
%         "Improved_WSI_Cell_N_peaks_less_eq_Otsu","Improved_WSI_Cell_N_peaks_less_eq_Moments",    "Improved_WSI_Cell_N_peaks_less_eq_30","Improved_WSI_Cell_N_peaks_less_eq_50","Improved_WSI_Cell_N_peaks_less_eq_100",...
%         "Improved_WSI_Cell_Percentage_peaks_less_eq_Otsu","Improved_WSI_Cell_Percentage_peaks_less_eq_Moments",...
%         "Improved_WSI_Cell_Percentage_peaks_less_eq_30","Improved_WSI_Cell_Percentage_peaks_less_eq_50","Improved_WSI_Cell_Percentage_peaks_less_eq_100",...
%         "WSI_min_width","WSI_max_width","WSI_mean_width","WSI_std_width",...
%         "WSI_Cell_min_width","WSI_Cell_max_width","WSI_Cell_mean_width","WSI_Cell_std_width"...
%         "Improved_WSI_min_width","Improved_WSI_max_width","Improved_WSI_mean_width","Improved_WSI_std_width"...
%         "Improved_WSI_Cell_min_width","Improved_WSI_Cell_max_width","Improved_WSI_Cell_mean_width","Improved_WSI_Cell_std_width"];
%     
    all_index  =[1:256];
    
    row_WSI{1} = slideID;
    row_WSI{2} = kit_name;
    row_WSI{3} = channel_name;

    row_WSI{4} = otsu_thres_pixel;
    row_WSI{5} = moments_thres_pixel;
    row_WSI{6} = length(lk_pixel_histogram);
    
    lk_pixel_otsu_index = lk_pixel_histogram<=otsu_thres_pixel;
    lk_pixel_moments_index = lk_pixel_histogram<=moments_thres_pixel;
    lk_pixel_30_index = lk_pixel_histogram<=30;
    lk_pixel_50_index = lk_pixel_histogram<=50;
    lk_pixel_100_index = lk_pixel_histogram<=100;

    %Peak count
    row_WSI{7} = sum(lk_pixel_otsu_index(:));
    row_WSI{8} = sum(lk_pixel_moments_index(:));
    row_WSI{9} = sum(lk_pixel_30_index(:));
    row_WSI{10} = sum(lk_pixel_50_index(:));
    row_WSI{11} = sum(lk_pixel_100_index(:));


    % percentage signal
    signal_loc_less_otsu = pixel_histogram(all_index<=otsu_thres_pixel+1);
    percentage_signal_less_otsu = 100*sum(signal_loc_less_otsu(:))/sum(pixel_histogram(:));

    signal_loc_less_moments = pixel_histogram(all_index<=moments_thres_pixel+1);
    percentage_signal_less_moments = 100*sum(signal_loc_less_moments(:))/sum(pixel_histogram(:));

    signal_loc_less_30 =  pixel_histogram(all_index<=31);
    percentage_signal_less_30 = 100*sum(signal_loc_less_30(:))/sum(pixel_histogram(:));

    signal_loc_less_50 = pixel_histogram(all_index<=51);
    percentage_signal_less_50 = 100*sum(signal_loc_less_50(:))/sum(pixel_histogram(:));

    signal_loc_less_100 = pixel_histogram(all_index<=101);
    percentage_signal_less_100 = 100*sum(signal_loc_less_100(:))/sum(pixel_histogram(:));

    %Percentage
    row_WSI{12} = percentage_signal_less_otsu;
    row_WSI{13} = percentage_signal_less_moments;
    row_WSI{14} = percentage_signal_less_30;
    row_WSI{15} = percentage_signal_less_50;
    row_WSI{16} = percentage_signal_less_100;





    row_WSI{17} = otsu_thres_masked;
    row_WSI{18} = moments_thres_masked;
    row_WSI{19} = length(lk_masked_pixel_histogram);


    lk_pixel_otsu_index = lk_masked_pixel_histogram<=otsu_thres_masked;
    lk_pixel_moments_index = lk_masked_pixel_histogram<=moments_thres_masked;
    lk_pixel_30_index = lk_masked_pixel_histogram<=30;
    lk_pixel_50_index = lk_masked_pixel_histogram<=50;
    lk_pixel_100_index = lk_masked_pixel_histogram<=100;

    %Peak count
    row_WSI{20} = sum(lk_pixel_otsu_index(:));
    row_WSI{21} = sum(lk_pixel_moments_index(:));
    row_WSI{22} = sum(lk_pixel_30_index(:));
    row_WSI{23} = sum(lk_pixel_50_index(:));
    row_WSI{24} = sum(lk_pixel_100_index(:));


    % percentage signal
    signal_loc_less_otsu = masked_pixel_histogram(all_index<=otsu_thres_masked+1);
    percentage_signal_less_otsu = 100*sum(signal_loc_less_otsu(:))/sum(masked_pixel_histogram(:));

    signal_loc_less_moments = masked_pixel_histogram(all_index<=moments_thres_masked+1);
    percentage_signal_less_moments = 100*sum(signal_loc_less_moments(:))/sum(masked_pixel_histogram(:));

    signal_loc_less_30 = masked_pixel_histogram(all_index<=31);
    percentage_signal_less_30 = 100*sum(signal_loc_less_30(:))/sum(masked_pixel_histogram(:));

    signal_loc_less_50 = masked_pixel_histogram(all_index<=51);
    percentage_signal_less_50 = 100*sum(signal_loc_less_50(:))/sum(masked_pixel_histogram(:));

    signal_loc_less_100 = masked_pixel_histogram(all_index<=101);
    percentage_signal_less_100 = 100*sum(signal_loc_less_100(:))/sum(masked_pixel_histogram(:));

    %Percentage
    row_WSI{25} = percentage_signal_less_otsu;
    row_WSI{26} = percentage_signal_less_moments;
    row_WSI{27} = percentage_signal_less_30;
    row_WSI{28} = percentage_signal_less_50;
    row_WSI{29} = percentage_signal_less_100;






    row_WSI{30} = otsu_thres_improved;
    row_WSI{31} = moments_thres_improved;
    row_WSI{32} = length(lk_improved_pixel_histogram);



    lk_pixel_otsu_index = lk_improved_pixel_histogram<=otsu_thres_improved;
    lk_pixel_moments_index = lk_improved_pixel_histogram<=moments_thres_improved;
    lk_pixel_30_index = lk_improved_pixel_histogram<=30;
    lk_pixel_50_index = lk_improved_pixel_histogram<=50;
    lk_pixel_100_index = lk_improved_pixel_histogram<=100;

    %Peak count
    row_WSI{33} = sum(lk_pixel_otsu_index(:));
    row_WSI{34} = sum(lk_pixel_moments_index(:));
    row_WSI{35} = sum(lk_pixel_30_index(:));
    row_WSI{36} = sum(lk_pixel_50_index(:));
    row_WSI{37} = sum(lk_pixel_100_index(:));


    % percentage signal
    signal_loc_less_otsu = improved_pixel_histogram(all_index<=otsu_thres_improved+1);
    percentage_signal_less_otsu = 100*sum(signal_loc_less_otsu(:))/sum(improved_pixel_histogram(:));

    signal_loc_less_moments = improved_pixel_histogram(all_index<=moments_thres_improved+1);
    percentage_signal_less_moments = 100*sum(signal_loc_less_moments(:))/sum(improved_pixel_histogram(:));

    signal_loc_less_30 = improved_pixel_histogram(all_index<=31);
    percentage_signal_less_30 = 100*sum(signal_loc_less_30(:))/sum(improved_pixel_histogram(:));

    signal_loc_less_50 = improved_pixel_histogram(all_index<=51);
    percentage_signal_less_50 = 100*sum(signal_loc_less_50(:))/sum(improved_pixel_histogram(:));

    signal_loc_less_100 = improved_pixel_histogram(all_index<=101);
    percentage_signal_less_100 = 100*sum(signal_loc_less_100(:))/sum(improved_pixel_histogram(:));

    %Percentage
    row_WSI{38} = percentage_signal_less_otsu;
    row_WSI{39} = percentage_signal_less_moments;
    row_WSI{40} = percentage_signal_less_30;
    row_WSI{41} = percentage_signal_less_50;
    row_WSI{42} = percentage_signal_less_100;



    row_WSI{43} = otsu_thres_improved_masked;
    row_WSI{44} = moments_thres_improved_masked;
    row_WSI{45} = length(lk_improved_masked_pixel_histogram);




    lk_pixel_otsu_index = lk_improved_masked_pixel_histogram<=otsu_thres_improved_masked;
    lk_pixel_moments_index = lk_improved_masked_pixel_histogram<=moments_thres_improved_masked;
    lk_pixel_30_index = lk_improved_masked_pixel_histogram<=30;
    lk_pixel_50_index = lk_improved_masked_pixel_histogram<=50;
    lk_pixel_100_index = lk_improved_masked_pixel_histogram<=100;

    %Peak count
    row_WSI{46} = sum(lk_pixel_otsu_index(:));
    row_WSI{47} = sum(lk_pixel_moments_index(:));
    row_WSI{48} = sum(lk_pixel_30_index(:));
    row_WSI{49} = sum(lk_pixel_50_index(:));
    row_WSI{50} = sum(lk_pixel_100_index(:));


    % percentage signal
    signal_loc_less_otsu = improved_masked_pixel_histogram(all_index<=otsu_thres_improved_masked+1);
    percentage_signal_less_otsu = 100*sum(signal_loc_less_otsu(:))/sum(improved_masked_pixel_histogram(:));

    signal_loc_less_moments = improved_masked_pixel_histogram(all_index<=moments_thres_improved_masked+1);
    percentage_signal_less_moments = 100*sum(signal_loc_less_moments(:))/sum(improved_masked_pixel_histogram(:));

    signal_loc_less_30 = improved_masked_pixel_histogram(all_index<=31);
    percentage_signal_less_30 = 100*sum(signal_loc_less_30(:))/sum(improved_masked_pixel_histogram(:));

    signal_loc_less_50 = improved_masked_pixel_histogram(all_index<=51);
    percentage_signal_less_50 = 100*sum(signal_loc_less_50(:))/sum(improved_masked_pixel_histogram(:));

    signal_loc_less_100 = improved_masked_pixel_histogram(all_index<=101);
    percentage_signal_less_100 = 100*sum(signal_loc_less_100(:))/sum(improved_masked_pixel_histogram(:));

    %Percentage
    row_WSI{51} = percentage_signal_less_otsu;
    row_WSI{52} = percentage_signal_less_moments;
    row_WSI{53} = percentage_signal_less_30;
    row_WSI{54} = percentage_signal_less_50;
    row_WSI{55} = percentage_signal_less_100;

    
    
    [min_width, max_width,mean_width,std_width] =  compute_peak_width_metric(lk_pixel_histogram);
    
    row_WSI{56} = min_width;
    row_WSI{57} = max_width;
    row_WSI{58} = mean_width;
    row_WSI{59} = std_width;
    
    
    [min_width, max_width,mean_width,std_width] =  compute_peak_width_metric(lk_masked_pixel_histogram);
    
    row_WSI{60} = min_width;
    row_WSI{61} = max_width;
    row_WSI{62} = mean_width;
    row_WSI{63} = std_width;
    
    [min_width, max_width,mean_width,std_width] =  compute_peak_width_metric(lk_improved_pixel_histogram);
    row_WSI{64} = min_width;
    row_WSI{65} = max_width;
    row_WSI{66} = mean_width;
    row_WSI{67} = std_width;
    
    
    [min_width, max_width,mean_width,std_width] =  compute_peak_width_metric(lk_improved_masked_pixel_histogram);
    
    row_WSI{68} = min_width;
    row_WSI{69} = max_width;
    row_WSI{70} = mean_width;
    row_WSI{71} = std_width;
    
end