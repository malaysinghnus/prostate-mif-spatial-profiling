%Script to load GM model PDFs for all channels of Prostate_2 Scan_1 image and threshold each channel.
%Description/Steps
% 1) Load VPIO object
% 2) Find minima and maxima in given channel using blockprocess
% 3) plot GMM  using plot_all_gmm_components()
% 4) Repeat  Steps 2 to 3 for all channels.
% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020
clc;clear;close all;

path_prefix = 'D:\codes\Multiplex_Ultivue\Prostrate_PD1\prostate20x\Prostate_2\Scan1\';

tStart = tic;
fprintf('Plotting GMM in all channels..\n');



gmm_plot_path=strcat(path_prefix,'gmm_plots_20_percent_unbiased\');
% VPIO_object = VectraPolarisIO(Filepaths{1}) ;
% 
% 
% VPIO_object.Filters.Markers = VPIO_object.filter2marker('PD-l1',VPIO_object.Filters.Name) ;

load(strcat(path_prefix,'VPIO_object_information.mat'),'VPIO_object');

tmppath = VPIO_object.createTif(VPIO_object.ImSize) ;
IMPARAM =0;

% Index_of_channel_of_Interest = 1 ; % DAPI channel
% VPIO.parextract(VPIO.Indexes.Channels{Index_of_channel_of_Interest}(1),tmppath)

load(strcat(path_prefix,'GMM_20_percent_sampled_data_unbiased.mat'), 'GM_model_properties_multiple','sampled_images');

for ImageFilterIndex = 1:VPIO_object.Filters.Nchannel   
    
    tStart_t = tic;
    fprintf("\nInitiating for channel %s\n",VPIO_object.Filters.Name{ImageFilterIndex});
    
    GM_model_properties = sort_distributions(GM_model_properties_multiple{ImageFilterIndex}.component_3);
    
    VPIO_object = VPIO_object.find_range(VPIO_object.Indexes.Channels{ImageFilterIndex}(1),tmppath);
        
    fprintf("\nRange found \n");
    
    plot_all_gmm_components(gmm_plot_path, sampled_images{ImageFilterIndex},GM_model_properties,GM_model_properties.NumComponents,VPIO_object.Filters.Name{ImageFilterIndex},VPIO_object.ImRange{ImageFilterIndex}(1),VPIO_object.ImRange{ImageFilterIndex}(2));
    
    tEnd_t = toc(tStart_t);
    fprintf('\nPlotting of GMM done for channel %s in  %d hours %d minutes and %f seconds\n',VPIO_object.Filters.Name{ImageFilterIndex}, floor(tEnd_t/3600),floor(rem(tEnd_t,3600)/60), rem(tEnd_t,60));
    
end
tEnd = toc(tStart);
fprintf('Plotting of GMM done in %d hours %d minutes and %f seconds\n', floor(tEnd/3600),floor(rem(tEnd,3600)/60), rem(tEnd,60));