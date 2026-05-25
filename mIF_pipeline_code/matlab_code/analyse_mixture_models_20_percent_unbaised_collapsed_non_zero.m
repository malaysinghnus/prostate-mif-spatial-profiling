%Script to sample pixels and train GM model PDFs for all channels of Prostate_2 Scan_1 image
%We are decomposing the data into 2/3/4 distributions.
%Unbiased sampling
% Description/Steps:
% 1) Read the QPTiff file to create VPIO object
% 2) Collapse all channels to define tissue region
% 3) Sample 20% pixels inside each block which is also tissue (as  identified in step 2). Sampled pixels from each block is saved into individual mat files according to channel
% 4) Merge sampled pixels into one vector
% 5) train GMM in 2/3/4 components using the single vector
% 6) Repeat Steps 3 to 5 for all channels.
% 7) Save the trained GMM models


%
% 0. Read the 5 channels together in block_proc()
% 1. Sum OR Average the 5 channels into Image_collapsed
% 2. Define a threshold  for noise using OTSU just remove lowest k% signal
% 3.  For each channel
%     3a. Read channel and Im age_collapsed inside block
%     3b. Sample the pixels which are above the threshold.
%     3c. Save the sampled pixels into .mat file
%     3d. Train GMM for 2/3/4
%     3e. Save GMM
% 4. Save the GMM and sampled pixels into .mat file.
% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

clc;clear;close all;

 path_prefix = 'D:\codes\Multiplex_Ultivue\Prostrate_PD1\prostate20x\Prostate_2\Scan1\';
 

tStart = tic;
fprintf('Analysing Prostate PDL1 all channels..\n');


% tmppath= [path_prefix filesep 'Channels' filesep  'Prostate_2_DAPI.tif'];

fprintf("Sampling patches\n\n");
% % path_patch = [path_prefix  'Patches'] ;
% path_to_save = [path_prefix  'Patches_sampled'] ;
% mkdir(path_to_save);
SlideID ='Prostate_2';


imds = imageDatastore(path_prefix, 'FileExtensions','.qptiff');
Filepaths = imds.Files ;
Nimage = numel(Filepaths);

% t1 = tic  ;
VPIO_object = VectraPolarisIO(Filepaths{1}) ;


VPIO_object.Filters.Markers = VPIO_object.filter2marker('PD-l1',VPIO_object.Filters.Name) ;
tmppath = VPIO_object.createTif(VPIO_object.ImSize) ;
IMPARAM =0;
%
%
% % tstart = tic;
% % let s work on the all channels  for example:
% for ImageFilterIndex = 1:VPIO_object.Filters.Nchannel
%     parameters.fraction = 0.2;
%     [Somepath,VPIO_object] = VPIO_object.patch_applyfunc(VPIO_object.Indexes.Channels{ImageFilterIndex}(1),tmppath,[256 256],@patch_sampler,parameters,'Patch_Sampler');
% end
ImageFilterIndex_List=[1,2,3,4,5];
fraction= 0.2;
VPIO_object = VPIO_object.collapsed_patch_sampler_non_zero(ImageFilterIndex_List, tmppath, [256 256],fraction) ;

fprintf("\nCollapsed patches saved to \n%s\n",VPIO_object.Tchannel_Path );

tEnd = toc(tStart);
fprintf('Sampling done in %d hours %d minutes and %f seconds\n', floor(tEnd/3600),floor(rem(tEnd,3600)/60), rem(tEnd,60));

% gmm_plot_path=strcat(path_prefix,'gmm_plots_20_percent_unbiased_with_collpased_channel_max_intensity_threshold_0\');

gmm_plot_path=strcat(path_prefix,'gmm_plots_20_percent_unbiased_with_collpased_channel_non_zero\');
mkdir(gmm_plot_path);
% for ImageFilterIndex = 1:VPIO_object.Filters.Nchannel
%      sampled_images{ImageFilterIndex} = [];
     sampled_images = [];
    
%     sampled_mat_path =     [VPIO_object.Analysis_path{ImageFilterIndex} filesep];
     sampled_mat_path= VPIO_object.Tchannel_Path ;
    %     sampled_mat_path = strsplit(sampled_mat_path,filesep) ;
    %     sampled_mat_path = sampled_mat_path(1:(length(sampled_mat_path)-1)); %Removing file name in the path. we just need folder information
    %     sampled_mat_path = join(sampled_mat_path,filesep);
    %      sampled_mat_path = sampled_mat_path{1};
    FolderList= dir([sampled_mat_path '*.mat']);
    %Merging the sampled pixels
    fprintf("Merging mat files\n");
    for i= 4:length(FolderList) %Only mat files
        
        if(mod(i,1000)==0)
            fprintf("At i=%d/%d\n",i,length(FolderList));
            tEndt = toc(tStart);
            fprintf('Time elapsed: %d hours %d minutes and %2.2f seconds\n', floor(tEndt/3600),floor(rem(tEndt,3600)/60), rem(tEndt,60));
        end
        
        file = string(FolderList(i).name);
        
        full_file_path = strcat(sampled_mat_path,'\',file);
        
        load(full_file_path,'sampled_image');        
%         sampled_images{ImageFilterIndex}= [sampled_images{ImageFilterIndex};sampled_image(:)];        
        sampled_images= [sampled_images;sampled_image(:)];        
        
    end
    
%     sampled_images{ImageFilterIndex} = double(sampled_images{ImageFilterIndex});
    sampled_images = double(sampled_images);
% %     
%     save(strcat(path_prefix,'GMM_20_percent_sampled_data_unbiased_with_collpased_channel_max_intensity_threshold_0.mat'),...
%         'sampled_images' ,'-v7.3');
    
    save(strcat(path_prefix,'GMM_20_percent_sampled_data_unbiased_with_collpased_channel_non_zero.mat'),...
        'sampled_images' ,'-v7.3');
% %     
% %     
%     load(strcat(path_prefix,'GMM_20_percent_sampled_data_unbiased_with_collpased_channel_non_zero.mat'),...
%         'sampled_images');
%     fprintf('Loaded the sampled pixels. Saving plots to:\n%s...\n\n',gmm_plot_path);
%         tStart = tic;
    
    fprintf('Training GMM using sampled pixels. Saving plots to:\n%s...\n\n',gmm_plot_path);
    
%     GM_model_properties_multiple{ImageFilterIndex}.component_2 = plot_gaussian_mixture_models_second_stage(gmm_plot_path,sampled_images{ImageFilterIndex},2,VPIO_object.Filters.Name{ImageFilterIndex} ,0,255);
%     GM_model_properties_multiple{ImageFilterIndex}.component_3 = plot_gaussian_mixture_models_second_stage(gmm_plot_path,sampled_images{ImageFilterIndex},3,VPIO_object.Filters.Name{ImageFilterIndex} ,0,255);
%     GM_model_properties_multiple{ImageFilterIndex}.component_4 = plot_gaussian_mixture_models_second_stage(gmm_plot_path,sampled_images{ImageFilterIndex},4,VPIO_object.Filters.Name{ImageFilterIndex} ,0,255);
%     

    GM_model_properties_multiple.component_2 = plot_gaussian_mixture_models_second_stage(gmm_plot_path,sampled_images,2,'Collapsed non zero',0,max(sampled_images));
    GM_model_properties_multiple.component_3 = plot_gaussian_mixture_models_second_stage(gmm_plot_path,sampled_images,3,'Collapsed non zero' ,0,max(sampled_images));
    GM_model_properties_multiple.component_4 = plot_gaussian_mixture_models_second_stage(gmm_plot_path,sampled_images,4,'Collapsed non zero' ,0,max(sampled_images));
    
    tEnd = toc(tStart);
    
    fprintf('Time elapsed: %d hours %d minutes and %2.2f seconds\nSaving all models...\n', floor(tEnd/3600),floor(rem(tEnd,3600)/60), rem(tEnd,60));
%     
%     save(strcat(path_prefix,'GMM_20_percent_sampled_data_unbiased_with_collpased_channel_max_intensity_threshold_0.mat'),...
%         'GM_model_properties_multiple',...
%         'sampled_images','-v7.3');
%     
    
%     save(strcat(path_prefix,'GMM_20_percent_sampled_data_unbiased_with_collpased_channel_max_intensity_threshold_2.mat'),...
%         'GM_model_properties_multiple',...
%         'sampled_images','-v7.3');
% % end

tEnd = toc(tStart);

fprintf('Time elapsed: %d hours %d minutes and %2.2f seconds\nSaving all models...\n', floor(tEnd/3600),floor(rem(tEnd,3600)/60), rem(tEnd,60));

% save(strcat(path_prefix,'GMM_20_percent_sampled_data_unbiased_with_collpased_channel_max_intensity_threshold_0.mat'),...
%     'GM_model_properties_multiple',...
%     'sampled_images','-v7.3');

save(strcat(path_prefix,'GMM_20_percent_sampled_data_unbiased_with_collpased_channel_non_zero.mat'),...
    'GM_model_properties_multiple',...
    'sampled_images','-v7.3');


%
tEnd = toc(tStart);
%
fprintf('Total time elapsed: %d hours %d minutes and %2.2f seconds\n', floor(tEnd/3600),floor(rem(tEnd,3600)/60), rem(tEnd,60));