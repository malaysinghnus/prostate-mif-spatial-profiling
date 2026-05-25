%Script to sample pixels and train GM model PDFs for all channels of Prostate_2 Scan_1 image
%We are decomposing the data into 2/3/4 distributions.
%Unbiased sampling
% Description/Steps:
% 1) Read the QPTiff file to create VPIO object
% 2) Sample 20% pixels inside each block using patch_sampler((). Sampled pixels from each block is saved into individual mat files
% 3) Merge sampled pixels into one vector
% 4) train GMM in 2/3/4 components using the single vector
% 5) Repeat Steps 2 to 4 for all channels.
% 6) Save the trained GMM models 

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


% tstart = tic;
% let s work on the all channels  for example:
for ImageFilterIndex = 1:VPIO_object.Filters.Nchannel
    parameters.fraction = 0.2;
    [Somepath,VPIO_object] = VPIO_object.patch_applyfunc(VPIO_object.Indexes.Channels{ImageFilterIndex}(1),tmppath,[256 256],@patch_sampler,parameters,'Patch_Sampler');
end


tEnd = toc(tStart);
fprintf('Sampling done in %d hours %d minutes and %f seconds\n', floor(tEnd/3600),floor(rem(tEnd,3600)/60), rem(tEnd,60));


gmm_plot_path=strcat(path_prefix,'gmm_plots_20_percent_unbiased\');
mkdir(gmm_plot_path);
for ImageFilterIndex = 1:VPIO_object.Filters.Nchannel
    sampled_images{ImageFilterIndex} = [];
    
    sampled_mat_path = VPIO_object.Analysis_path{ImageFilterIndex};
    sampled_mat_path = strsplit(sampled_mat_path,filesep) ;
    sampled_mat_path = sampled_mat_path(1:(length(sampled_mat_path)-1)); %Removing file name in the path. we just need folder information
    sampled_mat_path = join(sampled_mat_path,filesep);
    sampled_mat_path = sampled_mat_path{1};
    FolderList= dir(sampled_mat_path);
    %Merging the sampled pixels
    fprintf("Merging mat files\n");
    for i= 4:length(FolderList) %Only mat files
        
        if(mod(i,1000)==0)
            fprintf("At Channel %s  i=%d/%d\n",VPIO_object.Filters.Name{ImageFilterIndex},i,length(FolderList));
            tEndt = toc(tStart);
            fprintf('Time elapsed: %d hours %d minutes and %2.2f seconds\n', floor(tEndt/3600),floor(rem(tEndt,3600)/60), rem(tEndt,60));
        end
        
        file = string(FolderList(i).name);
        
        full_file_path = strcat(sampled_mat_path,'\',file);
        
        load(full_file_path,'sampled_image');
        
        sampled_images{ImageFilterIndex}= [sampled_images{ImageFilterIndex};sampled_image(:)];
        
    end
    
    sampled_images{ImageFilterIndex} = double(sampled_images{ImageFilterIndex});
    
    save(strcat(path_prefix,'GMM_20_percent_sampled_data_unbiased.mat'),...
        'sampled_images' ,'-v7.3');
    
    
    load(strcat(path_prefix,'GMM_20_percent_sampled_data_unbiased.mat'),...
        'sampled_images');
    
    %     tStart = tic;
    
    fprintf('Loaded the sampled pixels. Saving plots to:\n%s...\n\n',gmm_plot_path);    
    
    GM_model_properties_multiple{ImageFilterIndex}.component_2 = plot_gaussian_mixture_models_second_stage(gmm_plot_path,sampled_images{ImageFilterIndex},2,VPIO_object.Filters.Name{ImageFilterIndex} ,0,255);
    GM_model_properties_multiple{ImageFilterIndex}.component_3 = plot_gaussian_mixture_models_second_stage(gmm_plot_path,sampled_images{ImageFilterIndex},3,VPIO_object.Filters.Name{ImageFilterIndex} ,0,255);
    GM_model_properties_multiple{ImageFilterIndex}.component_4 = plot_gaussian_mixture_models_second_stage(gmm_plot_path,sampled_images{ImageFilterIndex},4,VPIO_object.Filters.Name{ImageFilterIndex} ,0,255);
    
    tEnd = toc(tStart);
    
    fprintf('Time elapsed: %d hours %d minutes and %2.2f seconds\nSaving all models...\n', floor(tEnd/3600),floor(rem(tEnd,3600)/60), rem(tEnd,60));
    
    save(strcat(path_prefix,'GMM_20_percent_sampled_data_unbiased.mat'),...
        'GM_model_properties_multiple',...
        'sampled_images','-v7.3');
end

tEnd = toc(tStart);

fprintf('Time elapsed: %d hours %d minutes and %2.2f seconds\nSaving all models...\n', floor(tEnd/3600),floor(rem(tEnd,3600)/60), rem(tEnd,60));

save(strcat(path_prefix,'GMM_20_percent_sampled_data_unbiased.mat'),...
    'GM_model_properties_multiple',...
    'sampled_images','-v7.3');
%
tEnd = toc(tStart);
%
fprintf('Total time elapsed: %d hours %d minutes and %2.2f seconds\n', floor(tEnd/3600),floor(rem(tEnd,3600)/60), rem(tEnd,60));