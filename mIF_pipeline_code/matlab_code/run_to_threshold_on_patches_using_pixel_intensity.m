%Script to threshold all channels of Prostate_2 Scan_1 image and use Otsu
%Description/Steps:
% 1) Read image
% 2)  Use VectraPolarisIO.patch_applyfunc_collapsed() and patch_segmenter_using_pixel_intensity_collapsed()
% to threshold the images
% 3) Save binary image mask as QPTIFF using VectraPolarisIO.Gen_2Channel_QPtiff()
% 4) Repeat steps 2 and 3 for all channels.
% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

clc;clear;close all;

path_prefix = 'D:\codes\Multiplex_Ultivue\Prostrate_PD1\prostate20x\Prostate_2\Scan1\';


tStart = tic;
fprintf('Analysing Prostate PDL1 all channels..\n');


% tmppath= [path_prefix filesep 'Channels' filesep  'Prostate_2_DAPI.tif'];

fprintf("Thresholding patches\n\n");
 
imds = imageDatastore(path_prefix, 'FileExtensions','.qptiff');
Filepaths = imds.Files ;
Nimage = numel(Filepaths);

VPIO_object = VectraPolarisIO(Filepaths{1}) ;


VPIO_object.Filters.Markers = VPIO_object.filter2marker('PD-l1',VPIO_object.Filters.Name) ;
tmppath = VPIO_object.createTif(VPIO_object.ImSize) ;
IMPARAM =0;

% load(strcat(path_prefix,'GMM_20_percent_sampled_data_unbiased_with_collpased_channel_max_intensity_threshold_0.mat'), 'GM_model_properties_multiple');

% load(strcat(path_prefix,'GMM_20_percent_sampled_data_unbiased_with_collpased_channel.mat'), 'GM_model_properties_multiple');
for t_thres = 1:30
    fprintf("\nUsing Threshold:%d\n",t_thres);
    parameters.type ='Manual';

    parameters.threshold = t_thres;
    [binary_patch_path,VPIO_object] = VPIO_object.patch_applyfunc_collapsed(tmppath,[256 256],@patch_segmenter_using_pixel_intensity_collapsed,parameters,strcat('Patch_Segmenter_using_pixel_intensity_',num2str(t_thres)));
    fprintf("\nThresholded patches saved to \n%s\n",binary_patch_path);


    for ImageFilterIndex = 1:VPIO_object.Filters.Nchannel

        %     [PatchesPath,VPIO_object] = VPIO_object.patch_generation(VPIO_object.Indexes.Channels{ImageFilterIndex}(1) , tmppath, [256 256],IMPARAM) ;

        %     fprintf("\nPatches saved to \n%s\n",PatchesPath);
        tStart_t = tic;
        fprintf("\nInitiating for channel %s\n",VPIO_object.Filters.Name{ImageFilterIndex});

        [QPpath,VPIO_object] = VPIO_object.Gen_2Channel_QPtiff(VPIO_object.Indexes.Channels{ImageFilterIndex}(1),2,...
                                    VPIO_object.Analysis_path{ImageFilterIndex},...
                                    ImageFilterIndex,...
                                    VPIO_object.Filters.Markers{ImageFilterIndex},...
                                    strcat('_Patch_Segmenter_using_pixel_intensity_',num2str(t_thres)));
        
        fprintf("\nQPTIFF  saved to \n%s\n",QPpath);

        tEnd_t = toc(tStart_t);
        fprintf('\nThresholding done for channel %s in  %d hours %d minutes and %f seconds\n',VPIO_object.Filters.Name{ImageFilterIndex}, floor(tEnd_t/3600),floor(rem(tEnd_t,3600)/60), rem(tEnd_t,60));

    end
	save(strcat(path_prefix,'VPIO_object_information_',num2str(t_thres),'.mat'),'VPIO_object','-v7.3');
end

tEnd = toc(tStart);
fprintf('Thresholding done in %d hours %d minutes and %f seconds\n', floor(tEnd/3600),floor(rem(tEnd,3600)/60), rem(tEnd,60));