%Script to  threshold (preliminary method by LG) the Prostate_2 Scan_1  slide image with block process.
%Description/Steps:
% 1) Read image
% 2)  Use VectraPolarisIO.patch_applyfunc() and improcfuncdummy() 
% 3) Save binary image mask as QPTIFF using VectraPolarisIO.Gen_2Channel_QPtiff()

% All rights reserved, Laurent Gole and Malay Singh, A*STAR, IMCB-CMPL 2020
clc;clear;close all;

tStart = tic;
fprintf('Thresholding Prostate PDL1 DAPI..\n');


path_prefix = 'D:\codes\Multiplex_Ultivue\Prostrate_PD1\prostate20x\Prostate_2\Scan1\';
% 
% load('D:\codes\Multiplex_Ultivue\Prostrate_PD1\prostate20x\Prostate_2\Scan1\DAPI_GMM_20_percent_sampled_data_unbiased.mat',...
%     'GM_model_properties_DAPI_multiple');



imds = imageDatastore(path_prefix, 'FileExtensions','.qptiff');
Filepaths = imds.Files ;
Nimage = numel(Filepaths);

t1 = tic  ;
VPIO_object = VectraPolarisIO(Filepaths{1}) ;


VPIO_object.Filters.Markers = VPIO_object.filter2marker('PD-l1',VPIO_object.Filters.Name) ;
tmppath = VPIO_object.createTif(VPIO_object.ImSize) ;
IMPARAM =0;

% tmppath= [path_prefix filesep 'Channels' filesep  'Prostate_2_DAPI.tif'];


%
%
% [PatchesPath,~] = VPIO_object.patch_generation(VPIO_object.Indexes.Channels{1}(1) , tmppath, [256 256],IMPARAM) ;

%
% fprintf("Thresholding patches\n\n");
% % path_patch = [path_prefix  'Patches'] ;
% path_patch_results = [path_prefix  'Results'] ;
% mkdir(path_patch_results);
% SlideID ='Prostate_2';
% output_path= [path_patch_results filesep 'Prostate_2_DAPI_segmented.tif'];
%
%
% fun_patch_segmenter_GMM = @(bs) patch_segmenter_GMM(bs,tmppath,1,path_patch_results,SlideID,GM_model_properties_DAPI_multiple.component_3) ;
% blockproc(tmppath,[256 256],fun_patch_segmenter_GMM,'BorderSize',[0 0],...
%     'Useparallel',true,'DisplayWaitbar',true,'Destination',output_path);
%

tstart = tic;
% let s work on the all channels  for example:
for c_index = 1:VPIO_object.Filters.Nchannel
    
    % try estimate global threshold ?
    tic
    % read the downsized 4 image and get the otsu trheshold globally.
    IMLOW = VPIO_object.read(VPIO_object.Indexes.Channels{c_index}(4));
    IMPARAM = graythresh(IMLOW) ;
    toc
    tic
    [Somepath,VPIO] = VPIO_object.patch_applyfunc(VPIO_object.Indexes.Channels{c_index}(1),tmppath,[1024 1024],@improcfuncdummy,'global','dummyFhandleTest');
    toc
    
    tic
    [QPpath,obj] = VPIO_object.Gen_2Channel_QPtiff(VPIO_object.Indexes.Channels{c_index}(1),2,VPIO_object.Analysis_path{c_index},c_index,VPIO_object.Filters.Markers{c_index});
    toc
    
end

tEnd = toc(tStart);

fprintf('Total time elapsed: %d hours %d minutes and %2.2f seconds\n', floor(tEnd/3600),floor(rem(tEnd,3600)/60), rem(tEnd,60));