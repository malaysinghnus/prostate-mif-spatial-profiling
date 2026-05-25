%Example SCRIPTS for VECTRA POLARIS IO CLASS, EXAMPLE of HOW TO USE


clear all
close all
clc

% DEFINE PATH TO ONE IMAGE QPTIFF:
P = 'D:\DATA\Vectrapolaris\Scan2';
imds = imageDatastore(P, 'FileExtensions','.qptiff');
Filepaths = imds.Files ;
Nimage = numel(Filepaths);


%% Instanciate the QPtif image Adapter class object:
tic
VPIO = VectraPolarisIO(Filepaths{1}) ;
disp(['VPIO Class instanciation: ' num2str(toc) ' seconds'])
tic
%% create a template tif for the blockprocs functions:
tmppath = VPIO.createTif(VPIO.ImSize) ;
disp(['template Tif for Blockproc functions creation: ' num2str(toc) ' seconds'])


%% extract a specific channel
% Note: all VPIO blockproc functions shld be applied only on 1st Highest Resolution image
tic
Index_of_channel_of_Interest = 1 ; % DAPI channel
VPIO.parextract(VPIO.Indexes.Channels{Index_of_channel_of_Interest}(1),tmppath)
disp(['High Res channel extraction: ' num2str(toc) ' seconds'])



%% split tiles of 1 channel :
tic
% if IMPARAM == 0 then all tiles are extracted
% here we define IMPARAM based on lower resolution( 1/8th) (full image OtsuThreshold level)
IMLOW = VPIO.read(VPIO.Indexes.Channels{Index_of_channel_of_Interest}(4));
IMPARAM = graythresh(IMLOW) + 0.5;
%IMPARAM =   0.4094 ;
Gen_Patch_Size = [256 256] ;
[PatchesPath,~] = VPIO.patch_generation(VPIO.Indexes.Channels{Index_of_channel_of_Interest}(1) , tmppath, Gen_Patch_Size,IMPARAM) ;

disp(['Patch Extraction of ' num2str(numel(dir([PatchesPath filesep '*.tif'])))...
    ' tiles of size: [' num2str(Gen_Patch_Size) '] took: ' num2str(toc) ' seconds'])

% Note: all VPIO blockproc functions shld be applied only on 1st Highest Resolution image


%% Stitch the splitted tiles back together
tic
[patchpath,~] = VPIO.patch_stitcher(VPIO.Indexes.Channels{Index_of_channel_of_Interest}(1) ,tmppath,Gen_Patch_Size);
disp(['Patch Stitching of ' num2str(numel(dir([PatchesPath filesep '*.tif'])))...
    ' tiles of size: [' num2str(Gen_Patch_Size) '] took: ' num2str(toc) ' seconds'])




%% save as QPTIFF:
tic
[QPpath,obj] = VPIO.Gen_2Channel_QPtiff(VPIO.Indexes.Channels{Index_of_channel_of_Interest}(1),2,patchpath,CIndex,VPIO.Filters.Markers{Index_of_channel_of_Interest});
disp(['Combining 2 channels into a New QPTiff file took: ' num2str(toc) ' seconds'])








tstart = tic;
%% EXAMPLE ALL CHANNELS PROCESSING:
for CIndex = 1:VPIO.Filters.Nchannel
    tic
    Apply_Patch_Size = [1024 1024] ;
    [AppliedFPath,VPIO] = VPIO.patch_applyfunc(VPIO.Indexes.Channels{CIndex}(1),tmppath,Apply_Patch_Size,@improcfuncdummy,'global','FhandleTest');
    disp(['Applying a custom defined function by patches of size [' num2str(Apply_Patch_Size) '] took: ' num2str(toc) ' seconds'])
    
    
    tic
    [QPpath,obj] = VPIO.Gen_2Channel_QPtiff(VPIO.Indexes.Channels{Index_of_channel_of_Interest}(1),2,VPIO.Analysis_path{CIndex},CIndex,VPIO.Filters.Markers{Index_of_channel_of_Interest});
    disp(['Combining 2 channels into a New QPTiff file took: ' num2str(toc) ' seconds'])
    
    
end

tend = toc(tstart);

disp(['Custom apply and output QPtiff for all channels took:' num2str(tend) ' seconds'])