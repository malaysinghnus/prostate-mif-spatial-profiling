%Function to read QPTIFF and do nuclei measurements using DAPI mask
%INPUT
%path_to_qptiff: Path to qptiff
%kit_name: Name of Kit
%DAPI_mask: DAPI mask indication all segmented nuclei.

%OUTPUT:
% nuclei_Measurements: Mean Intensity measurements
% channel_names: Name of channels
% qptiff_name: Full path name of qptiff
% channel_index_list: This list is used for feature computation

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function [nuclei_Measurements,channel_names,qptiff_name,channel_index_list] = read_qptiff_compute_nuclei_measurements(path_to_qptiff,kit_name,DAPI_mask)

    MagnificationIndex =1;
    fprintf('Reading QPTIFF with %s kit in folder:\n%s\n' , kit_name, path_to_qptiff);
    imds = imageDatastore(path_to_qptiff,'FileExtensions', {'.qptiff'}) ;
    VPIO = VectraPolarisIO(imds.Files{1}) ;
    VPIO.Filters.Markers = VPIO.filter2marker(kit_name,VPIO.Filters.Name) ;
    
    
    qptiff_name =imds.Files{1};
    channel_index_list = 1:VPIO.Filters.Nchannel;       
    fprintf('QPTIFF Name  %s\n' , qptiff_name);
    
    tStart_iter_r = tic;
    channel_index =1; %DAPI
    IDX = VPIO.Indexes.Channels{channel_index}(MagnificationIndex);
    channel_names{channel_index} = VPIO.Filters.Markers{channel_index};
    fprintf('Reading QPTIFF at index: %d for channel id: %d name: %s \n' ,IDX, channel_index,channel_names{channel_index});
    gray_channel = VPIO.read(IDX);
    tStart_region_prop = tic;
    fprintf('Running regionsprops at channel  %d\n' ,channel_index);
    nuclei_Measurements{channel_index} = regionprops('table',DAPI_mask,gray_channel, 'MeanIntensity','Area','Centroid');

    list_temp = [nuclei_Measurements{channel_index}.MeanIntensity];
    nuclei_count  = length(list_temp);
    fprintf('Regionsprops finished: #Num_nuclei:%d\n',nuclei_count);    
    tEnd_region_prop = toc(tStart_region_prop);
    fprintf('Time taken  for region props in DAPI channel is %d hours %d minutes and %2.2f seconds for slides. \n', floor(tEnd_region_prop/3600),floor(rem(tEnd_region_prop,3600)/60), rem(tEnd_region_prop,60));



    for channel_index=2:VPIO.Filters.Nchannel
        
        IDX = VPIO.Indexes.Channels{channel_index}(MagnificationIndex);
        channel_names{channel_index} = VPIO.Filters.Markers{channel_index};

        fprintf('Reading QPTIFF at index: %d for channel id: %d name: %s \n' ,IDX, channel_index,channel_names{channel_index});

        gray_channel = VPIO.read(IDX);
        %gray_channel_gpu  = gpuArray(gray_channel);

        tStart_region_prop = tic;
        fprintf('Running regionsprops at channel  %d\n' ,channel_index);
        nuclei_Measurements{channel_index} = regionprops('table',DAPI_mask,gray_channel, 'MeanIntensity');

        fprintf('Regionsprops finished.\n');
        tEnd_region_prop = toc(tStart_region_prop);
        fprintf('Time taken  for region props in one channel is %d hours %d minutes and %2.2f seconds for slides. \n', floor(tEnd_region_prop/3600),floor(rem(tEnd_region_prop,3600)/60), rem(tEnd_region_prop,60));
    end
    tEnd_iter_r = toc(tStart_iter_r);
    fprintf('Total Time taken  for region props in one image is %d hours %d minutes and %2.2f seconds for slides. \n', floor(tEnd_iter_r/3600),floor(rem(tEnd_iter_r,3600)/60), rem(tEnd_iter_r,60));
    clear  gray_channel;
end
