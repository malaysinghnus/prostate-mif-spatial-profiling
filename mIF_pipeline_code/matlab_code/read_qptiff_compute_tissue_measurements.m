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

function [tissue_Measurements,channel_names,qptiff_name,channel_index_list] = read_qptiff_compute_tissue_measurements(path_to_qptiff,kit_name,Tissue_mask)

    MagnificationIndex =1;
    if(~contains(path_to_qptiff,'.qptiff'))
        fprintf('Reading QPTIFF with %s kit in folder:\n%s\n' , kit_name, path_to_qptiff);
        imds = imageDatastore(path_to_qptiff,'FileExtensions', {'.qptiff'}) ;        
        qptiff_name =imds.Files{1};
    else
        fprintf('Reading QPTIFF with %s kit :\n%s\n' , kit_name, path_to_qptiff);
        qptiff_name=path_to_qptiff;
    end

    VPIO = VectraPolarisIO(qptiff_name) ;
    VPIO.Filters.Markers = VPIO.filter2marker(kit_name,VPIO.Filters.Name) ;       
    channel_index_list = 1:VPIO.Filters.Nchannel;
    fprintf('QPTIFF Name  %s\n' , qptiff_name);
    
    tStart_iter_r = tic;
    clear     channel_names  tissue_Measurements
    for channel_index=1:VPIO.Filters.Nchannel
    
        IDX = VPIO.Indexes.Channels{channel_index}(MagnificationIndex);
        channel_names{channel_index} = VPIO.Filters.Markers{channel_index};
    
        fprintf('Reading QPTIFF at index: %d for channel id: %d name: %s \n' ,IDX, channel_index,channel_names{channel_index});
    
        gray_channel = VPIO.read(IDX);
    
        tStart_region_prop = tic;
        fprintf('Getting threshold curve information  %d\n' ,channel_index);
        
        masked_gray = gray_channel(Tissue_mask);
        %         close all;
        %         figure(1); imshow(gray_channel); title('FL')
        %         figure(2); imshow(Tissue_mask); title('Tissue Mask')
        %         figure(3); imshow(masked_gray); title('Masked FL')
        %         close all;
    
        threshold_list =[];
        pixel_count_list =[];
        for threshold_t = [0:255]    
            pixel_count = sum(masked_gray>threshold_t);
            threshold_list = [threshold_list,threshold_t];
            pixel_count_list = [pixel_count_list,pixel_count];
        end
        threshold_list=squeeze(threshold_list');
        pixel_count_list=squeeze(pixel_count_list');
        clear T;
        T = table(threshold_list,pixel_count_list);
        newNames = ["Threshold","Tissue_Pixel_Count"];
        T = renamevars(T,1:width(T),newNames);
    
        tissue_Measurements{channel_index} =  T ;
    
        clear T;
        fprintf('Getting threshold curve information finished.\n');
        tEnd_region_prop = toc(tStart_region_prop);
        fprintf('Time taken  for  get threshold curver in one channel is %s \n', convert_tic_to_time(tEnd_region_prop));
    end
    tEnd_iter_r = toc(tStart_iter_r);
    fprintf('Total Time taken  for region props in one image is %s \n', convert_tic_to_time(tEnd_iter_r));
    clear  gray_channel;
end
