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

function [tissue_Measurements,channel_names,qptiff_name,channel_index_list] = read_qptiff_compute_tissue_measurements_blur(path_to_qptiff,slideID,kit_name,Tissue_mask,function_params,save_improved_qptiff)

    MagnificationIndex =1;
    fprintf('Reading QPTIFF with %s kit in folder:\n%s\n' , kit_name, path_to_qptiff);
    imds = imageDatastore(path_to_qptiff,'FileExtensions', {'.qptiff'}) ;
    qptiff_name =imds.Files{1};
    
    
    VPIO = VectraPolarisIO(qptiff_name) ;
    VPIO.Filters.Markers = VPIO.filter2marker(kit_name,VPIO.Filters.Name) ;
    channel_index_list = 1:VPIO.Filters.Nchannel;
    fprintf('QPTIFF Name  %s\n' , qptiff_name);
    
    tStart_iter_r = tic;
    clear     channel_names  tissue_Measurements
    
    channel_index=1;
    
    IDX = VPIO.Indexes.Channels{channel_index}(MagnificationIndex);
    channel_names{channel_index} = VPIO.Filters.Markers{channel_index};
    
    fprintf('Reading QPTIFF at index: %d for channel id: %d name: %s \n' ,IDX, channel_index,channel_names{channel_index});
    
    gray_channel = VPIO.read(IDX);
    
    improved_gray_image{channel_index} = gray_channel;
    updated_channel_name{channel_index} = channel_names{channel_index};
    
    
    tmppath = VPIO.createBigTif(VPIO.ImSize) ;
    
    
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
    
    

    fprintf('Getting threshold curve information finished.\n');
    tEnd_region_prop = toc(tStart_region_prop);
    fprintf('Time taken  for  get threshold curve in one channel is %s \n', convert_tic_to_time(tEnd_region_prop));

    for channel_index=2:VPIO.Filters.Nchannel   
    
    
        IDX = VPIO.Indexes.Channels{channel_index}(MagnificationIndex);
        channel_names{channel_index} = VPIO.Filters.Markers{channel_index};
    
        fprintf('Reading QPTIFF at index: %d for channel id: %d name: %s \n' ,IDX, channel_index,channel_names{channel_index});
    
        tStart_removal = tic;
        %
        %             Case 1: Adaptive thresholding
        %             gray_channel = VPIO.read(IDX);
        %             gray_channel_out = remove_background(gray_channel); %Ideal
        %
        %             Case 2 % File IO for blocks: can be a bit slow
    
        block_patch_size = [1024 1024] ; %By LG
        %             [Ly,Lx]=size(DAPI_mask);
        %             block_patch_size= bestblk([Ly Lx]);
    
    
        %             [AppliedFPath,VPIO] = VPIO.patch_applyfunc(IDX,tmppath,block_patch_size,@remove_background,function_params,'Background_Removal_Top_Hat');
        %             gray_channel_out = imread(AppliedFPath);
    
    
    
        if(contains(function_params.type,'tophat'))
            gray_channel_out = VPIO.patch_applyfunc_image(IDX,tmppath,block_patch_size,@remove_background,function_params,'Background_Removal_Top_Hat');
            updated_channel_name{channel_index} = char(strcat(channel_names{channel_index},32,function_params.type,'_',num2str(function_params.disk_radius,'%d')));
        end
        if(contains(function_params.type,'adaptive'))
            %                 function_params.type='adaptive';
            %                 function_params.sensitivity=sensitivity;
            %                 function_params.smooth=2;
            gray_channel_out = VPIO.patch_applyfunc_image(IDX,tmppath,block_patch_size,@remove_background,function_params,'Background_Removal_Adaptive');
            updated_channel_name{channel_index} = char(strrep(strcat(channel_names{channel_index},32,function_params.type,'_',num2str(function_params.sensitivity,'%1.2f')),'.','_'));
        end
    
        if(contains(function_params.type,'gaussian'))
            %                 function_params.type='adaptive';
            %                 function_params.sensitivity=sensitivity;
            %                 function_params.smooth=2;
            gray_channel_out = VPIO.patch_applyfunc_image(IDX,tmppath,block_patch_size,@remove_background,function_params,'Background_Removal_Gaussian');
            updated_channel_name{channel_index} = char(strcat(channel_names{channel_index},32,function_params.type,'_',num2str(function_params.smooth,'%d')));
        end
    
    
    
        tEnd_removal = toc(tStart_removal);
        fprintf('Time taken  for background removal in %s channel is %d hours %d minutes and %2.2f seconds.\n', channel_names{channel_index},floor(tEnd_removal/3600),floor(rem(tEnd_removal,3600)/60), rem(tEnd_removal,60));
    
        improved_gray_image{channel_index} = gray_channel_out;
    
    
    
        tStart_region_prop = tic;
        fprintf('Getting threshold curve information  %d\n' ,channel_index);
    
        masked_gray = gray_channel_out(Tissue_mask);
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
        fprintf('Time taken  for  get threshold curve in one channel is %s \n', convert_tic_to_time(tEnd_region_prop));
    end
    
    if(save_improved_qptiff)
        if(contains(function_params.type,'tophat'))
            qptiff_suffix = char(strcat(function_params.type,'_',num2str(function_params.disk_radius,'%d')));
        end
        if(contains(function_params.type,'adaptive'))
            qptiff_suffix =  char(strrep(strcat(function_params.type,'_',num2str(function_params.sensitivity,'%1.2f')),'.','_'));
    
        end
        if(contains(function_params.type,'gaussian'))
            qptiff_suffix = char(strcat(function_params.type,'_',num2str(function_params.smooth,'%d')));
        end
    
        outputpathname = [path_to_qptiff filesep 'output' filesep slideID '_qupath_improved_',qptiff_suffix,'.qptiff'];
    
        tStart_save_qptiff = tic;
        fprintf('Savig qptiff to %s.\n',outputpathname);
    
        write_QPTIFF_after_background_removal(outputpathname, qptiff_name, improved_gray_image, updated_channel_name, kit_name);
    
        tEnd_save_qptiff = toc(tStart_save_qptiff);
        fprintf('Time taken  to save improved qptiff is %d hours %d minutes and %2.2f seconds. \n', floor(tEnd_save_qptiff/3600),floor(rem(tEnd_save_qptiff,3600)/60), rem(tEnd_save_qptiff,60));
    
    end
    clear improved_gray_image updated_channel_name   gray_channel gray_channel_out;
    
    
    tEnd_iter_r = toc(tStart_iter_r);
    fprintf('Total Time taken  for region props in one image is %s \n', convert_tic_to_time(tEnd_iter_r));
    clear  gray_channel;
end
