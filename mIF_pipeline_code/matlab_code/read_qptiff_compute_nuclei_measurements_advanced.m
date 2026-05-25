%Function to read QPTIFF and do nuclei measurements using DAPI mask
%INPUT
%path_to_qptiff: Path to qptiff
%slideID: slideID
%kit_name: Name of Kit
%DAPI_mask: DAPI mask indication all segmented nuclei.
%background_removal_flag:  Boolean flag to indicate if we want to remove noise or not.
%save_improved_qptiff: Boolean flag to indicate if we want to save improved qptiff.
%function_params: background removal parameters

%OUTPUT:
% nuclei_Measurements: Mean Intensity measurements
% channel_names: Name of channels
% qptiff_name: Full path name of qptiff
% channel_index_list: This list is used for feature computation

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function [nuclei_Measurements,channel_names,qptiff_name,channel_index_list] = read_qptiff_compute_nuclei_measurements_advanced(path_to_qptiff,slideID,kit_name,DAPI_mask,background_removal_flag,save_improved_qptiff,function_params)

    if(~background_removal_flag)
        [nuclei_Measurements,channel_names,qptiff_name,channel_index_list] = read_qptiff_compute_nuclei_measurements(path_to_qptiff,kit_name,DAPI_mask);
    else

        MagnificationIndex =1;
        
        fprintf('Reading QPTIFF with %s kit slideID %s in folder:\n%s\n' , kit_name, slideID, path_to_qptiff);

        imds = imageDatastore(path_to_qptiff,'FileExtensions', {'.qptiff'}) ;
        VPIO = VectraPolarisIO(imds.Files{1}) ;
        VPIO.Filters.Markers = VPIO.filter2marker(kit_name,VPIO.Filters.Name) ;


        qptiff_name =imds.Files{1};
        channel_index_list = 1:VPIO.Filters.Nchannel;
        fprintf('QPTIFF Name  %s\n' , qptiff_name);

        tStart_iter_r = tic;

        %DAPI
        channel_index =1;
        IDX = VPIO.Indexes.Channels{channel_index}(MagnificationIndex);
        channel_names{channel_index} = VPIO.Filters.Markers{channel_index};


        updated_channel_name{channel_index} ='DAPI'; %channel_names{channel_index};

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

        improved_gray_image{channel_index} = gray_channel;

        tmppath = VPIO.createBigTif(VPIO.ImSize) ;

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

            %             Case 3% In memory processing for blocks: Insufficient memory
            %             at 128G
            %             gray_channel = VPIO.read(IDX);
            %             gray_channel_out = remove_background_parallel(gray_channel);

            %
            %             %Case 4: Rolling ball
            %             function_params.type='rolling';
            %             function_params.ballRadius =5; %Default
            %             function_params.smooth=2;
            %             % smooth_radius= 2*ceil(2*smooth)+1;
            %
            %
            %             [AppliedFPath2,VPIO] = VPIO.patch_applyfunc(IDX,tmppath,block_patch_size,@remove_background,function_params,'Background_RemovalRolling');
            %             gray_channel_out2 = imread(AppliedFPath2);

            tEnd_removal = toc(tStart_removal);
            fprintf('Time taken  for background removal in %s channel is %d hours %d minutes and %2.2f seconds.\n', channel_names{channel_index},floor(tEnd_removal/3600),floor(rem(tEnd_removal,3600)/60), rem(tEnd_removal,60));

            tStart_region_prop = tic;
            fprintf('Running regionsprops at channel  %d\n' ,channel_index);
            nuclei_Measurements{channel_index} = regionprops('table',DAPI_mask,gray_channel_out, 'MeanIntensity');

            fprintf('Regionsprops finished.\n');
            tEnd_region_prop = toc(tStart_region_prop);
            fprintf('Time taken  for region props in  %s channel is %d hours %d minutes and %2.2f seconds.\n\n',channel_names{channel_index}, floor(tEnd_region_prop/3600),floor(rem(tEnd_region_prop,3600)/60), rem(tEnd_region_prop,60));

            improved_gray_image{channel_index} = gray_channel_out;

            clear  gray_channel gray_channel_out;
        end



%         channel_index=VPIO.Filters.Nchannel;
%         IDX = VPIO.Indexes.Channels{channel_index}(MagnificationIndex);
%         channel_names{channel_index} = VPIO.Filters.Markers{channel_index};
%         updated_channel_name{channel_index} ='panCK';
%         fprintf('Reading QPTIFF at index: %d for channel id: %d name: %s \n' ,IDX, channel_index,channel_names{channel_index});
%         gray_channel = VPIO.read(IDX);
%         tStart_region_prop_panCK = tic;
%         fprintf('Running regionsprops at channel  %d\n' ,channel_index);
%         nuclei_Measurements{channel_index} = regionprops('table',DAPI_mask,gray_channel, 'MeanIntensity');
%         improved_gray_image{channel_index} = gray_channel;
%         fprintf('Regionsprops finished.\n');
%         tEnd_region_prop_panCK = toc(tStart_region_prop_panCK);
%         fprintf('Time taken  for region props in panCK channel is %d hours %d minutes and %2.2f seconds. \n', floor(tEnd_region_prop_panCK/3600),floor(rem(tEnd_region_prop_panCK,3600)/60), rem(tEnd_region_prop_panCK,60));
%         

        if(save_improved_qptiff)
            if(contains(function_params.type,'tophat'))
                qptiff_suffix = char(strcat(function_params.type,'_',num2str(function_params.disk_radius,'%d')));
            end
            if(contains(function_params.type,'adaptive'))
                qptiff_suffix =  char(strrep(strcat(function_params.type,'_',num2str(function_params.sensitivity,'%1.2f')),'.','_'));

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
        fprintf('Total Time taken  for region props in one image is %d hours %d minutes and %2.2f seconds.\n', floor(tEnd_iter_r/3600),floor(rem(tEnd_iter_r,3600)/60), rem(tEnd_iter_r,60));        
    end
end