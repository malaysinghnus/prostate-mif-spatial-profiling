% Function to sample ROI around single channel phenotype detections and
% compare multiple thresholding methods across  consistent ROI
% INPUT
% DAPI_mask: Nuclei segmentation
% channel_index: FL channel Index
% nuclei_Measurements_pixel_list_ID_DAPI: pixelIDList for marking nuclei DAPI
% nuclei_Measurements_pixel_list_ID: pixelIDList for marking nuclei merged  detections
% idx_list: idx for phenotype detections
% name_list: name of threshodling method
% file_name_list: file name for threshodling method in saving
% kit_name: Name of Kit
% phen_name: Phenotype name
% path_to_qptiff: Path to QPTIFF file
% slideID: Slide ID
% sample_count:  Number of ROI to be sampled inside WSI
% half_block_width: half width of block
% output_name: Name of QC folder
% threshold_type: Type of automated thresholding method
%
% OUTPUT
% Plot and images are saved according to path_to_qptiff

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020


function     sample_and_compare_single_detections_multiple(DAPI_mask,channel_index, nuclei_Measurements_pixel_list_ID_DAPI, nuclei_Measurements_pixel_list_ID, idx_list,name_list,file_name_list, kit_name, phen_name,path_to_qptiff,slideID,sample_count,half_block_width,output_name)

    if(~isempty(nuclei_Measurements_pixel_list_ID))
        [Ly,Lx]=size(DAPI_mask);
        output_folder = strcat(path_to_qptiff,filesep,output_name,filesep);
        MagnificationIndex =1;
        fprintf('Reading QPTIFF with %s kit in folder:\n%s\n' , kit_name, path_to_qptiff);
        imds = imageDatastore(path_to_qptiff,'FileExtensions', {'.qptiff'}) ;
        VPIO = VectraPolarisIO(imds.Files{1}) ;
        VPIO.Filters.Markers = VPIO.filter2marker(kit_name,VPIO.Filters.Name) ;


        qptiff_name =imds.Files{1};

        fprintf('QPTIFF Name  %s\n' , qptiff_name);

        tStart_iter_r = tic;


        %     DAPI
        IDX_dapi = VPIO.Indexes.Channels{1}(MagnificationIndex);

        [channel_color_dapi,dapi_color_name] = get_channel_color(1);

        fprintf('Reading QPTIFF at index: %d for channel id: 1 name: %s Color: %d %d %d, %s \n' ,IDX_dapi, 'DAPI',channel_color_dapi(1),channel_color_dapi(2),channel_color_dapi(3),dapi_color_name);

        dapi_channel = VPIO.read(IDX_dapi);


        %Given Channel


        %     channel_index=channel_index_list(spatial_phenotype_index);

        IDX = VPIO.Indexes.Channels{channel_index}(MagnificationIndex);
        channel_name = VPIO.Filters.Markers{channel_index};

        [channel_color,color_name]= get_channel_color(channel_index);

        fprintf('Reading QPTIFF at index: %d for channel id: %d name: %s phenotype_name: %s, Color: %d %d %d, %s \n' ,IDX, channel_index,channel_name,phen_name,channel_color(1),channel_color(2),channel_color(3),color_name);

        gray_channel = VPIO.read(IDX);


        tStart_region_prop = tic;
        fprintf('Sampling regionsprops data at channel  %d\n' ,channel_index);


        %     nuclei_Measurements_pixel_list_ID = regionprops(binary_channel,binary_channel,'PixelIdxList');
        random_stream_generator = RandStream('mlfg6331_64');
        if(length(nuclei_Measurements_pixel_list_ID)>sample_count)
            sampled_nuclei_Measurements =datasample(random_stream_generator,nuclei_Measurements_pixel_list_ID ,sample_count,'Replace',false);
        else
            sampled_nuclei_Measurements =nuclei_Measurements_pixel_list_ID;
        end
        %         sampled_nuclei_Measurements = nuclei_Measurements_pixel_list_ID(sampled_index_vector);

        sampled_binary = false([Ly,Lx]);

        fprintf('Regionsprops finished.\n');
        tEnd_region_prop = toc(tStart_region_prop);
        fprintf('Time taken  for region props in one channel is %d hours %d minutes and %2.2f seconds for slides. \n', floor(tEnd_region_prop/3600),floor(rem(tEnd_region_prop,3600)/60), rem(tEnd_region_prop,60));



        for pixel_iterator=1:length(sampled_nuclei_Measurements)
            list_to_mark = sampled_nuclei_Measurements(pixel_iterator).PixelIdxList;
            sampled_binary(list_to_mark) = true;
        end





        nuclei_Measurements_centroid = regionprops(sampled_binary,sampled_binary,'Centroid');
        centroid_count_size = length(nuclei_Measurements_centroid);
        centroid_count = centroid_count_size(1);
        centroids = double(cat(1,nuclei_Measurements_centroid.Centroid)); %
        fprintf('Saving to:\n %s\n',output_folder);
        if(~isfolder(output_folder))
            mkdir(output_folder);
        end
        close all;


        for idx =1:length(idx_list)
            binary_mask = false([Ly,Lx]);
            binary_mask_list{idx} =binary_mask;
            X = idx_list{idx}.idx_ultivue;
            temp  = (X==channel_index);
            pixel_list  = nuclei_Measurements_pixel_list_ID_DAPI(temp);
            for pixel_iterator=1:length(pixel_list)
                list_to_mark = pixel_list(pixel_iterator).PixelIdxList;
                binary_mask(list_to_mark) = true;
            end
            binary_mask_list{idx} =binary_mask;
            clear binary_mask;
        end

        for block_index = 1:centroid_count  %length(centroids)

            i_y =int64(centroids(block_index,2));
            j_x = int64(centroids(block_index,1));

            x_min = max(1,j_x-half_block_width);
            x_max = min(Lx,j_x+half_block_width);
            y_min = max(1,i_y-half_block_width);
            y_max = min(Ly,i_y+half_block_width);

            dapi_block = dapi_channel(y_min:y_max,x_min:x_max); %This is cropping in a way
            gray_block = gray_channel(y_min:y_max,x_min:x_max); %This is cropping in a way
            dapi_binary = DAPI_mask(y_min:y_max,x_min:x_max); %This is cropping in a way
            for idx =1:length(idx_list)

                switch(file_name_list{idx})
                    case {'manual_gmm' ,'moments'}
                        gray_block_list{idx}=gray_block;


                    case {'top_hat_27_moments','top_hat_27_moments_tri_first_non_zero','top_hat_27_mu_3sigma','top_hat_27_mu_3sigma_moderate','top_hat_27_rosin_non_zero','top_hat_27_mu_3sigma_strong'}
                        function_params.type='tophat';
                        function_params.disk_radius=27;
                        function_params.smooth=2;
                        gray_block_list{idx} = remove_background(gray_block,function_params);


                        %Don't use following cases from 20210211

                    case 'local_adaptive_0_5_moments'
                        function_params.type='adaptive';
                        function_params.sensitivity=0.5;
                        function_params.smooth=2;
                        gray_block_list{idx} = remove_background(gray_block,function_params);

                    case 'local_adaptive_0_2_moments'
                        function_params.type='adaptive';
                        function_params.sensitivity=0.2;
                        function_params.smooth=2;
                        gray_block_list{idx} = remove_background(gray_block,function_params);


                    case 'top_hat_21_moments'
                        function_params.type='tophat';
                        function_params.disk_radius=21;
                        function_params.smooth=0;
                        if(channel_index<5) %we dont do for panCK
                            gray_block_list{idx} = remove_background(gray_block,function_params);
                        else
                            gray_block_list{idx}=gray_block;
                        end

                    case 'top_hat_31_moments'
                        function_params.type='tophat';
                        function_params.disk_radius=31;
                        function_params.smooth=0;
                        if(channel_index<5) %we dont do for panCK
                            gray_block_list{idx} = remove_background(gray_block,function_params);
                        else
                            gray_block_list{idx}=gray_block;
                        end

                    case 'top_hat_25_moments'
                        function_params.type='tophat';
                        function_params.disk_radius=25;
                        function_params.smooth=2;
                        if(channel_index<5) %we dont do for panCK
                            gray_block_list{idx} = remove_background(gray_block,function_params);
                        else
                            gray_block_list{idx}=gray_block;
                        end




                end
                binary_mask_t = binary_mask_list{idx};
                binary_block = binary_mask_t(y_min:y_max,x_min:x_max); %This is cropping in a way
                binary_block_list{idx} = binary_block;
                clear binary_mask_t binary_block

            end

            save_single_detections_multiple (output_folder, slideID,channel_name, phen_name,channel_color_dapi,channel_color,dapi_block,dapi_binary,gray_block_list,binary_block_list,name_list,file_name_list,block_index);

        end

        tEnd_iter_r = toc(tStart_iter_r);
        fprintf('Total Time taken  for region props in one image is %d hours %d minutes and %2.2f seconds for slides. \n', floor(tEnd_iter_r/3600),floor(rem(tEnd_iter_r,3600)/60), rem(tEnd_iter_r,60));
        clear  gray_channel dapi_channel
    end
end