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


function     plot_and_compare_all_ultivue_detections(index_vector_merged,DAPI_mask,nuclei_Measurements_pixel_list_ID_DAPI, idx_list,name_list,file_name_list, kit_name, path_to_qptiff,slideID,half_block_width_list,output_name)

    tStart = tic;
    
    if(length(index_vector_merged)>9)
        error('This function is for Ultivue phenotypes (Exclusive) only. index_vector_merged needs to be computed using idx_ultivue variable. \n');
    end

    switch lower(kit_name)
        case {'pdl1','pd-l1'}
            kit_name_print = 'PD-L1';
            spatial_phenotype_index_list = [16:19,23,25];
        case {'pd1','pd-1'}
            kit_name_print = 'PD-1';
            spatial_phenotype_index_list = [16:21,23,26];
        case {'tact','t-act'}
            kit_name_print = 'T-act';
            spatial_phenotype_index_list = [16:23,26];
    end

    phenotype_name = get_phenotype_name(kit_name);


    [Ly,Lx]=size(DAPI_mask);
    output_folder = strcat(path_to_qptiff,filesep,output_name,filesep);
    MagnificationIndex =1;
    fprintf('Reading QPTIFF with %s kit in folder:\n%s\n' , kit_name, path_to_qptiff);
    imds = imageDatastore(path_to_qptiff,'FileExtensions', {'.qptiff'}) ;
    VPIO = VectraPolarisIO(imds.Files{1}) ;
    VPIO.Filters.Markers = VPIO.filter2marker(kit_name,VPIO.Filters.Name) ;

    path_to_qptiff_tophat = strcat(path_to_qptiff,filesep,'output',filesep);

    imds_tophat = imageDatastore(path_to_qptiff_tophat,'FileExtensions', {'.qptiff'}) ;
    for index_t = 1:length(imds_tophat.Files)
        if(contains(imds_tophat.Files{index_t},'qupath_improved_tophat_27'))
            VPIO_tophat = VectraPolarisIO(imds_tophat.Files{index_t}) ;
            break;
        end
    end
    VPIO_tophat.Filters.Markers = VPIO.filter2marker(kit_name,VPIO.Filters.Name) ;


    qptiff_name =imds.Files{1};
    qptiff_name_tophat =imds_tophat.Files{index_t};

    fprintf('QPTIFF Name\n%s and\n%s\n' , qptiff_name,qptiff_name_tophat);

    %     DAPI
    IDX_dapi = VPIO.Indexes.Channels{1}(MagnificationIndex);

    [channel_color_dapi,dapi_color_name] = get_channel_color(1);

    fprintf('Reading QPTIFF at index: %d for channel id: 1 name: %s Color: %d %d %d, %s \n' ,IDX_dapi, 'DAPI',channel_color_dapi(1),channel_color_dapi(2),channel_color_dapi(3),dapi_color_name);

    gray_channel{1} = VPIO.read(IDX_dapi);
    dapi_channel = gray_channel{1};


    for channel_index = 2:5
        IDX = VPIO.Indexes.Channels{channel_index}(MagnificationIndex);
        IDX_tophat = VPIO_tophat.Indexes.Channels{channel_index}(MagnificationIndex);
        channel_name = VPIO.Filters.Markers{channel_index};

        [channel_color,color_name]= get_channel_color(channel_index);

        fprintf('Reading QPTIFF at index: %d and %d for channel id: %d name: %s  Color: %d %d %d, %s \n' ,IDX, IDX_tophat, channel_index,channel_name,channel_color(1),channel_color(2),channel_color(3),color_name);

        gray_channel{channel_index} = VPIO.read(IDX);
        gray_channel{channel_index+4} = VPIO_tophat.read(IDX_tophat);
    end

    tEnd = toc(tStart);
    tt = memory;
    fprintf('Time taken to read all channels: %s,  Memory (GB) used:%1.2f \n',convert_tic_to_time(tEnd),tt.MemUsedMATLAB/(1024^3));
    clear channel_index;



    for phenotype_index=2:length(index_vector_merged)+1
        tStart_iter_r = tic;

        phen_name =phenotype_name{spatial_phenotype_index_list(phenotype_index-1)};
        centroid_index= index_vector_merged{phenotype_index-1};
        if(sum(centroid_index(:))>0)
            nuclei_Measurements_pixel_list_ID = nuclei_Measurements_pixel_list_ID_DAPI(index_vector_merged{phenotype_index-1});

            if(~isempty(nuclei_Measurements_pixel_list_ID))
                %                 sampled_nuclei_Measurements =nuclei_Measurements_pixel_list_ID;
                sampled_binary = false([Ly,Lx]);

                for pixel_iterator=1:length(nuclei_Measurements_pixel_list_ID)
                    list_to_mark = nuclei_Measurements_pixel_list_ID(pixel_iterator).PixelIdxList;
                    sampled_binary(list_to_mark) = true;
                end

                nuclei_Measurements_centroid = regionprops(sampled_binary,sampled_binary,'Centroid');
                centroid_count_size = length(nuclei_Measurements_centroid);
                centroid_count = centroid_count_size(1);
                centroids = double(cat(1,nuclei_Measurements_centroid.Centroid)); %
                fprintf('Saving to: %s, to \n %s\n',phen_name,output_folder);
                if(~isfolder(output_folder))
                    mkdir(output_folder);
                end
                close all;


                for idx =1:length(idx_list)
                    binary_mask = false([Ly,Lx]);
                    binary_mask_list{idx} =binary_mask;
                    X = idx_list{idx}.idx_ultivue;
                    temp  = (X==phenotype_index);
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

                    for half_block_width = half_block_width_list
                        if(half_block_width<30)
                            error('Block width=%d. It should be at least 60.\n',2*half_block_width);
                        end

                        x_min = max(1,j_x-half_block_width);
                        x_max = min(Lx,j_x+half_block_width-1);
                        y_min = max(1,i_y-half_block_width);
                        y_max = min(Ly,i_y+half_block_width-1);

                        dapi_gray = dapi_channel(y_min:y_max,x_min:x_max); %This is cropping in a way
                        dapi_binary = DAPI_mask(y_min:y_max,x_min:x_max); %This is cropping in a way




                        %                     gray_block = gray_channel(y_min:y_max,x_min:x_max); %This is cropping in a way
                        gray_block_1 = uint8(zeros(size(dapi_gray)));
                        gray_block_2 =  uint8(zeros(size(dapi_gray)));
                        gray_block_3 =  uint8(zeros(size(dapi_gray)));
                        gray_block_4 = uint8(zeros(size(dapi_gray)));

                        gray_block_tophat_1 = uint8(zeros(size(dapi_gray)));
                        gray_block_tophat_2 =  uint8(zeros(size(dapi_gray)));
                        gray_block_tophat_3 =  uint8(zeros(size(dapi_gray)));
                        gray_block_tophat_4 =  uint8(zeros(size(dapi_gray)));

                        %Now defining the gray channels
                        num_channel = phenotype_index>5; %Double/Triple/Quad +ve
                        merged_channel_list = [];
                        %Given Channels if single channel
                        if(~num_channel)
                            %                         channel_index = phenotype_index-1;
                            gray_temp = gray_channel{phenotype_index};
                            gray_temp_tophat = gray_channel{phenotype_index+4};
                            switch phenotype_index
                                case 2 %Channel 2
                                    gray_block_1 = gray_temp (y_min:y_max,x_min:x_max); %This is cropping in a way
                                    gray_block_tophat_1 = gray_temp_tophat (y_min:y_max,x_min:x_max); %This is cropping in a way
                                case 3 %Channel 3
                                    gray_block_2 = gray_temp (y_min:y_max,x_min:x_max); %This is cropping in a way
                                    gray_block_tophat_2 = gray_temp_tophat (y_min:y_max,x_min:x_max); %This is cropping in a way
                                case 4 %Channel 4
                                    gray_block_3 = gray_temp (y_min:y_max,x_min:x_max); %This is cropping in a way
                                    gray_block_tophat_3 = gray_temp_tophat (y_min:y_max,x_min:x_max); %This is cropping in a way
                                case 5 %Channel 5
                                    gray_block_4 = gray_temp (y_min:y_max,x_min:x_max); %This is cropping in a way
                                    gray_block_tophat_4 = gray_temp_tophat (y_min:y_max,x_min:x_max); %This is cropping in a way
                            end
                            merged_channel_list = [merged_channel_list;phenotype_index];

                        else
                            %define  channels according to phenotype
                            switch lower(kit_name)
                                case {'pdl1','pd-l1'}
                                    %                                 kit_name_print = 'PD-L1';
                                    %                                 spatial_phenotype_index_list = [16:19,23,25];
                                    switch phenotype_index
                                        case 6 %23 channel 3 and channel 4 CD68_PDL1_positive_Exclusive_Pro_Tumor_Macrophage
                                            gray_temp = gray_channel{3};
                                            gray_block_2 = gray_temp (y_min:y_max,x_min:x_max); %This is cropping in a way
                                            gray_temp = gray_channel{4};
                                            gray_block_3 = gray_temp (y_min:y_max,x_min:x_max); %This is cropping in a way

                                            gray_temp = gray_channel{3+4};
                                            gray_block_tophat_2 = gray_temp (y_min:y_max,x_min:x_max); %This is cropping in a way
                                            gray_temp = gray_channel{4+4};
                                            gray_block_tophat_3 = gray_temp (y_min:y_max,x_min:x_max); %This is cropping in a way
                                            merged_channel_list = [merged_channel_list;3;4];

                                        case 7 %25  channel 4 and channel 5 PDL1_panCK_positive_Exclusive_Immune_Evading_Carcinoma
                                            gray_temp = gray_channel{4};
                                            gray_block_3 = gray_temp (y_min:y_max,x_min:x_max); %This is cropping in a way
                                            gray_temp = gray_channel{5};
                                            gray_block_4 = gray_temp (y_min:y_max,x_min:x_max); %This is cropping in a way

                                            gray_temp = gray_channel{4+4};
                                            gray_block_tophat_3 = gray_temp (y_min:y_max,x_min:x_max); %This is cropping in a way
                                            gray_temp = gray_channel{5+4};
                                            gray_block_tophat_4 = gray_temp (y_min:y_max,x_min:x_max); %This is cropping in a way
                                            merged_channel_list = [merged_channel_list;4;5];

                                    end

                                case {'pd1','pd-1'}
                                    %                                 kit_name_print = 'PD-1';
                                    %                                 spatial_phenotype_index_list = [16:21,23,26];
                                    switch phenotype_index
                                        case 6 %20  channel 2 and channel 3 CD45RO_PD1_positive_Exclusive_Exhausted_Memory_Cell
                                            gray_temp = gray_channel{2};
                                            gray_block_1 = gray_temp (y_min:y_max,x_min:x_max); %This is cropping in a way
                                            gray_temp = gray_channel{3};
                                            gray_block_2 = gray_temp (y_min:y_max,x_min:x_max); %This is cropping in a way


                                            gray_temp = gray_channel{2+4};
                                            gray_block_tophat_1 = gray_temp (y_min:y_max,x_min:x_max); %This is cropping in a way
                                            gray_temp = gray_channel{3+4};
                                            gray_block_tophat_2 = gray_temp (y_min:y_max,x_min:x_max); %This is cropping in a way
                                            merged_channel_list = [merged_channel_list;2;3];

                                        case 7 %21    channel 2 and channel 4 CD45RO_CD3_positive_Exclusive_Memory_T_Cell
                                            gray_temp = gray_channel{2};
                                            gray_block_1 = gray_temp (y_min:y_max,x_min:x_max); %This is cropping in a way
                                            gray_temp = gray_channel{4};
                                            gray_block_3 = gray_temp (y_min:y_max,x_min:x_max); %This is cropping in a way

                                            gray_temp = gray_channel{2+4};
                                            gray_block_tophat_1 = gray_temp (y_min:y_max,x_min:x_max); %This is cropping in a way
                                            gray_temp = gray_channel{4+4};
                                            gray_block_tophat_3 = gray_temp (y_min:y_max,x_min:x_max); %This is cropping in a way
                                            merged_channel_list = [merged_channel_list;2;4];

                                        case 8 %23 channel 3 and channel 4 PD1_CD3_positive_Exclusive_Exhausted_T_Cell
                                            gray_temp = gray_channel{3};
                                            gray_block_2 = gray_temp (y_min:y_max,x_min:x_max); %This is cropping in a way
                                            gray_temp = gray_channel{4};
                                            gray_block_3 = gray_temp (y_min:y_max,x_min:x_max); %This is cropping in a way

                                            gray_temp = gray_channel{3+4};
                                            gray_block_tophat_2 = gray_temp (y_min:y_max,x_min:x_max); %This is cropping in a way
                                            gray_temp = gray_channel{4+4};
                                            gray_block_tophat_3 = gray_temp (y_min:y_max,x_min:x_max); %This is cropping in a way
                                            merged_channel_list = [merged_channel_list;3;4];

                                        case 9 %26 channel 2 and channel 3 and channel 4 CD45RO_PD1_CD3_positive_Exclusive_Exhausted_Memory_T_Cell
                                            gray_temp = gray_channel{2};
                                            gray_block_1 = gray_temp (y_min:y_max,x_min:x_max); %This is cropping in a way
                                            gray_temp = gray_channel{3};
                                            gray_block_2 = gray_temp (y_min:y_max,x_min:x_max); %This is cropping in a way
                                            gray_temp = gray_channel{4};
                                            gray_block_3 = gray_temp (y_min:y_max,x_min:x_max); %This is cropping in a way

                                            gray_temp = gray_channel{2+4};
                                            gray_block_tophat_1 = gray_temp (y_min:y_max,x_min:x_max); %This is cropping in a way
                                            gray_temp = gray_channel{3+4};
                                            gray_block_tophat_2 = gray_temp (y_min:y_max,x_min:x_max); %This is cropping in a way
                                            gray_temp = gray_channel{4+4};
                                            gray_block_tophat_3 = gray_temp (y_min:y_max,x_min:x_max); %This is cropping in a way

                                            merged_channel_list = [merged_channel_list;2;3;4];
                                    end

                                case {'tact','t-act'}
                                    %                                 kit_name_print = 'T-act';
                                    %                                 spatial_phenotype_index_list = [16:23,26];
                                    switch phenotype_index
                                        case 6 %20 channel 2 and channel 3 Ki67_GranzymeB_positive_Exclusive_Activated_Cytotoxic_Lymphocyte
                                            gray_temp = gray_channel{2};
                                            gray_block_1 = gray_temp (y_min:y_max,x_min:x_max); %This is cropping in a way
                                            gray_temp = gray_channel{3};
                                            gray_block_2 = gray_temp (y_min:y_max,x_min:x_max); %This is cropping in a way

                                            gray_temp = gray_channel{2+4};
                                            gray_block_tophat_1 = gray_temp (y_min:y_max,x_min:x_max); %This is cropping in a way
                                            gray_temp = gray_channel{3+4};
                                            gray_block_tophat_2 = gray_temp (y_min:y_max,x_min:x_max); %This is cropping in a way
                                            merged_channel_list = [merged_channel_list;2;3];

                                        case 7 %21  channel 2 and channel 4 Ki67_CD3_positive_Exclusive_Activated_T_Cell
                                            gray_temp = gray_channel{2};
                                            gray_block_1 = gray_temp (y_min:y_max,x_min:x_max); %This is cropping in a way
                                            gray_temp = gray_channel{4};
                                            gray_block_3 = gray_temp (y_min:y_max,x_min:x_max); %This is cropping in a way

                                            gray_temp = gray_channel{2+4};
                                            gray_block_tophat_1 = gray_temp (y_min:y_max,x_min:x_max); %This is cropping in a way
                                            gray_temp = gray_channel{4+4};
                                            gray_block_tophat_3 = gray_temp (y_min:y_max,x_min:x_max); %This is cropping in a way
                                            merged_channel_list = [merged_channel_list;2;4];

                                        case 8 %22  channel 2 and channel 5 Ki67_panCK_positive_Exclusive_Proliferative_Tumor_Index
                                            gray_temp = gray_channel{2};
                                            gray_block_1 = gray_temp (y_min:y_max,x_min:x_max); %This is cropping in a way
                                            gray_temp = gray_channel{5};
                                            gray_block_4 = gray_temp (y_min:y_max,x_min:x_max); %This is cropping in a way

                                            gray_temp = gray_channel{2+4};
                                            gray_block_tophat_1 = gray_temp (y_min:y_max,x_min:x_max); %This is cropping in a way
                                            gray_temp = gray_channel{5+4};
                                            gray_block_tophat_4 = gray_temp (y_min:y_max,x_min:x_max); %This is cropping in a way
                                            merged_channel_list = [merged_channel_list;2;5];

                                        case 9 %23 channel 3 and channel 4 GranzymeB_CD3_positive_Exclusive_Cytotoxic_T_Cell
                                            gray_temp = gray_channel{3};
                                            gray_block_2 = gray_temp (y_min:y_max,x_min:x_max); %This is cropping in a way
                                            gray_temp = gray_channel{4};
                                            gray_block_3 = gray_temp (y_min:y_max,x_min:x_max); %This is cropping in a way

                                            gray_temp = gray_channel{3+4};
                                            gray_block_tophat_2 = gray_temp (y_min:y_max,x_min:x_max); %This is cropping in a way
                                            gray_temp = gray_channel{4+4};
                                            gray_block_tophat_3 = gray_temp (y_min:y_max,x_min:x_max); %This is cropping in a way
                                            merged_channel_list = [merged_channel_list;3;4];

                                        case 10 %26  channel 2 and channel 3 and channel 4 Ki67_GranzymeB_CD3_positive_Exclusive_Activated_Cytotoxic_T_Cell
                                            gray_temp = gray_channel{2};
                                            gray_block_1 = gray_temp (y_min:y_max,x_min:x_max); %This is cropping in a way
                                            gray_temp = gray_channel{3};
                                            gray_block_2 = gray_temp (y_min:y_max,x_min:x_max); %This is cropping in a way
                                            gray_temp = gray_channel{4};
                                            gray_block_3 = gray_temp (y_min:y_max,x_min:x_max); %This is cropping in a way
                                            
                                            gray_temp = gray_channel{2+4};
                                            gray_block_tophat_1 = gray_temp (y_min:y_max,x_min:x_max); %This is cropping in a way
                                            gray_temp = gray_channel{3+4};
                                            gray_block_tophat_2 = gray_temp (y_min:y_max,x_min:x_max); %This is cropping in a way
                                            gray_temp = gray_channel{4+4};
                                            gray_block_tophat_3 = gray_temp (y_min:y_max,x_min:x_max); %This is cropping in a way

                                            merged_channel_list = [merged_channel_list;2;3;4];
                                    end
                            end
                            clear gray_temp;
                        end

                        for idx =1:length(idx_list)

                            switch(file_name_list{idx})
                                case {'manual_gmm' ,'moments'}
                                    gray_block_list_1{idx}=gray_block_1;
                                    gray_block_list_2{idx}=gray_block_2;
                                    gray_block_list_3{idx}=gray_block_3;
                                    gray_block_list_4{idx}=gray_block_4;

                                case {'top_hat_27_moments','top_hat_27_moments_tri_first_non_zero','top_hat_27_mu_3sigma','top_hat_27_mu_3sigma_moderate','top_hat_27_rosin_non_zero','top_hat_27_mu_3sigma_strong'}
                                    gray_block_list_1{idx}=gray_block_tophat_1;
                                    gray_block_list_2{idx}=gray_block_tophat_2;
                                    gray_block_list_3{idx}=gray_block_tophat_3;
                                    gray_block_list_4{idx}=gray_block_tophat_4;

                            end
                            binary_mask_t = binary_mask_list{idx};
                            binary_block = binary_mask_t(y_min:y_max,x_min:x_max); %This is cropping in a way
                            binary_block_list{idx} = binary_block;
                            clear binary_mask_t binary_block

                        end
                        merged_channel_list = uint8(merged_channel_list);
                        save_all_detections_multiple (output_folder, slideID, phen_name,dapi_gray,dapi_binary,gray_block_list_1,gray_block_list_2,gray_block_list_3,gray_block_list_4,binary_block_list,name_list,file_name_list,merged_channel_list,i_y, j_x);
                        clear gray_block_list_1 gray_block_list_2 gray_block_list_3 gray_block_list_4 binary_block_list
                    end
                end
            end
        end
        tEnd_iter_r = toc(tStart_iter_r);
        fprintf('Total Time taken  for region props in one image is %d hours %d minutes and %2.2f seconds for slides. \n', floor(tEnd_iter_r/3600),floor(rem(tEnd_iter_r,3600)/60), rem(tEnd_iter_r,60));
    end
end