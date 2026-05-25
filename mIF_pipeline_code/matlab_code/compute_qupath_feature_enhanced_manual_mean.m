%Function to compute the qupath feature enhanced
%INPUT
% DAPI_mask: Binary mask for Nuclei/Cell Segmentation by Qupath.
% nuclei_Measurements: measurements in all channels to be used for feature computation
% kit_name: Name of kit to defined the phenotype.
% threshold_list: Automated or manually define threshold in each channel for given kit.
% save_qptiff: Boolean flag to mention if qptiff is to be saved for this image or not.
% save_binary_tif:Boolean flag to mention if individual binary tif mask are to be saved or not.
% qptiff_name: Name of QPTIFF file
% path_to_qptiff: Full path to folder containing QPTIFF file
% slideID: Slide ID for this QPTIFF file
% channel_index_list: List of channel indices which are to be parsed
% channel_names: List of names indices which are to be parsed

%OUTPUT
%total_tissue_area_in_mm: Area of tissue in mm^2
%total_tissue_area_in_pixel: Area of tissue in pixels.
%qupath_feature_enhanced: Phenotype feature in count, density,percentage format. Density is computed as cell/mm^2 according to the kit. 
%nuclei_information: Mean intensity statistics and so on.

% Steps:
% 1) Dilate DAPI image using structuring element disk of size 1 pixel
% 2) Compute cells in each phenotype
% 3) Compute cell count per mm2
% 4) Return the variables.

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function [total_tissue_area_in_mm,total_tissue_area_in_pixel, qupath_feature_enhanced,nuclei_information]= compute_qupath_feature_enhanced_manual_mean(DAPI_mask,nuclei_Measurements,kit_name,threshold_list, save_qptiff,save_binary_tif, qptiff_name,path_to_qptiff,slideID, channel_index_list,channel_names)

    nuclei_information.channel_names =channel_names;
    nuclei_information.kit_name =kit_name;
    nuclei_information.path_to_qptiff = path_to_qptiff;
    nuclei_information.qptiff_name= qptiff_name;
    nuclei_information.channel_index_list = channel_index_list;
    nuclei_information.slideID = slideID;


    dilation_structuring_element = strel('disk',1);
    DAPI_mask_dilated = imdilate(DAPI_mask,dilation_structuring_element);
    total_tissue_area_in_pixel = sum(DAPI_mask_dilated(:));
    total_tissue_area_in_mm  =  (total_tissue_area_in_pixel * (497.25*497.25))/1e12; % Pixel to mm^2 conversion.


    nuclei_information.total_tissue_area_in_mm =total_tissue_area_in_mm;
    nuclei_information.total_tissue_area_in_pixel =total_tissue_area_in_pixel;
    
    
    for channel_index= channel_index_list
        
        mean_data_vector = [nuclei_Measurements{channel_index}.MeanIntensity];
        nuclei_information.nuclei_count = length(mean_data_vector);
        if(nuclei_information.nuclei_count>0)
            x_index = 0:255;
            [f_temp,x_index] = ksdensity(mean_data_vector,x_index);
            hist_temp = histogram(mean_data_vector,'BinWidth',1,'BinLimits',[0 255]);
          
            nuclei_information.density{channel_index} = f_temp;
            nuclei_information.histogram{channel_index} = hist_temp.Values;
            nuclei_information.mean_vector_mean{channel_index} = mean(mean_data_vector);
            nuclei_information.mean_vector_std{channel_index} =  std(mean_data_vector);
            nuclei_information.mean_vector_std_err{channel_index} = nuclei_information.mean_vector_std{channel_index}/sqrt(nuclei_information.nuclei_count);
            nuclei_information.mean_vector_min{channel_index} = min(mean_data_vector);
            nuclei_information.mean_vector_max{channel_index} = max(mean_data_vector);
            nuclei_information.mean_vector_median{channel_index} = median(mean_data_vector);
            nuclei_information.mean_vector_mode{channel_index} = mode(mean_data_vector);
            close all;
        end
    end

    channel_data_2 = [nuclei_Measurements{2}.MeanIntensity];
    channel_data_3 = [nuclei_Measurements{3}.MeanIntensity];
    channel_data_4 = [nuclei_Measurements{4}.MeanIntensity];
    channel_data_5 = [nuclei_Measurements{5}.MeanIntensity];


    tStart_vec=tic;
    index_vector{1} = channel_data_2 >threshold_list(2);
    index_vector{2} = channel_data_3 >threshold_list(3);
    index_vector{3} = channel_data_4 >threshold_list(4);
    index_vector{4} = channel_data_5 >threshold_list(5);


    %Define phenotypes in binary
    %Inclusive single +ve
    phenotype_index{1} = index_vector{1};
    phenotype_index{2} = index_vector{2};
    phenotype_index{3} = index_vector{3};
    phenotype_index{4} = index_vector{4};
    
    %Inclusive double +ve
    phenotype_index{5} = and(index_vector{1},index_vector{2});
    phenotype_index{6} = and(index_vector{1},index_vector{3});
    phenotype_index{7} = and(index_vector{1},index_vector{4});
    phenotype_index{8} = and(index_vector{2},index_vector{3});
    phenotype_index{9} = and(index_vector{2},index_vector{4});
    phenotype_index{10} = and(index_vector{3},index_vector{4});

    %Inclusive triple +ve
    phenotype_index{11} = and(phenotype_index{5},index_vector{3});
    phenotype_index{12} = and(phenotype_index{5},index_vector{4});
    phenotype_index{13} = and(phenotype_index{8},index_vector{4});
    phenotype_index{14} = and(phenotype_index{6},index_vector{4});

    %Quadrauple +ve
    phenotype_index{15} = and(phenotype_index{5},phenotype_index{10});

    %Exclusive single +ve
    phenotype_index{16} = and(phenotype_index{1},~(or(index_vector{2},or(index_vector{3},index_vector{4}))));
    phenotype_index{17} = and(phenotype_index{2},~(or(index_vector{1},or(index_vector{3},index_vector{4}))));
    phenotype_index{18} = and(phenotype_index{3},~(or(index_vector{1},or(index_vector{2},index_vector{4}))));
    phenotype_index{19} = and(phenotype_index{4},~(or(index_vector{1},or(index_vector{2},index_vector{3}))));

    %Exclusive double +ve
    phenotype_index{20} = and(phenotype_index{5},~(or(index_vector{3},index_vector{4})));
    phenotype_index{21} = and(phenotype_index{6},~(or(index_vector{2},index_vector{4})));
    phenotype_index{22} = and(phenotype_index{7},~(or(index_vector{2},index_vector{3})));
    phenotype_index{23} = and(phenotype_index{8},~(or(index_vector{1},index_vector{4})));
    phenotype_index{24} = and(phenotype_index{9},~(or(index_vector{1},index_vector{3})));
    phenotype_index{25} = and(phenotype_index{10},~(or(index_vector{1},index_vector{2})));

    %Exclusive triple +ve
    phenotype_index{26} = and(phenotype_index{11},~(index_vector{4}));
    phenotype_index{27} = and(phenotype_index{12},~(index_vector{3}));
    phenotype_index{28} = and(phenotype_index{13},~(index_vector{1}));
    phenotype_index{29} = and(phenotype_index{14},~(index_vector{2}));

    %All negative cells
    phenotype_index{30} = and(true(size(index_vector{1})),~(or(index_vector{1},(or(index_vector{2},or(index_vector{3},index_vector{4}))))));


    phenotype_count_index =zeros(length(phenotype_index),1);
    for phenotype_iterator=1:length(phenotype_index)
        phenotype_count_index(phenotype_iterator) =sum(phenotype_index{phenotype_iterator});
    end
    phenotype_count_index =phenotype_count_index';


    qupath_feature_density = phenotype_count_index/total_tissue_area_in_mm;
    qupath_feature_percentage = phenotype_count_index/(0.01*(nuclei_information.nuclei_count));
    qupath_feature_enhanced = [phenotype_count_index, qupath_feature_density, qupath_feature_percentage];
   
    nuclei_information.qupath_feature_enhanced  = qupath_feature_enhanced;
    nuclei_information.phenotype_name = get_phenotype_name(kit_name);

    tEnd_vec = toc(tStart_vec);
    fprintf('Time taken for feature computation using index vectors %d hours %d minutes and %2.2f seconds \n', floor(tEnd_vec/3600),floor(rem(tEnd_vec,3600)/60), rem(tEnd_vec,60));
    
    
    % Elaborate feature computation, Save to nuclei_information variable
    tStart_spectrum = tic;
    for phenotype_iterator = 1:length(nuclei_information.phenotype_name)
        if(phenotype_count_index(phenotype_iterator)>0) %Skip if count is 0.
            for channel_index= channel_index_list
                mean_data_vector_all=[nuclei_Measurements{channel_index}.MeanIntensity];
                mean_data_vector = mean_data_vector_all(phenotype_index{phenotype_iterator});
                x_index = 0:255;
                [f_temp,x_index] = ksdensity(mean_data_vector,x_index);
                hist_temp = histogram(mean_data_vector,'BinWidth',1,'BinLimits',[0 255]);
                
                nuclei_information.phenotype{phenotype_iterator}.density{channel_index} = f_temp;
                nuclei_information.phenotype{phenotype_iterator}.histogram{channel_index} = hist_temp.Values;
                nuclei_information.phenotype{phenotype_iterator}.mean_vector_mean{channel_index} = mean(mean_data_vector);
                nuclei_information.phenotype{phenotype_iterator}.mean_vector_std{channel_index} =  std(mean_data_vector);
                nuclei_information.phenotype{phenotype_iterator}.mean_vector_std_err{channel_index} = nuclei_information.phenotype{phenotype_iterator}.mean_vector_std{channel_index}/sqrt(phenotype_count_index(phenotype_iterator));
                nuclei_information.phenotype{phenotype_iterator}.mean_vector_min{channel_index} = min(mean_data_vector);
                nuclei_information.phenotype{phenotype_iterator}.mean_vector_max{channel_index} = max(mean_data_vector);
                nuclei_information.phenotype{phenotype_iterator}.mean_vector_median{channel_index} = median(mean_data_vector);
                nuclei_information.phenotype{phenotype_iterator}.mean_vector_mode{channel_index} = mode(mean_data_vector);
                close all;
            end
        end
    end
    %
    tEnd_vec = toc(tStart_spectrum);
    fprintf('Time taken for distribution spectrum across all phenotypes %d hours %d minutes and %2.2f seconds \n', floor(tEnd_vec/3600),floor(rem(tEnd_vec,3600)/60), rem(tEnd_vec,60));
    
    %Spatial feature
    tStart_spatial =tic;
    
    [Ly,Lx]=size(DAPI_mask);
    DAPI_centroids = double(cat(1,nuclei_Measurements{1}.Centroid)); %
    
    
    switch lower(kit_name)
        case{'pd-l1','pdl1'}
            kit_name_print = 'PD-L1';
            spatial_phenotype_index_list = [16:19,23,25];
        case{'pd-1','pd1'}
            kit_name_print = 'PD-1';
            spatial_phenotype_index_list = [16:21,23,26];
        case{'t-act','tact'}
            kit_name_print = 'T-act';
            spatial_phenotype_index_list = [16:23,26];
    end
    
    spatial_phenotype_count = length(spatial_phenotype_index_list);
    
    radius=800; %Circle with 800 pixel radius. ~400 micron radius
    spatial_phenotype_pair_count=0;
    for spatial_phenotype_index_i =1:spatial_phenotype_count
        phenotype_i_centroid_count = phenotype_count_index(spatial_phenotype_index_list(spatial_phenotype_index_i));
        phenotype_i_centroids = DAPI_centroids(phenotype_index{spatial_phenotype_index_list(spatial_phenotype_index_i)},:);
        phenotype_i_name = nuclei_information.phenotype_name{spatial_phenotype_index_list(spatial_phenotype_index_i)};
        
        if(phenotype_i_centroid_count>0)
            for spatial_phenotype_index_j =1:spatial_phenotype_count
            
                if(spatial_phenotype_index_j~=spatial_phenotype_index_i)
                    phenotype_j_centroid_count = phenotype_count_index(spatial_phenotype_index_list(spatial_phenotype_index_j));
                    phenotype_j_centroids = DAPI_centroids(phenotype_index{spatial_phenotype_index_list(spatial_phenotype_index_j)},:);
                    phenotype_j_name = nuclei_information.phenotype_name{spatial_phenotype_index_list(spatial_phenotype_index_j)};
                    
                    if(phenotype_j_centroid_count>0)
                        
                        spatial_phenotype_pair_count=spatial_phenotype_pair_count+1;
                        
                        phenotype_spatial_pair_distance_metric{spatial_phenotype_pair_count} = compute_pair_wise_distance_metrics(phenotype_i_centroids,phenotype_j_centroids,...
                            phenotype_i_centroid_count,phenotype_j_centroid_count,phenotype_i_name,phenotype_j_name,radius);
                        
                    end
                end
            end
        end
    end %Done for all ultivue phenotypes pairs
    
    nuclei_information.spatial_phenotype_pair_index_count = spatial_phenotype_pair_count;
    nuclei_information.phenotype_spatial_pair_distance_metric = phenotype_spatial_pair_distance_metric;
    
    nuclei_information.spatial_phenotype_index_list = spatial_phenotype_index_list;
    nuclei_information.spatial_phenotype_name_list = nuclei_information.phenotype_name(spatial_phenotype_index_list);
    nuclei_information.spatial_phenotype_count = spatial_phenotype_count;
    
    
    
    tEnd_spatial = toc(tStart_spatial);
    fprintf('Time taken for spatial field computation across all ultivue phenotypes %d hours %d minutes and %2.2f seconds \n', floor(tEnd_spatial/3600),floor(rem(tEnd_spatial,3600)/60), rem(tEnd_spatial,60));
    
  
    
    idx_ultivue = ones(nuclei_information.nuclei_count,1);
    
    non_ultivue_count = nuclei_information.nuclei_count;
    
    
    for spatial_phenotype_index_i =1:spatial_phenotype_count+1
        legend_char{spatial_phenotype_index_i} = 'Not_assigned';
    end    
    
    nf = java.text.DecimalFormat;
    for spatial_phenotype_index_i =1:nuclei_information.spatial_phenotype_count
        phenotype_i_centroid_count = qupath_feature_enhanced(nuclei_information.spatial_phenotype_index_list(spatial_phenotype_index_i));
        if(phenotype_i_centroid_count >0)
            idx_ultivue(phenotype_index{spatial_phenotype_index_list(spatial_phenotype_index_i)}) =spatial_phenotype_index_i+1 ;
            str_count = char(nf.format(phenotype_i_centroid_count));
            legend_char{spatial_phenotype_index_i+1} = strcat(strrep(nuclei_information.phenotype_name{nuclei_information.spatial_phenotype_index_list(spatial_phenotype_index_i)},'_',' '),', Count=',str_count,'; %age=',num2str((100*phenotype_i_centroid_count/nuclei_information.nuclei_count),'%2.2f'));
        end
        non_ultivue_count = non_ultivue_count-phenotype_i_centroid_count;
    end
    if(non_ultivue_count>0)
        
        str_count = char(nf.format(non_ultivue_count));
        legend_char{1} = strcat('Non Ultivue, Count=',str_count,'; %age=',num2str((100*non_ultivue_count/nuclei_information.nuclei_count),'%2.2f'));
    end

    nuclei_information.idx_ultivue=idx_ultivue;    
    
    if(or(save_qptiff,save_binary_tif))
        fprintf('\nFeature computed.\nSaving QPTIFF/Binary phenotype visualization...\n');
        tStart_write = tic;
        fprintf('Initiating  regionprops for PixelIdxList and feature computation ...\n');
        nuclei_Measurements_pixel_list_ID = regionprops(DAPI_mask,DAPI_mask,'PixelIdxList');

        pixel_list_1 = nuclei_Measurements_pixel_list_ID(index_vector{1});
        pixel_list_2 = nuclei_Measurements_pixel_list_ID(index_vector{2});
        pixel_list_3 = nuclei_Measurements_pixel_list_ID(index_vector{3});
        pixel_list_4 = nuclei_Measurements_pixel_list_ID(index_vector{4});

        binary_channels{1} = false(size(DAPI_mask));
        binary_channels{2} = false(size(DAPI_mask));
        binary_channels{3} = false(size(DAPI_mask));
        binary_channels{4} = false(size(DAPI_mask));

        for pixel_iterator=1:length(pixel_list_1)
            list_to_mark = pixel_list_1(pixel_iterator).PixelIdxList;
            binary_channels{1}(list_to_mark) = true;
        end

        for pixel_iterator=1:length(pixel_list_2)
            list_to_mark = pixel_list_2(pixel_iterator).PixelIdxList;
            binary_channels{2}(list_to_mark) = true;
        end

        for pixel_iterator=1:length(pixel_list_3)
            list_to_mark = pixel_list_3(pixel_iterator).PixelIdxList;
            binary_channels{3}(list_to_mark) = true;
        end
        
        for pixel_iterator=1:length(pixel_list_4)
            list_to_mark = pixel_list_4(pixel_iterator).PixelIdxList;
            binary_channels{4}(list_to_mark) = true;
        end

        [phenotype_name,phenotype_binary_mask, phenotype_count] = compute_phenotype_with_masks(DAPI_mask, binary_channels, kit_name);


        tEnd_region_prop = toc(tStart_write);
        fprintf('Time taken by compute_phenotype_with_masks() using mask to compute feature %d hours %d minutes and %2.2f seconds \n', floor(tEnd_region_prop/3600),floor(rem(tEnd_region_prop,3600)/60), rem(tEnd_region_prop,60));



        %Low resolution mask image in TIF
        MASK_low_res = imresize(  phenotype_binary_mask{4},0.25); %panCK_positive
        imwrite(MASK_low_res,[path_to_qptiff filesep 'output' filesep slideID  '_qupath_panCK_positive_phenotype_low_res.tif']);
        if(save_binary_tif)
            switch kit_name

                case{'pd-l1','pdl1'}
                    path_to_binary_tiff = 'F:\OneDrive\IMCB_Prostate_Multiplex_Data\Prostate_S2_PDL1';
                case{'pd-1','pd1'}
                    path_to_binary_tiff = 'F:\OneDrive\IMCB_Prostate_Multiplex_Data\Prostate_S3_PD1';
                case{'t-act','tact'}
                    path_to_binary_tiff = 'F:\OneDrive\IMCB_Prostate_Multiplex_Data\Prostate_S4_Tact';
            end
            path_to_binary_tiff = strcat(path_to_binary_tiff,filesep,slideID); %Slide specific folder
            if(~isfolder(path_to_binary_tiff))
                mkdir(path_to_binary_tiff);
            end

            for phenotype_iterator = 1:length(nuclei_information.phenotype_name)
                output_tif_file_name = [path_to_binary_tiff filesep slideID '_',nuclei_information.phenotype_name{phenotype_iterator},'.tif'];
%                 if(~isfile(output_tif_file_name))
                    fprintf('Writing to Binary TIF:\n %s\n',output_tif_file_name);

                    updated_mask = phenotype_binary_mask{phenotype_iterator};
                    mem = whos('updated_mask');
                    if(mem.bytes>(2^31-1))
                        write_big_tiff(updated_mask,output_tif_file_name,1);
                    else
                        imwrite(updated_mask, output_tif_file_name) ;
                    end

                    clear updated_mask;
%                 end
            end
        end

        if(save_qptiff)
            outputpathname = [path_to_qptiff filesep 'output' filesep slideID '_qupath_phenotype.qptiff'];
            write_QPTIFF_with_phenotype(outputpathname, qptiff_name, phenotype_binary_mask, phenotype_name,kit_name);
        end
        tEnd_write = toc(tStart_write);
        fprintf('Time taken to define phenotype channels %d hours %d minutes and %2.2f seconds \n', floor(tEnd_write/3600),floor(rem(tEnd_write,3600)/60), rem(tEnd_write,60));

    end
    %     case{'apc'}
    %         MarkerList ={'DNA', 'CD11c', 'CD20', 'CD68/CD163','MHC II'};
end