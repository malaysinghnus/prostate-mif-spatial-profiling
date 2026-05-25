%Test Script to do background removal in the FL channels along with consistent visualization.


% 1) First Batch 1 and 2
% 2) Batch 3

% Possible solution include
% Entropy
% Energy
% Gradient
% Gaussian Blur
% Normalization
% Correlation removal
% PCA
% XCA

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020
clear all; close all; clc;


sample_count =10;
half_block_width=300;
batch_id = 2;
min_index=3;



tStart = tic;

[root_folder,folder_path,out_folder_path_watershed,out_folder_path_combined,max_index] = define_all_paths(batch_id);



path_list = dir(folder_path);
save_qptiff = false;
save_binary_tif = false;
save_dbscan_plot = false;

pattern = ["1023_17","3703_16","P9662_C14","11366_18","P7775_A17","960_18",...
    "13921_17","17070_18","P8460_C18","24797_17_A13","3815_16_A8","P8845_A15","11868_14","14666_14","17045_08","9789_18","11257_14_A13","P8886_A10","P9595_A19",...
    "P8720_A11","P7715_A18","P7884_A16","P8842_A27","P9501_A19","P9568_A9","P9758_C11"];


if(~isempty(pattern))
    path_list_table = struct2table(path_list);
    name_list = table2array(path_list_table(1:end,1));
    all_index = 1:length(path_list);
    index_list =  all_index(contains(name_list(:),pattern));
    % ind = index_list >146;
    % index_list = index_list(ind);
    max_index = max(index_list);
else
    index_list =min_index:max_index;
end


% for threshold_s= ["otsu","moments","max_entropy"]
threshold_s= "moments";
threshold_type = char(threshold_s);
for index= index_list  %min_index:max_index  %length(path_list)    index_list
    infolder_from_qupath = strcat(path_list(index).folder,filesep,path_list(index).name);
    
    if(isfolder(infolder_from_qupath))
        
        tStart_iter = tic;
        
        outfolder_watershed = strcat(out_folder_path_watershed,filesep,path_list(index).name);
        outfolder_tile_combined=strcat(out_folder_path_combined,filesep,path_list(index).name);
        
        fprintf('In Folder :  %s  index=%d/%d\n', infolder_from_qupath,index,min(max_index,length(path_list)));
        fprintf('Out Watershed Folder :  %s \n',outfolder_watershed);
        fprintf('Out Combined Folder :  %s \n',outfolder_tile_combined);
        
        [threshold_list,kit_name,qptiff_folder_path] = define_threshold_and_path(outfolder_tile_combined,root_folder,batch_id);
        
        path_to_qptiff = strcat(qptiff_folder_path, path_list(index).name,filesep);
        slideID = path_list(index).name;
        
        fprintf("QPTIFF: %s\nSlide: %s\n",path_to_qptiff,slideID);
        
        DAPI_mask =  watershed_and_combination(path_to_qptiff,slideID,infolder_from_qupath, outfolder_watershed, outfolder_tile_combined);
        
        measurement_mat_file_name = [path_to_qptiff slideID '_nuclei_measurements_20191231.mat'];
        
        if(isfile(measurement_mat_file_name))
            tStart_load = tic;
            fprintf('Loading Nuclei Measurements from:\n%s\n',measurement_mat_file_name);
            
            
            load(measurement_mat_file_name, 'nuclei_Measurements','channel_names','qptiff_name','kit_name','channel_index_list');
            tEnd_load= toc(tStart_load);
            
            if(~isfile(qptiff_name)) % When we have run the measureements generation code at some other computer
                %To sanity check the qptiff_name
                imds = imageDatastore(path_to_qptiff,'FileExtensions', {'.qptiff'}) ;
                qptiff_name =imds.Files{1};
                clear imds;
            end
            fprintf('Time taken to load nuclei measurements  %d hours %d minutes and %2.2f seconds\n', floor(tEnd_load/3600),floor(rem(tEnd_load,3600)/60), rem(tEnd_load,60));
            
        else
            fprintf('Reading QPTIFF for Nuclei Measurements\n');
            
            [nuclei_Measurements,channel_names,qptiff_name,channel_index_list] = read_qptiff_compute_nuclei_measurements(path_to_qptiff,kit_name,DAPI_mask);
            
            tStart_save = tic;
            fprintf('Saving Nuclei Measurements\n');
            %                 output_mat_file_name = [path_to_qptiff slideID '_nuclei_measurements_20191231.mat'];
            save(measurement_mat_file_name, 'nuclei_Measurements','channel_names','qptiff_name','kit_name','channel_index_list','-v7.3');
            
            tEnd_save= toc(tStart_save);
            fprintf('Time taken to save nuclei measurements  %d hours %d minutes and %2.2f seconds\n', floor(tEnd_save/3600),floor(rem(tEnd_save,3600)/60), rem(tEnd_save,60));
        end
        list_temp = [nuclei_Measurements{1}.MeanIntensity];
        nuclei_count  = length(list_temp);
        fprintf('#Num_nuclei:%d\n',nuclei_count);
        
        fprintf('Computing qupath feature from the Nuclei Measurements\n');
        
        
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
        
        %Rescale channel to grayscale within [0,1]
        channel_data_2_gray = channel_data_2/255.0;
        channel_data_3_gray = channel_data_3/255.0;
        channel_data_4_gray = channel_data_4/255.0;
        channel_data_5_gray = channel_data_5/255.0;
        
        imhist_2 = imhist(channel_data_2_gray);
        imhist_3 = imhist(channel_data_3_gray);
        imhist_4 = imhist(channel_data_4_gray);
        imhist_5 = imhist(channel_data_5_gray);
        
        
        %Thresholds are value in [0,255]
        threshold_automated(1) = 20; %Placeholder
        threshold_automated(2) = compute_threshold_from_histogram(imhist_2,threshold_type);
        threshold_automated(3) = compute_threshold_from_histogram(imhist_3,threshold_type);
        threshold_automated(4) = compute_threshold_from_histogram(imhist_4,threshold_type);
        threshold_automated(5) = compute_threshold_from_histogram(imhist_5,threshold_type);
        
        fprintf('Channel 2: %s Threshold %2.1f  manual threshold %2.1f\n',threshold_type,threshold_automated(2), threshold_list(2));
        fprintf('Channel 3: %s Threshold %2.1f  manual threshold %2.1f\n',threshold_type,threshold_automated(3), threshold_list(3));
        fprintf('Channel 4: %s Threshold %2.1f  manual threshold %2.1f\n',threshold_type,threshold_automated(4), threshold_list(4));
        fprintf('Channel 5: %s Threshold %2.1f  manual threshold %2.1f\n',threshold_type,threshold_automated(5), threshold_list(5));
        
        
        index_vector_automated{1} = channel_data_2 >threshold_automated(2);
        index_vector_automated{2} = channel_data_3 >threshold_automated(3);
        index_vector_automated{3} = channel_data_4 >threshold_automated(4);
        index_vector_automated{4} = channel_data_5 >threshold_automated(5);
        
        %Manual
        index_vector_manual{1} = channel_data_2 >threshold_list(2);
        index_vector_manual{2} = channel_data_3 >threshold_list(3);
        index_vector_manual{3} = channel_data_4 >threshold_list(4);
        index_vector_manual{4} = channel_data_5 >threshold_list(5);
        
        
        %Manual and automated 
        index_vector_manual_automated{1} =  and(index_vector_automated{1},index_vector_manual{1});
        index_vector_manual_automated{2} =  and(index_vector_automated{2},index_vector_manual{2});
        index_vector_manual_automated{3} =  and(index_vector_automated{3},index_vector_manual{3});
        index_vector_manual_automated{4} =  and(index_vector_automated{4},index_vector_manual{4});
        
        %         moments_threshold_2 = compute_threshold_from_histogram(imhist_2,'moments');
        %         moments_threshold_3 = compute_threshold_from_histogram(imhist_3,'moments');
        %         moments_threshold_4 = compute_threshold_from_histogram(imhist_4,'moments');
        %         moments_threshold_5 = compute_threshold_from_histogram(imhist_5,'moments');
        %
        %         max_entropy_threshold_2 = compute_threshold_from_histogram(imhist_2,'max_entropy');
        %         max_entropy_threshold_3 = compute_threshold_from_histogram(imhist_3,'max_entropy');
        %         max_entropy_threshold_4 = compute_threshold_from_histogram(imhist_4,'max_entropy');
        %         max_entropy_threshold_5 = compute_threshold_from_histogram(imhist_5,'max_entropy');
        %
        %         fprintf('Channel 2: Moments Threshold  %2.1f, Max Entropy Threshold  %2.1f, manual threshold %2.1f\n',moments_threshold_2,max_entropy_threshold_2, threshold_list(2));
        %         fprintf('Channel 3: Moments Threshold  %2.1f, Max Entropy Threshold  %2.1f, manual threshold %2.1f\n',moments_threshold_3,max_entropy_threshold_3, threshold_list(3));
        %         fprintf('Channel 4: Moments Threshold  %2.1f, Max Entropy Threshold  %2.1f, manual threshold %2.1f\n',moments_threshold_4,max_entropy_threshold_4, threshold_list(4));
        %         fprintf('Channel 5: Moments Threshold  %2.1f, Max Entropy Threshold  %2.1f, manual threshold %2.1f\n',moments_threshold_5,max_entropy_threshold_5, threshold_list(5));
        %
        %
        %
        %
        %         index_vector{1} = channel_data_2 >moments_threshold_2;
        %         index_vector{2} = channel_data_3 >moments_threshold_3;
        %         index_vector{3} = channel_data_4 >moments_threshold_4;
        %         index_vector{4} = channel_data_5 >moments_threshold_5;
        
        
        
        
        %
        % % %
        % %         index_vector{1} = channel_data_2 >threshold_list(2);
        % %         index_vector{2} = channel_data_3 >threshold_list(3);
        % %         index_vector{3} = channel_data_4 >threshold_list(4);
        % %         index_vector{4} = channel_data_5 >threshold_list(5);
        
        %Define phenotypes in binary
        %Inclusive single +ve
        phenotype_index{1} = index_vector_automated{1};
        phenotype_index{2} = index_vector_automated{2};
        phenotype_index{3} = index_vector_automated{3};
        phenotype_index{4} = index_vector_automated{4};
        
        %Inclusive double +ve
        phenotype_index{5} = and(index_vector_automated{1},index_vector_automated{2});
        phenotype_index{6} = and(index_vector_automated{1},index_vector_automated{3});
        phenotype_index{7} = and(index_vector_automated{1},index_vector_automated{4});
        phenotype_index{8} = and(index_vector_automated{2},index_vector_automated{3});
        phenotype_index{9} = and(index_vector_automated{2},index_vector_automated{4});
        phenotype_index{10} = and(index_vector_automated{3},index_vector_automated{4});
        
        %Inclusive triple +ve
        phenotype_index{11} = and(phenotype_index{5},index_vector_automated{3});
        phenotype_index{12} = and(phenotype_index{5},index_vector_automated{4});
        phenotype_index{13} = and(phenotype_index{8},index_vector_automated{4});
        phenotype_index{14} = and(phenotype_index{6},index_vector_automated{4});
        
        %Quadrauple +ve
        phenotype_index{15} = and(phenotype_index{5},phenotype_index{10});
        
        %Exclusive single +ve
        phenotype_index{16} = and(phenotype_index{1},~(or(index_vector_automated{2},or(index_vector_automated{3},index_vector_automated{4}))));
        phenotype_index{17} = and(phenotype_index{2},~(or(index_vector_automated{1},or(index_vector_automated{3},index_vector_automated{4}))));
        phenotype_index{18} = and(phenotype_index{3},~(or(index_vector_automated{1},or(index_vector_automated{2},index_vector_automated{4}))));
        phenotype_index{19} = and(phenotype_index{4},~(or(index_vector_automated{1},or(index_vector_automated{2},index_vector_automated{3}))));
        
        %Exclusive double +ve
        phenotype_index{20} = and(phenotype_index{5},~(or(index_vector_automated{3},index_vector_automated{4})));
        phenotype_index{21} = and(phenotype_index{6},~(or(index_vector_automated{2},index_vector_automated{4})));
        phenotype_index{22} = and(phenotype_index{7},~(or(index_vector_automated{2},index_vector_automated{3})));
        phenotype_index{23} = and(phenotype_index{8},~(or(index_vector_automated{1},index_vector_automated{4})));
        phenotype_index{24} = and(phenotype_index{9},~(or(index_vector_automated{1},index_vector_automated{3})));
        phenotype_index{25} = and(phenotype_index{10},~(or(index_vector_automated{1},index_vector_automated{2})));
        
        %Exclusive triple +ve
        phenotype_index{26} = and(phenotype_index{11},~(index_vector_automated{4}));
        phenotype_index{27} = and(phenotype_index{12},~(index_vector_automated{3}));
        phenotype_index{28} = and(phenotype_index{13},~(index_vector_automated{1}));
        phenotype_index{29} = and(phenotype_index{14},~(index_vector_automated{2}));
        
        %All negative cells
        phenotype_index{30} = and(true(size(index_vector_automated{1})),~(or(index_vector_automated{1},(or(index_vector_automated{2},or(index_vector_automated{3},index_vector_automated{4}))))));
        
        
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
        
%         [Ly,Lx]=size(DAPI_mask);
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
        
        
        %
        %     radius=800; %Circle with 800 pixel radius. ~400 micron radius
        %     spatial_phenotype_pair_count=0;
        %     for spatial_phenotype_index_i =1:spatial_phenotype_count
        %         phenotype_i_centroid_count = phenotype_count_index(spatial_phenotype_index_list(spatial_phenotype_index_i));
        %         phenotype_i_centroids = DAPI_centroids(phenotype_index{spatial_phenotype_index_list(spatial_phenotype_index_i)},:);
        %         phenotype_i_name = nuclei_information.phenotype_name{spatial_phenotype_index_list(spatial_phenotype_index_i)};
        %
        %         if(phenotype_i_centroid_count>0)
        %             for spatial_phenotype_index_j =1:spatial_phenotype_count
        %
        %                 if(spatial_phenotype_index_j~=spatial_phenotype_index_i)
        %                     phenotype_j_centroid_count = phenotype_count_index(spatial_phenotype_index_list(spatial_phenotype_index_j));
        %                     phenotype_j_centroids = DAPI_centroids(phenotype_index{spatial_phenotype_index_list(spatial_phenotype_index_j)},:);
        %                     phenotype_j_name = nuclei_information.phenotype_name{spatial_phenotype_index_list(spatial_phenotype_index_j)};
        %
        %                     if(phenotype_j_centroid_count>0)
        %
        %                         spatial_phenotype_pair_count=spatial_phenotype_pair_count+1;
        %
        %                         phenotype_spatial_pair_distance_metric{spatial_phenotype_pair_count} = compute_pair_wise_distance_metrics(phenotype_i_centroids,phenotype_j_centroids,...
        %                             phenotype_i_centroid_count,phenotype_j_centroid_count,phenotype_i_name,phenotype_j_name,radius);
        %
        %                     end
        %                 end
        %             end
        %         end
        %     end %Done for all ultivue phenotypes pairs
        %
        %     nuclei_information.spatial_phenotype_pair_index_count = spatial_phenotype_pair_count;
        %     nuclei_information.phenotype_spatial_pair_distance_metric = phenotype_spatial_pair_distance_metric;
        %
        nuclei_information.spatial_phenotype_index_list = spatial_phenotype_index_list;
        nuclei_information.spatial_phenotype_name_list = nuclei_information.phenotype_name(spatial_phenotype_index_list);
        nuclei_information.spatial_phenotype_count = spatial_phenotype_count;
        
        
        
        tEnd_spatial = toc(tStart_spatial);
        fprintf('Time taken for spatial field computation across all ultivue phenotypes %d hours %d minutes and %2.2f seconds \n', floor(tEnd_spatial/3600),floor(rem(tEnd_spatial,3600)/60), rem(tEnd_spatial,60));
        
        %DAPI plot using phenotype idx
        close all;
        tStart_dapi_fig = tic;
        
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
        
        %plotting ultivue
        
        [newDefaultColors_gradient,~]=colorGradient([1 0 1 ],[0 0.5 0.5],spatial_phenotype_count-4);
        ultivue_color_map = [0 0 0 ; 0 1 0 ; 1 1 0 ;1 0 0 ; 0 1 1 ;newDefaultColors_gradient];  % Black, Green, Yellow, Red, Cyan, Magenta to Faint Cyan
        output_fig_file_name = [path_to_qptiff  slideID '_plot_ultivue_' threshold_type '.jpg'];
        
        %check for phenotypes with no detection. update the colormap and
        %legend accordingly.
        legend_index=1;
        clear ultivue_color_map_updated legend_char_updated
        for spatial_phenotype_index_i =1:spatial_phenotype_count+1
            if(~contains(legend_char{spatial_phenotype_index_i},'Not_assigned'))
                legend_char_updated{legend_index} = char(legend_char{spatial_phenotype_index_i});
                ultivue_color_map_updated(legend_index,:) = ultivue_color_map(spatial_phenotype_index_i,:);
                legend_index = legend_index+1;
                
                %     else
                %         fprintf('Dont use %d\n',spatial_phenotype_index_i);
                %         ultivue_color_map(spatial_phenotype_index_i,:)
            end
        end
        legend_char = legend_char_updated;
        ultivue_color_map=ultivue_color_map_updated;
        clear ultivue_color_map_updated legend_char_updated legend_index
        
        plot_ultivue_phenotypes(output_fig_file_name,slideID,DAPI_centroids,idx_ultivue,ultivue_color_map,nuclei_information.nuclei_count,kit_name_print,legend_char,threshold_type);
        
        output_mat_ultivue_name =  [path_to_qptiff  slideID '_plot_ultivue_' threshold_type '.mat'];
        save(output_mat_ultivue_name,'idx_ultivue','-v7.3');
        
        
        
        %Do single +ve detection sampling and print
        
        fprintf('\nFeature computed.\n');
        tStart_write = tic;
        fprintf('Initiating  regionprops for PixelIdxList and feature computation ...\n');
        
        nuclei_Measurements_pixel_list_ID = regionprops(DAPI_mask,DAPI_mask,'PixelIdxList');
        pixel_list_binary_manual_automated_1 = nuclei_Measurements_pixel_list_ID(index_vector_manual_automated{1});
        pixel_list_binary_manual_automated_2 = nuclei_Measurements_pixel_list_ID(index_vector_manual_automated{2});
        pixel_list_binary_manual_automated_3 = nuclei_Measurements_pixel_list_ID(index_vector_manual_automated{3});
        pixel_list_binary_manual_automated_4 = nuclei_Measurements_pixel_list_ID(index_vector_manual_automated{4});
        
        
        pixel_list_manual_1 = nuclei_Measurements_pixel_list_ID(index_vector_manual{1});
        pixel_list_manual_2 = nuclei_Measurements_pixel_list_ID(index_vector_manual{2});
        pixel_list_manual_3 = nuclei_Measurements_pixel_list_ID(index_vector_manual{3});
        pixel_list_manual_4 = nuclei_Measurements_pixel_list_ID(index_vector_manual{4});        
        
        pixel_list_automated_1 = nuclei_Measurements_pixel_list_ID(index_vector_automated{1});
        pixel_list_automated_2 = nuclei_Measurements_pixel_list_ID(index_vector_automated{2});
        pixel_list_automated_3 = nuclei_Measurements_pixel_list_ID(index_vector_automated{3});
        pixel_list_automated_4 = nuclei_Measurements_pixel_list_ID(index_vector_automated{4});
        
        
        binary_channels_manual{1} = false(size(DAPI_mask));
        binary_channels_manual{2} = false(size(DAPI_mask));
        binary_channels_manual{3} = false(size(DAPI_mask));
        binary_channels_manual{4} = false(size(DAPI_mask));
        
        for pixel_iterator=1:length(pixel_list_manual_1)
            list_to_mark = pixel_list_manual_1(pixel_iterator).PixelIdxList;
            binary_channels_manual{1}(list_to_mark) = true;
        end
        
        for pixel_iterator=1:length(pixel_list_manual_2)
            list_to_mark = pixel_list_manual_2(pixel_iterator).PixelIdxList;
            binary_channels_manual{2}(list_to_mark) = true;
        end
        
        for pixel_iterator=1:length(pixel_list_manual_3)
            list_to_mark = pixel_list_manual_3(pixel_iterator).PixelIdxList;
            binary_channels_manual{3}(list_to_mark) = true;
        end
        
        for pixel_iterator=1:length(pixel_list_manual_4)
            list_to_mark = pixel_list_manual_4(pixel_iterator).PixelIdxList;
            binary_channels_manual{4}(list_to_mark) = true;
        end
        
        
        binary_channels_automated{1} = false(size(DAPI_mask));
        binary_channels_automated{2} = false(size(DAPI_mask));
        binary_channels_automated{3} = false(size(DAPI_mask));
        binary_channels_automated{4} = false(size(DAPI_mask));
        
        for pixel_iterator=1:length(pixel_list_automated_1)
            list_to_mark = pixel_list_automated_1(pixel_iterator).PixelIdxList;
            binary_channels_automated{1}(list_to_mark) = true;
        end
        
        for pixel_iterator=1:length(pixel_list_automated_2)
            list_to_mark = pixel_list_automated_2(pixel_iterator).PixelIdxList;
            binary_channels_automated{2}(list_to_mark) = true;
        end
        
        for pixel_iterator=1:length(pixel_list_automated_3)
            list_to_mark = pixel_list_automated_3(pixel_iterator).PixelIdxList;
            binary_channels_automated{3}(list_to_mark) = true;
        end
        
        for pixel_iterator=1:length(pixel_list_automated_4)
            list_to_mark = pixel_list_automated_4(pixel_iterator).PixelIdxList;
            binary_channels_automated{4}(list_to_mark) = true;
        end
        
        tEnd_write = toc(tStart_write);
        fprintf('Time taken to define phenotype channels in binary masks %d hours %d minutes and %2.2f seconds \n', floor(tEnd_write/3600),floor(rem(tEnd_write,3600)/60), rem(tEnd_write,60));
        

        DAPI_centroids = double(cat(1,nuclei_Measurements{1}.Centroid));
        
        %Exclusive
        switch lower(kit_name)
            case{'pd-l1','pdl1'}
                kit_name_print = 'PD-L1';
            case{'pd-1','pd1'}
                kit_name_print = 'PD-1';
            case{'t-act','tact'}
                kit_name_print = 'T-act';
        end
        %         spatial_phenotype_index_list = [16:19]; %Exclusive
        spatial_phenotype_index_list = [1:4]; %Inclusive
        channel_index_list = [2:5];
        output_name =char(strcat('output_single_detection_',threshold_type,'_QC'));
        
        spatial_phenotype_count = length(spatial_phenotype_index_list);
        for spatial_phenotype_index =1:spatial_phenotype_count
            phenotype_centroid_count = qupath_feature_enhanced(spatial_phenotype_index_list(spatial_phenotype_index));
            
            if(phenotype_centroid_count >0)                
                
                tStart_sampling =tic;                
                phen_name = nuclei_information.phenotype_name{spatial_phenotype_index_list(spatial_phenotype_index)};              
                
                switch spatial_phenotype_index
                    case 1
%                       compare_PDF_for_cell_intensities(  channel_data_2,threshold_automated(2), threshold_list(2),threshold_type,kit_name_print, phen_name,path_to_qptiff,slideID,output_name);
                        sample_and_compare_single_detections(channel_index_list(spatial_phenotype_index),  pixel_list_binary_manual_automated_1, binary_channels_manual{spatial_phenotype_index},binary_channels_automated{spatial_phenotype_index}, kit_name, phen_name,path_to_qptiff,slideID,sample_count,half_block_width,output_name,threshold_type);
                    case 2
                        
%                       compare_PDF_for_cell_intensities(  channel_data_3,threshold_automated(3), threshold_list(3),threshold_type,kit_name_print, phen_name,path_to_qptiff,slideID,output_name);
                        sample_and_compare_single_detections(channel_index_list(spatial_phenotype_index),  pixel_list_binary_manual_automated_2, binary_channels_manual{spatial_phenotype_index}, binary_channels_automated{spatial_phenotype_index},  kit_name, phen_name,path_to_qptiff,slideID,sample_count,half_block_width,output_name,threshold_type);
                    case 3
                        
%                       compare_PDF_for_cell_intensities(  channel_data_4,threshold_automated(4), threshold_list(4),threshold_type,kit_name_print, phen_name,path_to_qptiff,slideID,output_name);
                        sample_and_compare_single_detections(channel_index_list(spatial_phenotype_index),  pixel_list_binary_manual_automated_3, binary_channels_manual{spatial_phenotype_index},  binary_channels_automated{spatial_phenotype_index}, kit_name, phen_name,path_to_qptiff,slideID,sample_count,half_block_width,output_name,threshold_type);
                    case 4
                        
%                       compare_PDF_for_cell_intensities(  channel_data_5,threshold_automated(5), threshold_list(5),threshold_type,kit_name_print, phen_name,path_to_qptiff,slideID,output_name);
                        sample_and_compare_single_detections(channel_index_list(spatial_phenotype_index),  pixel_list_binary_manual_automated_4, binary_channels_manual{spatial_phenotype_index},binary_channels_automated{spatial_phenotype_index},   kit_name, phen_name,path_to_qptiff,slideID,sample_count,half_block_width,output_name,threshold_type);
                end                
                tEnd_sampling = toc(tStart_sampling);
                fprintf('Sampling %s, %d hours %d minutes and %2.2f seconds\n', phen_name, floor(tEnd_sampling/3600),floor(rem(tEnd_sampling,3600)/60), rem(tEnd_sampling,60));
            end
        end %Done for all ultivue single inclusive phenotypes        
        
        tEnd_iter_full = toc(tStart_iter);
        fprintf('Time taken for one image is %d hours %d minutes and %2.2f seconds for slide %s\n\n', floor(tEnd_iter_full/3600),floor(rem(tEnd_iter_full,3600)/60), rem(tEnd_iter_full,60),qptiff_name);
    end
end
% end
tEnd = toc(tStart);
fprintf('Done for all images %d hours %d minutes and %2.2f seconds for slides.\n', floor(tEnd/3600),floor(rem(tEnd,3600)/60), rem(tEnd,60));
