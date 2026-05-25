%Function to save qupath features using various threshold methods
%Tophat 27 sigma 2 images are processed.
% Ultivue and spatial features are computed.
%INPUT
%batch_id: Batch ID for the data
% pattern: slideID of slides to process
% threshold type: automated thresholding method, the methods are as defined
% on 11 Feb 2021.

%OUTPUT
% Saved to location same as original qptiff.

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020
function run_to_save_qupath_feature_enhanced_data_top_hat(batch_id, pattern,threshold_type)

    background_removal_flag=true;
    save_improved_qptiff =true;

    disk_radius = 27;
    function_params.type='tophat';
    function_params.disk_radius=disk_radius;
    function_params.smooth=2;
    radius = 800; %Default 800 pixels ~ 400 microns

    tStart = tic;

    min_index=3;

%     [root_folder,folder_path,out_folder_path_watershed,out_folder_path_combined,max_index] = define_all_paths(batch_id);
    [root_folder,folder_path,out_folder_path_watershed,out_folder_path_combined,max_index] = define_all_paths_for_manual_mean(batch_id);

    path_list = dir(folder_path);

    if(~isempty(pattern))

        %Selecting the patients for analysis.
        path_list_table = struct2table(path_list);
        name_list = table2array(path_list_table(1:end,1));
        all_index = 1:length(path_list);
        index_list =  all_index(contains(name_list(:),pattern));

        max_index = max(index_list);
    else
        index_list =min_index:max_index;
    end

    for index= index_list
        infolder_from_qupath = strcat(path_list(index).folder,filesep,path_list(index).name);

        if(isfolder(infolder_from_qupath))

            tStart_iter = tic;

            outfolder_watershed = strcat(out_folder_path_watershed,filesep,path_list(index).name);
            outfolder_tile_combined=strcat(out_folder_path_combined,filesep,path_list(index).name);

            fprintf('\n\nIn Folder :  %s  index=%d/%d\n', infolder_from_qupath,index,min(max_index,length(path_list)));
            fprintf('Out Watershed Folder :  %s \n',outfolder_watershed);
            fprintf('Out Combined Folder :  %s \n',outfolder_tile_combined);

%             [threshold_list,kit_name,qptiff_folder_path] = define_threshold_and_path(outfolder_tile_combined,root_folder,batch_id);
            [threshold_list,kit_name,qptiff_folder_path] = define_threshold_and_path_for_manual_mean(outfolder_tile_combined,root_folder,batch_id);



            path_to_qptiff = strcat(qptiff_folder_path, path_list(index).name,filesep);
            slideID = path_list(index).name;

            fprintf("QPTIFF: %s\nSlide: %s\n",path_to_qptiff,slideID);

            %Background removal with tophat =27 and  sigma 2
            %Mutually exclusive and exhaustive phenotypes with spatial distance matrix of  all Ultivue Phenotypes

            str_name = strrep(strcat('top_hat_',num2str(function_params.disk_radius,'%d')),'.','_');
            measurement_mat_file_name = [path_to_qptiff slideID '_nuclei_measurements_' str_name  '_20201201.mat']; %With tophat background removal in all channels.


            switch lower(threshold_type)


                case 'moments'
                    output_feature_mat_file_name = [path_to_qptiff slideID '_qupath_feature_enhanced_20201201.mat']; % Moments and tophat background removal.

                case 'moments_non_zero'
                    output_feature_mat_file_name = [path_to_qptiff slideID '_qupath_feature_enhanced_moments_non_zero_20201201.mat']; % Moments non zero and tophat background removal.

                case 'rosin'
                    output_feature_mat_file_name = [path_to_qptiff slideID '_qupath_feature_enhanced_rosin_20201201.mat']; % Rosin and tophat background removal.

                case 'rosin_non_zero_200' %radius = 200 pixels ~ 100 microns
                    output_feature_mat_file_name = [path_to_qptiff slideID '_qupath_feature_enhanced_rosin_non_zero_20201201_200.mat']; % Rosin non zero and tophat background removal.
                    radius = 200;

                case 'rosin_non_zero_400' %radius = 400 pixels ~ 200 microns
                    output_feature_mat_file_name = [path_to_qptiff slideID '_qupath_feature_enhanced_rosin_non_zero_20201201_400.mat']; % Rosin non zero and tophat background removal.
                    radius = 400;

                case {'rosin_non_zero','rosin_non_zero_800'} %radius = 800 pixels ~ 400 microns
                    output_feature_mat_file_name = [path_to_qptiff slideID '_qupath_feature_enhanced_rosin_non_zero_20201201.mat']; % Rosin non zero and tophat background removal.
%                     radius=800;

                case 'rosin_non_zero_1200' %radius = 1200 pixels ~ 600 microns
                    output_feature_mat_file_name = [path_to_qptiff slideID '_qupath_feature_enhanced_rosin_non_zero_20201201_1200.mat']; % Rosin non zero and tophat background removal.
                    radius = 1200;


                case 'rosin_non_zero_1600' %radius = 1600 pixels ~ 800 microns
                    output_feature_mat_file_name = [path_to_qptiff slideID '_qupath_feature_enhanced_rosin_non_zero_20201201_1600.mat']; % Rosin non zero and tophat background removal.
                    radius = 1600;


                case 'mu_3sigma'
                    output_feature_mat_file_name = [path_to_qptiff slideID '_qupath_feature_enhanced_mu_3sigma_20201201.mat']; % Mu +3 sigma and tophat background removal.

                case 'mu_3sigma_moderate'
                    output_feature_mat_file_name = [path_to_qptiff slideID '_qupath_feature_enhanced_mu_3sigma_moderate_20201201.mat']; % Mu +3 sigma  moderate and tophat background removal.
                
                case 'mu_3sigma_strong'
                    output_feature_mat_file_name = [path_to_qptiff slideID '_qupath_feature_enhanced_mu_3sigma_strong_20201201.mat']; % Mu +3 sigma  strong and tophat background removal.
                
                case 'moments_tri_first'
                    output_feature_mat_file_name = [path_to_qptiff slideID '_qupath_feature_enhanced_moments_tri_first_20201201.mat']; % Moments Trilevel First and tophat background removal.

                case 'moments_tri_second'
                    output_feature_mat_file_name = [path_to_qptiff slideID '_qupath_feature_enhanced_moments_tri_second_20201201.mat']; % Moments Trilevel Second  and tophat background removal.

                case 'moments_tri_first_non_zero'
                    output_feature_mat_file_name = [path_to_qptiff slideID '_qupath_feature_enhanced_moments_tri_first_non_zero_20201201.mat']; % Moments Trilevel First Non Zero and tophat background removal.

                case 'moments_tri_second_non_zero'
                    output_feature_mat_file_name = [path_to_qptiff slideID '_qupath_feature_enhanced_moments_tri_second_non_zero_20201201.mat'];  % Moments Trilevel Second Non Zero and tophat background removal.

                    %Not so ideal methods per se:
                case 'mu_3sigma_non_zero'
                    output_feature_mat_file_name = [path_to_qptiff slideID '_qupath_feature_enhanced_mu_3sigma_non_zero_20201201.mat']; % Mu +3 sigma non zero and tophat background removal.

                case 'gmm_2'
                    output_feature_mat_file_name = [path_to_qptiff slideID '_qupath_feature_enhanced_gmm_2_20201201.mat']; % GMM 2 and tophat background removal.

                case 'gmm_2_non_zero'
                    output_feature_mat_file_name = [path_to_qptiff slideID '_qupath_feature_enhanced_gmm_2_non_zero_20201201.mat']; %  GMM 2 non zero and tophat background removal.

                case 'gmm_3'
                    output_feature_mat_file_name = [path_to_qptiff slideID '_qupath_feature_enhanced_gmm_3_20201201.mat']; % GMM 3 and tophat background removal.

                case 'gmm_3_non_zero'
                    output_feature_mat_file_name = [path_to_qptiff slideID '_qupath_feature_enhanced_gmm_3_non_zero_20201201.mat']; % GMM 3 non zero and tophat background removal.

                otherwise
                    fprintf('Please input one of the following detection methods. Exiting.\n');
                    fprintf('moments\n');
                    fprintf('moments_non_zero\n');
                    fprintf('rosin\n');
                    fprintf('rosin_non_zero\n');
                    fprintf('mu_3sigma\n');
                    fprintf('mu_3sigma_moderate\n');
                    fprintf('mu_3sigma_strong\n');
                    fprintf('moments_tri_first\n');
                    fprintf('moments_tri_second\n');
                    fprintf('moments_tri_first_non_zero\n');
                    fprintf('moments_tri_second_non_zero\n');
                    fprintf('mu_3sigma_non_zero\n');
                    fprintf('gmm_2\n');
                    fprintf('gmm_2_non_zero\n');
                    fprintf('gmm_3\n');
                    return;
            end


%             measurement_mat_file_name = [path_to_qptiff slideID '_nuclei_measurements_' str_name  '_20201028.mat']; %With tophat background removal panCK is not processed
%             output_feature_mat_file_name = [path_to_qptiff slideID '_qupath_feature_enhanced_20200820.mat']; %Mutually exclusive and exhaustive phenotypes with spatial distance matrix of Exclusive panCK with each Ultivue Phenotypes
            if(~isfile(output_feature_mat_file_name))
                fprintf('Using %s thresholding on Tophat 27 sigma =2 processed image.\n',threshold_type);

                DAPI_mask =  watershed_and_combination(path_to_qptiff,slideID,infolder_from_qupath, outfolder_watershed, outfolder_tile_combined);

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
                    fprintf('Reading QPTIFF for Nuclei Measurements with background removal\n');

                    [nuclei_Measurements,channel_names,qptiff_name,channel_index_list] = read_qptiff_compute_nuclei_measurements_advanced(path_to_qptiff,slideID,kit_name,DAPI_mask,background_removal_flag,save_improved_qptiff,function_params);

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

                tStart_compute_qupath_feature = tic;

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

                %Rescale channel to grayscale within [0,1]
                channel_data_2_gray_non_zero  = channel_data_2_gray(channel_data_2_gray>0);
                channel_data_3_gray_non_zero  = channel_data_3_gray(channel_data_3_gray>0);
                channel_data_4_gray_non_zero  = channel_data_4_gray(channel_data_4_gray>0);
                channel_data_5_gray_non_zero  = channel_data_5_gray(channel_data_5_gray>0);

                imhist_2_non_zero = imhist(channel_data_2_gray_non_zero);
                imhist_3_non_zero = imhist(channel_data_3_gray_non_zero);
                imhist_4_non_zero = imhist(channel_data_4_gray_non_zero);
                imhist_5_non_zero = imhist(channel_data_5_gray_non_zero);

                %Thresholds are value in [0,255]
                threshold_automated = threshold_list;

                threshold_automated(1) = 20; %Placeholder

                switch lower(threshold_type)

                    case 'moments'
                        threshold_automated(2) = compute_threshold_from_histogram(imhist_2,'moments');
                        threshold_automated(3) = compute_threshold_from_histogram(imhist_3,'moments');
                        threshold_automated(4) = compute_threshold_from_histogram(imhist_4,'moments');
                        threshold_automated(5) = compute_threshold_from_histogram(imhist_5,'moments');

                    case 'moments_non_zero'
                        threshold_automated(2) = compute_threshold_from_histogram(imhist_2_non_zero,'moments');
                        threshold_automated(3) = compute_threshold_from_histogram(imhist_3_non_zero,'moments');
                        threshold_automated(4) = compute_threshold_from_histogram(imhist_4_non_zero,'moments');
                        threshold_automated(5) = compute_threshold_from_histogram(imhist_5_non_zero,'moments');

                    case 'rosin'
                        threshold_automated(2) = compute_threshold_from_histogram(imhist_2,'rosin');
                        threshold_automated(3) = compute_threshold_from_histogram(imhist_3,'rosin');
                        threshold_automated(4) = compute_threshold_from_histogram(imhist_4,'rosin');
                        threshold_automated(5) = compute_threshold_from_histogram(imhist_5,'rosin');

                    case {'rosin_non_zero','rosin_non_zero_200','rosin_non_zero_400','rosin_non_zero_1200','rosin_non_zero_1600'}
                        threshold_automated(2) = compute_threshold_from_histogram(imhist_2_non_zero,'rosin');
                        threshold_automated(3) = compute_threshold_from_histogram(imhist_3_non_zero,'rosin');
                        threshold_automated(4) = compute_threshold_from_histogram(imhist_4_non_zero,'rosin');
                        threshold_automated(5) = compute_threshold_from_histogram(imhist_5_non_zero,'rosin');

                    case 'mu_3sigma'
                        fuzzy_thresholds= compute_fuzzy_clustering_from_cell_measurements(channel_data_2);
                        threshold_automated(2) = fuzzy_thresholds.thrWeak1;
                        fuzzy_thresholds= compute_fuzzy_clustering_from_cell_measurements(channel_data_3);
                        threshold_automated(3) = fuzzy_thresholds.thrWeak1;
                        fuzzy_thresholds= compute_fuzzy_clustering_from_cell_measurements(channel_data_4);
                        threshold_automated(4) = fuzzy_thresholds.thrWeak1;
                        fuzzy_thresholds= compute_fuzzy_clustering_from_cell_measurements(channel_data_5);
                        threshold_automated(5) = fuzzy_thresholds.thrWeak1;

                    case 'mu_3sigma_moderate'
                        fuzzy_thresholds= compute_fuzzy_clustering_from_cell_measurements(channel_data_2);
                        threshold_automated(2) = fuzzy_thresholds.thrModerate1;
                        fuzzy_thresholds= compute_fuzzy_clustering_from_cell_measurements(channel_data_3);
                        threshold_automated(3) = fuzzy_thresholds.thrModerate1;
                        fuzzy_thresholds= compute_fuzzy_clustering_from_cell_measurements(channel_data_4);
                        threshold_automated(4) = fuzzy_thresholds.thrModerate1;
                        fuzzy_thresholds= compute_fuzzy_clustering_from_cell_measurements(channel_data_5);
                        threshold_automated(5) = fuzzy_thresholds.thrModerate1;
                        
                    case 'mu_3sigma_strong'
                        fuzzy_thresholds= compute_fuzzy_clustering_from_cell_measurements(channel_data_2);
                        threshold_automated(2) = fuzzy_thresholds.thrStrong1;
                        fuzzy_thresholds= compute_fuzzy_clustering_from_cell_measurements(channel_data_3);
                        threshold_automated(3) = fuzzy_thresholds.thrStrong1;
                        fuzzy_thresholds= compute_fuzzy_clustering_from_cell_measurements(channel_data_4);
                        threshold_automated(4) = fuzzy_thresholds.thrStrong1;
                        fuzzy_thresholds= compute_fuzzy_clustering_from_cell_measurements(channel_data_5);
                        threshold_automated(5) = fuzzy_thresholds.thrStrong1;
                        
                        
                    case 'moments_tri_first'
                        [th1,th2] =  compute_moments_th_trilevel(imhist_2);
                        threshold_automated(2) = th1;
                        [th1,th2] =  compute_moments_th_trilevel(imhist_3);
                        threshold_automated(3) = th1;
                        [th1,th2] =  compute_moments_th_trilevel(imhist_4);
                        threshold_automated(4) = th1;
                        [th1,th2] =  compute_moments_th_trilevel(imhist_5);
                        threshold_automated(5) = th1;

                    case 'moments_tri_second'
                        [th1,th2] =  compute_moments_th_trilevel(imhist_2);
                        threshold_automated(2) = th2;
                        [th1,th2] =  compute_moments_th_trilevel(imhist_3);
                        threshold_automated(3) = th2;
                        [th1,th2] =  compute_moments_th_trilevel(imhist_4);
                        threshold_automated(4) = th2;
                        [th1,th2] =  compute_moments_th_trilevel(imhist_5);
                        threshold_automated(5) = th2;

                    case 'moments_tri_first_non_zero'
                        [th1,th2] =  compute_moments_th_trilevel(imhist_2_non_zero);
                        threshold_automated(2) = th1;
                        [th1,th2] =  compute_moments_th_trilevel(imhist_3_non_zero);
                        threshold_automated(3) = th1;
                        [th1,th2] =  compute_moments_th_trilevel(imhist_4_non_zero);
                        threshold_automated(4) = th1;
                        [th1,th2] =  compute_moments_th_trilevel(imhist_5_non_zero);
                        threshold_automated(5) = th1;

                    case 'moments_tri_second_non_zero'
                        [th1,th2] =  compute_moments_th_trilevel(imhist_2_non_zero);
                        threshold_automated(2) = th2;
                        [th1,th2] =  compute_moments_th_trilevel(imhist_3_non_zero);
                        threshold_automated(3) = th2;
                        [th1,th2] =  compute_moments_th_trilevel(imhist_4_non_zero);
                        threshold_automated(4) = th2;
                        [th1,th2] =  compute_moments_th_trilevel(imhist_5_non_zero);
                        threshold_automated(5) = th2;

                    case 'mu_3sigma_non_zero'
                        fprintf('%s May not converges',threshold_type);
                        return;

                    case 'gmm_2'
                        fprintf('%s May not converges',threshold_type);
                        return;

                    case 'gmm_2_non_zero'
                        fprintf('%s May not converges',threshold_type);
                        return;

                    case 'gmm_3'
                        fprintf('%s May not converges',threshold_type);
                        return;

                    case 'gmm_3_non_zero'
                        fprintf('%s May not converges',threshold_type);
                        return;
                end

                fprintf('Channel 2 Thresholding method %s= %2.3f, Manual Threshold = %2.3f for %s.\n',threshold_type,threshold_automated(2), threshold_list(2),cell2mat(channel_names(2)));
                fprintf('Channel 3 Thresholding method %s= %2.3f, Manual Threshold = %2.3f for %s.\n',threshold_type,threshold_automated(3), threshold_list(3),cell2mat(channel_names(3)));
                fprintf('Channel 4 Thresholding method %s= %2.3f, Manual Threshold = %2.3f for %s.\n',threshold_type,threshold_automated(4), threshold_list(4),cell2mat(channel_names(4)));
                fprintf('Channel 5 Thresholding method %s= %2.3f, Manual Threshold = %2.3f for %s.\n',threshold_type,threshold_automated(5), threshold_list(5),cell2mat(channel_names(5)));

                fprintf('Computing all 30 phenotypes and corresponding spatial phenotypes...\n\n');

                index_vector_automated{1} = channel_data_2 >threshold_automated(2);
                index_vector_automated{2} = channel_data_3 >threshold_automated(3);
                index_vector_automated{3} = channel_data_4 >threshold_automated(4);
                index_vector_automated{4} = channel_data_5 >threshold_automated(5);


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



%                 radius=800; %Circle with 800 pixel radius. ~400 micron radius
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
                        legend_char{spatial_phenotype_index_i+1} =   strcat(strrep(nuclei_information.phenotype_name{nuclei_information.spatial_phenotype_index_list(spatial_phenotype_index_i)},'_',' '),...
                            ', Count=',str_count,...
                            '; %age=',num2str((100*phenotype_i_centroid_count/nuclei_information.nuclei_count),'%2.2f'),...
                            '; Cell Density=',num2str((phenotype_i_centroid_count/nuclei_information.total_tissue_area_in_mm),'%2.2f'),'.');
                    end
                    non_ultivue_count = non_ultivue_count-phenotype_i_centroid_count;
                end
                if(non_ultivue_count>0)
                    str_count = char(nf.format(non_ultivue_count));
                    legend_char{1} = strcat('Non Ultivue, Count=',str_count,'; %age=',num2str((100*non_ultivue_count/nuclei_information.nuclei_count),'%2.2f'));
                end
                nuclei_information.idx_ultivue=idx_ultivue;


                threshold_type_file_name_print = strrep(strcat('top_hat_',num2str(function_params.disk_radius,'%d'),'_',threshold_type),'.','_');


                switch lower(threshold_type)
                    case 'moments'
                        threshold_type_header = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'Moments');

                    case 'moments_non_zero'
                        threshold_type_header = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'Moments Non Zero');

                    case 'rosin'
                        threshold_type_header = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'Rosin');

                    case 'rosin_non_zero_200'
                        threshold_type_header = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'Rosin Non Zero radius=100 micron');
                    
                    case 'rosin_non_zero_400'
                        threshold_type_header = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'Rosin Non Zero radius=200 micron');

                    case {'rosin_non_zero','rosin_non_zero_800'}
                        threshold_type_header = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'Rosin Non Zero');

                    case 'rosin_non_zero_1200'
                        threshold_type_header = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'Rosin Non Zero radius=600 micron');

                    case 'rosin_non_zero_1600'
                        threshold_type_header = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'Rosin Non Zero radius=800 micron');

                    case 'mu_3sigma'
                        threshold_type_header = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'\mu + 3\sigma');

                    case 'mu_3sigma_moderate'
                        threshold_type_header = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'\mu + 3\sigma Moderate');
                        
                    case 'mu_3sigma_strong'
                        threshold_type_header = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'\mu + 3\sigma Strong');
                        
                    case 'moments_tri_first'
                        threshold_type_header = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'Moments Tri First');

                    case 'moments_tri_second'
                        threshold_type_header = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'Moments Tri Second');

                    case 'moments_tri_first_non_zero'
                        threshold_type_header = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'Moments Tri First Non Zero');

                    case 'moments_tri_second_non_zero'
                        threshold_type_header =strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'Moments Tri Second Non Zero');


                    case 'mu_3sigma_non_zero'
                        %Do nothing
                        return;

                    case 'gmm_2'
                        %Do nothing
                        return;

                    case 'gmm_2_non_zero'
                        %Do nothing
                        return;
                    case 'gmm_3'
                        %Do nothing
                        return;

                    case 'gmm_3_non_zero'
                        %Do nothing
                        return;

                end
                
                %plotting ultivue

                [newDefaultColors_gradient,~]=colorGradient([1 0 1 ],[0 0.5 0.5],spatial_phenotype_count-4);
                ultivue_color_map = [0 0 0 ; 0 1 0 ; 1 1 0 ;1 0 0 ; 0 1 1 ;newDefaultColors_gradient];  % Black, Green, Yellow, Red, Cyan, Magenta to Faint Cyan
                output_fig_file_name = [path_to_qptiff  slideID '_plot_ultivue_' threshold_type_file_name_print '.jpg'];

                %check for phenotypes with no detection. update the colormap and
                %legend accordingly.
                legend_index=1;
                clear ultivue_color_map_updated legend_char_updated
                for spatial_phenotype_index_i =1:spatial_phenotype_count+1
                    if(~contains(legend_char{spatial_phenotype_index_i},'Not_assigned'))
                        legend_char_updated{legend_index} = char(legend_char{spatial_phenotype_index_i});
                        ultivue_color_map_updated(legend_index,:) = ultivue_color_map(spatial_phenotype_index_i,:);
                        legend_index = legend_index+1;
                    end
                end
                legend_char = legend_char_updated;
                ultivue_color_map=ultivue_color_map_updated;
                clear ultivue_color_map_updated legend_char_updated legend_index


                %define the inclusive information
                inclusive_spatial_phenotype_index_list = [1:15,30];
                inclusive_spatial_phenotype_count = length(inclusive_spatial_phenotype_index_list);

                for inclusive_spatial_phenotype_index_i =1:inclusive_spatial_phenotype_count
                    inclusive_legend_char{inclusive_spatial_phenotype_index_i} = 'Not_assigned';
                end

                for inclusive_spatial_phenotype_index_i =1:inclusive_spatial_phenotype_count
                    phenotype_i_centroid_count = qupath_feature_enhanced(inclusive_spatial_phenotype_index_list(inclusive_spatial_phenotype_index_i));
                    if(phenotype_i_centroid_count >0)
                        str_count = char(nf.format(phenotype_i_centroid_count));
                        inclusive_legend_char{inclusive_spatial_phenotype_index_i} = strcat(strrep(nuclei_information.phenotype_name{inclusive_spatial_phenotype_index_list(inclusive_spatial_phenotype_index_i)},'_',' '),...
                            ', Count=',str_count,...
                            '; %age=',num2str((100*phenotype_i_centroid_count/nuclei_information.nuclei_count),'%2.2f'),...
                            '; Cell Density=',num2str((phenotype_i_centroid_count/nuclei_information.total_tissue_area_in_mm),'%2.2f'),'.');
                    end
                end

                %check for phenotypes with no detection. update the inclusive_legend accordingly.
                inclusive_legend_index=1;
                clear ultivue_color_map_updated inclusive_legend_char_updated
                for inclusive_spatial_phenotype_index_i =1:inclusive_spatial_phenotype_count
                    if(~contains(inclusive_legend_char{inclusive_spatial_phenotype_index_i},'Not_assigned'))
                        inclusive_legend_char_updated{inclusive_legend_index} = char(inclusive_legend_char{inclusive_spatial_phenotype_index_i});
                        inclusive_legend_index = inclusive_legend_index+1;
                    end
                end
                inclusive_legend_char = inclusive_legend_char_updated;
                
                filename_slide ='G:\Malay_Analysis_Prostate\_docs\Slide_ID_with_date_batch_recurrence_metastasis_1_3.csv';  %Permanent link batch 1 to 3
                if(~isfile(filename_slide))
                    filename_slide ='D:\codes\Multiplex_Ultivue\_docs\Slide_ID_with_date_batch_recurrence_metastasis_1_3.csv'; %Permanent link batch 1 to 3
                end
                phenotype_table_slide = rmmissing(readtable(filename_slide,'PreserveVariableNames',true));
                
                row_index = (string(phenotype_table_slide.Slide_ID) == string(extractBefore(slideID,'_S')));
                if(sum(row_index(:)== 1))
                    grading = string(cell2mat(phenotype_table_slide.Grading(row_index)));
                    threshold_type_header = strcat(threshold_type_header,',',32,'Batch:',num2str(batch_id,'%d'),',',32,char(grading));
                else
                    grading = 'to define';
                    threshold_type_header = strcat(threshold_type_header,',',32,'Batch:',num2str(batch_id,'%d'),',',32,char(grading));
                end
                
                output_mat_ultivue_name =  [path_to_qptiff  slideID '_plot_ultivue_' threshold_type_file_name_print '.mat'];
                output_mat_data_file_name =[path_to_qptiff  slideID '_plot_ultivue_' threshold_type_file_name_print '_ultivue_data_stats.mat'];

                save(output_mat_data_file_name,  'nuclei_information',   'kit_name_print',    'legend_char',    'inclusive_legend_char',    'threshold_type',  'idx_ultivue',  'qupath_feature_enhanced','threshold_automated','-v7.3'); % For future stats
                save(output_mat_ultivue_name,'idx_ultivue','-v7.3');
                save(output_feature_mat_file_name, 'qupath_feature_enhanced','nuclei_information','channel_names','qptiff_name','kit_name','threshold_list','total_tissue_area_in_pixel','total_tissue_area_in_mm','channel_index_list','-v7.3');
                [Ly,Lx]=size(DAPI_mask);
                plot_ultivue_phenotypes(output_fig_file_name,slideID,DAPI_centroids,idx_ultivue,ultivue_color_map,nuclei_information.nuclei_count,kit_name_print,legend_char,inclusive_legend_char,threshold_type_header,Ly,Lx);
                tEnd_dapi_fig  = toc(tStart_dapi_fig);
                fprintf('Time taken to plot qupath feature enhanced is %d hours %d minutes and %2.2f seconds.\n', floor(tEnd_dapi_fig/3600),floor(rem(tEnd_dapi_fig,3600)/60), rem(tEnd_dapi_fig,60));

                tEnd_compute_qupath_feature = toc(tStart_compute_qupath_feature);
                fprintf('Time taken to compute qupath feature enhanced is %d hours %d minutes and %2.2f seconds.\n', floor(tEnd_compute_qupath_feature/3600),floor(rem(tEnd_compute_qupath_feature,3600)/60), rem(tEnd_compute_qupath_feature,60));
                fprintf('All data processed and saved to:\n%s\n%s\n%s\n%s\n',output_mat_data_file_name,output_mat_ultivue_name,output_feature_mat_file_name,output_fig_file_name);
            else
                fprintf('All data have already been saved to:\n%s\n',output_feature_mat_file_name);
            end

            tEnd_iter = toc(tStart_iter);
            fprintf('Time taken for one slide is %d hours %d minutes and %2.2f seconds.\n', floor(tEnd_iter/3600),floor(rem(tEnd_iter,3600)/60), rem(tEnd_iter,60));
        end
    end
    tEnd = toc(tStart);
    fprintf('Time taken for all slide is %d hours %d minutes and %2.2f seconds.\n', floor(tEnd/3600),floor(rem(tEnd,3600)/60), rem(tEnd,60));
end