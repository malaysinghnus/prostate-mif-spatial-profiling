%Function to save qupath features using various threshold methods
%Tophat 27 sigma 2 images are processed.
% Ultivue and spatial features are computed.
%INPUT
%batch_id: Batch ID for the data
% pattern: slideID of slides to process
% threshold type: automated thresholding method, the methods are as defined
% on 11 Feb 2021.
% MagnificationIndex: Index to identify the magnification at which the
% predictions were aligned
% area_threshold: Region area to be ignored

%OUTPUT
% Saved to location same as original qptiff.

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020
function run_to_save_qupath_feature_enhanced_data_top_hat_prediction(batch_id, pattern,threshold_type,MagnificationIndex,area_threshold_method,file_suffix)

%     output_folder_path='Z:\Malay_workspace\codes\Multiplex_Ultivue\HE_prediction_merging_data_20210311\';
    output_folder_path='Z:\Malay_workspace\codes\Multiplex_Ultivue\HE_prediction_merging_data_20240512\';
    if(~isfolder(output_folder_path))
%         output_folder_path='Y:\Malay_Analysis_Prostate\HE_prediction_merging_data_20210311\';
        output_folder_path='Y:\Malay_Analysis_Prostate\HE_prediction_merging_data_20240512\';
    end
    if(~isfolder(output_folder_path))
%         output_folder_path='W:\Malay_workspace\codes\Multiplex_Ultivue\HE_prediction_merging_data_20210311\';
        output_folder_path='W:\Malay_workspace\codes\Multiplex_Ultivue\HE_prediction_merging_data_20240512\';
    end

    
    
    %     output_folder_path='D:\Malay_Analysis_Prostate\HE_prediction_merging_data_20210311\';
    %     output_folder_path='Y:\Malay_Analysis_Prostate\HE_prediction_merging_data_20210311\';
    times = 2^(MagnificationIndex-1);
    output_folder_path_mag = strcat(output_folder_path, 'By_',num2str(times,'%d'),filesep);
    times = 2^(MagnificationIndex-1);
    table_header_names=["slide_ID","Times","Magnification_Index","Kit","Threshold_type","Prediction","chosen_area_threshold_method","chosen_area_threshold","chosen_area_mm","total_tissue_area_in_mm","parse_time","feature_time","Total_Time"];


    Time_stamp_table = cell2table(cell(0,length(table_header_names)), 'VariableNames', table_header_names);

    disk_radius = 27;
    function_params.type='tophat';
    function_params.disk_radius=disk_radius;
    function_params.smooth=2;
    radius=800; %Circle with 800 pixel radius. ~400 micron radius Default
    tStart = tic;

    min_index=3;

    [root_folder,folder_path,out_folder_path_watershed,out_folder_path_combined,max_index] = define_all_paths_for_manual_mean(batch_id);
%     switch lower(threshold_type)
%         case 'manual_mean'
%             [root_folder,folder_path,out_folder_path_watershed,out_folder_path_combined,max_index] = define_all_paths_for_manual_mean(batch_id);
%         case 'manual_gmm'
%             [root_folder,folder_path,out_folder_path_watershed,out_folder_path_combined,max_index] = define_all_paths(batch_id);
%         otherwise
%             fprintf('Please input one of the following detection methods. Exiting.\n');
%             fprintf('manual_gmm\n');
%             fprintf('manual_mean\n');
%             return;
%     end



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
% 
%             
%             switch lower(threshold_type)
%                 case 'manual_mean'
%             
%                     [threshold_list,kit_name,qptiff_folder_path] = define_threshold_and_path_for_manual_mean(outfolder_tile_combined,root_folder,batch_id);
%             
% %                 case {'manual_gmm'                    
%                 otherwise
% 
%                     [threshold_list,kit_name,qptiff_folder_path] = define_threshold_and_path(outfolder_tile_combined,root_folder,batch_id);
%                     
%                     fprintf('Please input one of the following detection methods. Exiting.\n');
%                     fprintf('manual_gmm\n');
%                     fprintf('manual_mean\n');
%                     return;
%             end



            path_to_qptiff = strcat(qptiff_folder_path, path_list(index).name,filesep);
            slideID = path_list(index).name;

            fprintf("QPTIFF: %s\nSlide: %s\n",path_to_qptiff,slideID);


            %Find list of Predictions
            prediction_folder = [path_to_qptiff 'output' filesep];
            prediction_list = dir([prediction_folder '*_Prediction_*.tif']);
            %             tEnd_parse = toc(tStart_iter);


            %Loop over all Predictions
            for prediction_index =1:length(prediction_list)

                if(contains(prediction_list(prediction_index).name,'cleaned'))
                    continue;
                end
                prediction_mask_file_name  = strcat(prediction_folder,prediction_list(prediction_index).name);
                prediction_name = extractBefore(extractAfter(prediction_list(prediction_index).name,'_Prediction_'),'.tif');

                fprintf('Processing Prediction:- %s.\n',prediction_name);

                %Background removal with tophat =27 and  sigma 2
                %Mutually exclusive and exhaustive phenotypes with spatial distance matrix of  all Ultivue Phenotypes

                str_name = strrep(strcat('top_hat_',num2str(function_params.disk_radius,'%d')),'.','_');

                switch lower(threshold_type)
                    case {'manual_gmm','manual_mean'}
                        switch lower(area_threshold_method)
                            case 'zero'
                                measurement_mat_file_name = [path_to_qptiff slideID '_nuclei_measurements_' prediction_name '_20200820_0.mat']; %Original measurements
                            case 'adaptive'
                                measurement_mat_file_name = [path_to_qptiff slideID '_nuclei_measurements_' prediction_name '_20200820_adaptive.mat'];  %Original measurements
                        end
% 
%                     case 'manual_mean'
% 
%                         switch lower(area_threshold_method)
%                             case 'zero'
%                                 measurement_mat_file_name = [path_to_qptiff slideID '_nuclei_measurements_' prediction_name '_20220501_0.mat']; %Original measurements
%                             case 'adaptive'
%                                 measurement_mat_file_name = [path_to_qptiff slideID '_nuclei_measurements_' prediction_name '_20220501_adaptive.mat'];  %Original measurements
%                         end

                     

                    otherwise
                        switch lower(area_threshold_method)
                            case 'zero'
                                measurement_mat_file_name = [path_to_qptiff slideID '_nuclei_measurements_' str_name '_' prediction_name '_20201201_0.mat']; %With tophat background removal in all channels.
                            case 'adaptive'
                                measurement_mat_file_name = [path_to_qptiff slideID '_nuclei_measurements_' str_name '_' prediction_name '_20201201_adaptive.mat']; %With tophat background removal in all channels.
                        end
                end
                switch lower(threshold_type)
                    case 'manual_gmm'
                        output_feature_mat_file_name = [path_to_qptiff slideID '_qupath_feature_enhanced_' prediction_name '_20200820.mat']; % Original Mesaurements Manual GMM

                    case 'manual_mean'
                        output_feature_mat_file_name = [path_to_qptiff slideID '_qupath_feature_enhanced_' prediction_name '_20220501.mat']; % Original Mesaurements Manual Mean

                    case 'moments'
                        output_feature_mat_file_name = [path_to_qptiff slideID '_qupath_feature_enhanced_' prediction_name '_20201201.mat']; % Moments and tophat background removal.

                    case 'moments_non_zero'
                        output_feature_mat_file_name = [path_to_qptiff slideID '_qupath_feature_enhanced_moments_non_zero_' prediction_name '_20201201.mat']; % Moments non zero and tophat background removal.

                    case 'rosin'
                        output_feature_mat_file_name = [path_to_qptiff slideID '_qupath_feature_enhanced_rosin_' prediction_name '_20201201.mat']; % Rosin and tophat background removal.

                    case 'rosin_non_zero_200'
                        output_feature_mat_file_name = [path_to_qptiff slideID '_qupath_feature_enhanced_rosin_non_zero_' prediction_name '_20201201_200.mat']; % Rosin non zero and tophat background removal.
                        radius=200;
                    
                    case 'rosin_non_zero_400'
                        output_feature_mat_file_name = [path_to_qptiff slideID '_qupath_feature_enhanced_rosin_non_zero_' prediction_name '_20201201_400.mat']; % Rosin non zero and tophat background removal.
                        radius=400;
                    
                    case {'rosin_non_zero','rosin_non_zero_800'}
                        output_feature_mat_file_name = [path_to_qptiff slideID '_qupath_feature_enhanced_rosin_non_zero_' prediction_name '_20201201.mat']; % Rosin non zero and tophat background removal.
%                         radius=800;
                    
                    case 'rosin_non_zero_1200'
                        output_feature_mat_file_name = [path_to_qptiff slideID '_qupath_feature_enhanced_rosin_non_zero_' prediction_name '_20201201_1200.mat']; % Rosin non zero and tophat background removal.
                        radius=1200;

                    case 'rosin_non_zero_1600'
                        output_feature_mat_file_name = [path_to_qptiff slideID '_qupath_feature_enhanced_rosin_non_zero_' prediction_name '_20201201_1600.mat']; % Rosin non zero and tophat background removal.
                        radius=1600;
                    
                    case 'mu_3sigma'
                        output_feature_mat_file_name = [path_to_qptiff slideID '_qupath_feature_enhanced_mu_3sigma_' prediction_name '_20201201.mat']; % Mu +3 sigma and tophat background removal.

                    case 'mu_3sigma_moderate'
                        output_feature_mat_file_name = [path_to_qptiff slideID '_qupath_feature_enhanced_mu_3sigma_moderate_' prediction_name '_20201201.mat']; % Mu +3 sigma  moderate and tophat background removal.

                    case 'mu_3sigma_strong'
                        output_feature_mat_file_name = [path_to_qptiff slideID '_qupath_feature_enhanced_mu_3sigma_strong_' prediction_name '_20201201.mat']; % Mu +3 sigma  strong and tophat background removal.

                    case 'moments_tri_first'
                        output_feature_mat_file_name = [path_to_qptiff slideID '_qupath_feature_enhanced_moments_tri_first_' prediction_name '_20201201.mat']; % Moments Trilevel First and tophat background removal.

                    case 'moments_tri_second'
                        output_feature_mat_file_name = [path_to_qptiff slideID '_qupath_feature_enhanced_moments_tri_second_' prediction_name '_20201201.mat']; % Moments Trilevel Second  and tophat background removal.

                    case 'moments_tri_first_non_zero'
                        output_feature_mat_file_name = [path_to_qptiff slideID '_qupath_feature_enhanced_moments_tri_first_non_zero_' prediction_name '_20201201.mat']; % Moments Trilevel First Non Zero and tophat background removal.

                    case 'moments_tri_second_non_zero'
                        output_feature_mat_file_name = [path_to_qptiff slideID '_qupath_feature_enhanced_moments_tri_second_non_zero_' prediction_name '_20201201.mat'];  % Moments Trilevel Second Non Zero and tophat background removal.

                        %Not so ideal methods per se:
                    case 'mu_3sigma_non_zero'
                        output_feature_mat_file_name = [path_to_qptiff slideID '_qupath_feature_enhanced_mu_3sigma_non_zero_' prediction_name '_20201201.mat']; % Mu +3 sigma non zero and tophat background removal.

                    case 'gmm_2'
                        output_feature_mat_file_name = [path_to_qptiff slideID '_qupath_feature_enhanced_gmm_2_' prediction_name '_20201201.mat']; % GMM 2 and tophat background removal.

                    case 'gmm_2_non_zero'
                        output_feature_mat_file_name = [path_to_qptiff slideID '_qupath_feature_enhanced_gmm_2_non_zero_' prediction_name '_20201201.mat']; %  GMM 2 non zero and tophat background removal.

                    case 'gmm_3'
                        output_feature_mat_file_name = [path_to_qptiff slideID '_qupath_feature_enhanced_gmm_3_' prediction_name '_20201201.mat']; % GMM 3 and tophat background removal.

                    case 'gmm_3_non_zero'
                        output_feature_mat_file_name = [path_to_qptiff slideID '_qupath_feature_enhanced_gmm_3_non_zero_' prediction_name '_20201201.mat']; % GMM 3 non zero and tophat background removal.

                    otherwise
                        fprintf('Please input one of the following detection methods. Exiting.\n');
                        fprintf('manual_gmm\n');
                        fprintf('manual_mean\n');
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

                switch lower(area_threshold_method)
                    case 'zero'
                        output_feature_mat_file_name = strrep(output_feature_mat_file_name,'.mat',strcat('_0.mat'));
                    case 'adaptive'
                        output_feature_mat_file_name = strrep(output_feature_mat_file_name,'.mat',strcat('_adaptive.mat'));
                end



                if(~isfile(output_feature_mat_file_name))
                    switch  threshold_type
                        case {'manual_gmm','manual_mean'}
                            fprintf('Using %s thresholding on Original QPTIFF within prediction mask of %s.\n',threshold_type,prediction_name);
                        otherwise
                            fprintf('Using %s thresholding on Tophat 27 sigma =2 processed image within prediction mask of %s.\n',threshold_type,prediction_name);
                    end

                    DAPI_mask =  watershed_and_combination(path_to_qptiff,slideID,infolder_from_qupath, outfolder_watershed, outfolder_tile_combined);

                    switch  threshold_type

                        case 'manual_gmm'
                            output_mat_data_file_name =[path_to_qptiff  slideID '_plot_ultivue_data_stats.mat'];
                            load(output_mat_data_file_name, 'threshold_list');
                            threshold_automated = threshold_list;
                            threshold_type_file_name_print='';

                        case 'manual_mean'
                            output_mat_data_file_name =[path_to_qptiff  slideID '_plot_ultivue_manual_mean_data_stats.mat'];
%                             load(output_mat_data_file_name, 'threshold_list');
                            threshold_automated = threshold_list;
                            threshold_type_file_name_print='manual_mean';

                        case {'rosin_non_zero_200','rosin_non_zero_400','rosin_non_zero','rosin_non_zero_800','rosin_non_zero_1200','rosin_non_zero_1600'}                            
                            temp_name = strrep(strcat('top_hat_',num2str(function_params.disk_radius,'%d'),'_','rosin_non_zero'),'.','_');
                            output_mat_data_file_name =[path_to_qptiff  slideID '_plot_ultivue_' temp_name '_ultivue_data_stats.mat'];
                            load(output_mat_data_file_name, 'threshold_automated');

                            threshold_type_file_name_print = strrep(strcat('top_hat_',num2str(function_params.disk_radius,'%d'),'_',threshold_type),'.','_');                            


                        otherwise
                            threshold_type_file_name_print = strrep(strcat('top_hat_',num2str(function_params.disk_radius,'%d'),'_',threshold_type),'.','_');                            
                            output_mat_data_file_name =[path_to_qptiff  slideID '_plot_ultivue_' threshold_type_file_name_print '_ultivue_data_stats.mat'];
                            load(output_mat_data_file_name, 'threshold_automated');

                            
                    end




                    if(isfile(measurement_mat_file_name))
                        tStart_load = tic;
                        fprintf('Loading prediction Nuclei Measurements from:\n%s\n',measurement_mat_file_name);
                        load(measurement_mat_file_name, 'prediction_nuclei_Measurements','channel_names','qptiff_name','kit_name','channel_index_list','total_tissue_area_in_pixel','total_tissue_area_in_mm',...
                            'chosen_threshold_value','chosen_method','chosen_area_mm');
                        tEnd_load= toc(tStart_load);
                        parse_time =0; %already done.

                        if(~isfile(qptiff_name)) % When we have run the measureements generation code at some other computer
                            %To sanity check the qptiff_name
                            imds = imageDatastore(path_to_qptiff,'FileExtensions', {'.qptiff'}) ;
                            qptiff_name =imds.Files{1};
                            clear imds;
                        end
                        fprintf('Time taken to load  prediction nuclei measurements  %d hours %d minutes and %2.2f seconds\n', floor(tEnd_load/3600),floor(rem(tEnd_load,3600)/60), rem(tEnd_load,60));

                    else

                        switch  threshold_type
                            case {'manual_gmm','manual_mean'}
                                fprintf('Reading prediction mask and WSI nuclei measurements for prediction nuclei measurements..\n');
                                WSI_measurement_mat_file_name =[path_to_qptiff slideID '_nuclei_measurements_20191231.mat']; %original nuclei measurements
                                load(WSI_measurement_mat_file_name, 'nuclei_Measurements','channel_names','qptiff_name','kit_name','channel_index_list');

                            otherwise
                                fprintf('Reading prediction mask and WSI nuclei measurements with background removal for prediction nuclei measurements..\n');
                                WSI_measurement_mat_file_name = [path_to_qptiff slideID '_nuclei_measurements_' str_name  '_20201201.mat']; %With tophat background removal in all channels.
                                load(WSI_measurement_mat_file_name, 'nuclei_Measurements','channel_names','qptiff_name','kit_name','channel_index_list');
                        end

                        WSI_nuclei_Measurements = nuclei_Measurements;
                        clear nuclei_Measurements;

                        tStart_load =tic;
                        prediction_mask = logical(imread(prediction_mask_file_name));
                        tEnd_load = toc(tStart_load);

                        fprintf('\nPrediction mask loaded in %s, now parsing for prediction DAPI mask and measurements\n',convert_tic_to_time(tEnd_load));

                        [parse_time,total_tissue_area_in_pixel,total_tissue_area_in_mm, prediction_nuclei_Measurements,chosen_threshold_value,chosen_method,chosen_area_mm] = define_prediction_DAPI_mask_with_measurements(DAPI_mask,WSI_nuclei_Measurements,prediction_mask,area_threshold_method);

                        fprintf('Regions of %s thresholded using %s method at %d (pixels) for region area of %1.2f mm^2 and DAPI area of %1.2f mm^2\n\n',prediction_name,chosen_method,chosen_threshold_value,chosen_area_mm,total_tissue_area_in_mm);
                        if(total_tissue_area_in_pixel==0)
                            fprintf('This prediction has no viable regions after thresholding with %s method)',area_threshold_method);
                            continue;
                        end

                        tStart_save = tic;
                        fprintf('Saving Nuclei Measurements\n');
                        save(measurement_mat_file_name, 'prediction_name','prediction_nuclei_Measurements','channel_names','qptiff_name','kit_name','channel_index_list','total_tissue_area_in_pixel','total_tissue_area_in_mm',...
                            'chosen_threshold_value','chosen_method','chosen_area_mm','-v7.3');
                        tEnd_save= toc(tStart_save);
                        fprintf('Time taken to save nuclei measurements  %d hours %d minutes and %2.2f seconds\n', floor(tEnd_save/3600),floor(rem(tEnd_save,3600)/60), rem(tEnd_save,60));

                    end



                    switch  threshold_type
                        case 'manual_gmm'
                            threshold_type_file_name_print  = strcat('_',prediction_name);

                        otherwise
                            threshold_type_file_name_print  = strcat(threshold_type_file_name_print,'_',prediction_name);
                    end





                    list_temp = [prediction_nuclei_Measurements{1}.MeanIntensity];
                    nuclei_count  = length(list_temp);
                    fprintf('#Num_nuclei in the prediction:%d\n',nuclei_count);

                    tStart_compute_qupath_feature = tic;

                    fprintf('Computing qupath feature from the prediction Nuclei Measurements\n');

                    nuclei_information.channel_names =channel_names;
                    nuclei_information.kit_name =kit_name;
                    nuclei_information.path_to_qptiff = path_to_qptiff;
                    nuclei_information.qptiff_name= qptiff_name;
                    nuclei_information.channel_index_list = channel_index_list;
                    nuclei_information.slideID = slideID;
                    nuclei_information.total_tissue_area_in_mm =total_tissue_area_in_mm;
                    nuclei_information.total_tissue_area_in_pixel =total_tissue_area_in_pixel;


                    for channel_index= channel_index_list

                        mean_data_vector = [prediction_nuclei_Measurements{channel_index}.MeanIntensity];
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

                    channel_data_2 = [prediction_nuclei_Measurements{2}.MeanIntensity];
                    channel_data_3 = [prediction_nuclei_Measurements{3}.MeanIntensity];
                    channel_data_4 = [prediction_nuclei_Measurements{4}.MeanIntensity];
                    channel_data_5 = [prediction_nuclei_Measurements{5}.MeanIntensity];

                    tStart_vec=tic;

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
                                mean_data_vector_all=[prediction_nuclei_Measurements{channel_index}.MeanIntensity];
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
                    DAPI_centroids = double(cat(1,prediction_nuclei_Measurements{1}.Centroid)); %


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



%                     radius=800; %Circle with 800 pixel radius. ~400 micron radius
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

                    switch lower(threshold_type)

                        case 'manual_gmm'
                            threshold_type_header = strcat('Original QPTIFF and Manual GMM');

                        case 'manual_mean'
                            threshold_type_header = strcat('Original QPTIFF and Manual Mean');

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
                            %                         inclusive_legend_char{inclusive_spatial_phenotype_index_i} = strcat(strrep(nuclei_information.phenotype_name{inclusive_spatial_phenotype_index_list(inclusive_spatial_phenotype_index_i)},'_',' '),', Count=',str_count,'; %age=',num2str((100*phenotype_i_centroid_count/nuclei_information.nuclei_count),'%2.2f'));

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
                    if(~isfile(filename_slide))
                        filename_slide ='Y:\Malay_Analysis_Prostate\Slide_ID_with_date_batch_recurrence_metastasis_1_3.csv'; %Permanent link batch 1 to 3
                    end
                    if(~isfile(filename_slide))
                        filename_slide ='W:\Malay_workspace\codes\Multiplex_Ultivue\_docs\Slide_ID_with_date_batch_recurrence_metastasis_1_3.csv'; %Permanent link batch 1 to 3
                    end
                    %                     phenotype_table_slide = readtable(filename_slide,'PreserveVariableNames',true);
                    phenotype_table_slide = readtable(filename_slide);
                    row_index = (string(phenotype_table_slide.Slide_ID) == string(extractBefore(slideID,'_S')));
                    if(sum(row_index(:)== 1))
                        grading = string(cell2mat(phenotype_table_slide.Grading(row_index)));
                        threshold_type_header = strcat(threshold_type_header,',',32,'Batch:',num2str(batch_id,'%d'),',',32,char(grading));
                    end


                    switch lower(prediction_name)
                        case {"he_g3"}
                            threshold_type_header_prediction = 'HE Gleason 3';

                        case {"he_g4"}
                            threshold_type_header_prediction = 'HE Gleason 4';

                        case {"he_g5"}
                            threshold_type_header_prediction ='HE Gleason 5';

                        case {"he_normal"}
                            threshold_type_header_prediction = 'HE Normal';

                        case {"he_stroma"}
                            threshold_type_header_prediction = 'HE Stroma';

                        case {"he_unkown"}
                            threshold_type_header_prediction = 'HE Unknown';
                        otherwise
                            %DO NOTHING
                    end

                    threshold_type_header_cell = {threshold_type_header;strcat(threshold_type_header_prediction,',',32,chosen_method,':',32,num2str(chosen_threshold_value,'%d'),',',32,...
                        'Area:',32,num2str(chosen_area_mm,'%1.2f'),32,'mm^2, Cell Area:',32,num2str(total_tissue_area_in_mm,'%1.2f'),32,'mm^2')};



                    switch lower(threshold_type)
                        case 'manual_gmm'
                            switch lower(area_threshold_method)
                                case 'zero'
                                    output_mat_ultivue_name =  [path_to_qptiff  slideID '_plot_ultivue' threshold_type_file_name_print '_0.mat'];
                                    output_mat_data_file_name =[path_to_qptiff  slideID '_plot_ultivue' threshold_type_file_name_print   '_0_ultivue_data_stats.mat'];
                                    output_fig_file_name = [path_to_qptiff  slideID '_plot_ultivue' threshold_type_file_name_print '_0.jpg'];

                                case 'adaptive'
                                    output_mat_ultivue_name =  [path_to_qptiff  slideID '_plot_ultivue' threshold_type_file_name_print '_adaptive.mat'];
                                    output_mat_data_file_name =[path_to_qptiff  slideID '_plot_ultivue' threshold_type_file_name_print   '_adaptive_ultivue_data_stats.mat'];
                                    output_fig_file_name = [path_to_qptiff  slideID '_plot_ultivue' threshold_type_file_name_print '_adaptive.jpg'];
                            end
                        otherwise
                            switch lower(area_threshold_method)
                                case 'zero'
                                    output_mat_ultivue_name =  [path_to_qptiff  slideID '_plot_ultivue_' threshold_type_file_name_print '_0.mat'];
                                    output_mat_data_file_name =[path_to_qptiff  slideID '_plot_ultivue_' threshold_type_file_name_print   '_0_ultivue_data_stats.mat'];
                                    output_fig_file_name = [path_to_qptiff  slideID '_plot_ultivue_' threshold_type_file_name_print '_0.jpg'];

                                case 'adaptive'
                                    output_mat_ultivue_name =  [path_to_qptiff  slideID '_plot_ultivue_' threshold_type_file_name_print '_adaptive.mat'];
                                    output_mat_data_file_name =[path_to_qptiff  slideID '_plot_ultivue_' threshold_type_file_name_print   '_adaptive_ultivue_data_stats.mat'];
                                    output_fig_file_name = [path_to_qptiff  slideID '_plot_ultivue_' threshold_type_file_name_print '_adaptive.jpg'];
                            end
                    end




                    save(output_mat_data_file_name,  'nuclei_information',   'kit_name_print',    'legend_char',    'inclusive_legend_char',    'threshold_type',  'idx_ultivue',  'qupath_feature_enhanced','threshold_automated','-v7.3'); % For future stats
                    save(output_mat_ultivue_name,'idx_ultivue','-v7.3');
                    save(output_feature_mat_file_name, 'qupath_feature_enhanced','nuclei_information','channel_names','qptiff_name','kit_name','threshold_list','total_tissue_area_in_pixel','total_tissue_area_in_mm','channel_index_list','-v7.3');

                    [Ly,Lx]=size(DAPI_mask);
                    plot_ultivue_phenotypes(output_fig_file_name,slideID,DAPI_centroids,idx_ultivue,ultivue_color_map,nuclei_information.nuclei_count,kit_name_print,legend_char,inclusive_legend_char,threshold_type_header_cell,Ly,Lx);
                    tEnd_dapi_fig  = toc(tStart_dapi_fig);
                    fprintf('Time taken to plot qupath feature enhanced is %d hours %d minutes and %2.2f seconds.\n', floor(tEnd_dapi_fig/3600),floor(rem(tEnd_dapi_fig,3600)/60), rem(tEnd_dapi_fig,60));

                    tEnd_compute_qupath_feature = toc(tStart_compute_qupath_feature);
                    fprintf('Time taken to compute qupath feature enhanced is %d hours %d minutes and %2.2f seconds.\n', floor(tEnd_compute_qupath_feature/3600),floor(rem(tEnd_compute_qupath_feature,3600)/60), rem(tEnd_compute_qupath_feature,60));


                    fprintf('All data processed and saved to:\n%s\n%s\n%s\n%s\n',output_mat_data_file_name,output_mat_ultivue_name,output_feature_mat_file_name,output_fig_file_name);

                    %                     table_header_names=["slide_ID","Times","Magnification_Index","Kit","Threshold_type","Prediction","parse_time","feature_time","Total_Time"];
                    %Add entry to table
                    row_time{1} = slideID;
                    row_time{2} = times;
                    row_time{3} = MagnificationIndex;
                    row_time{4} = kit_name;
                    row_time{5} = threshold_type;
                    row_time{6} = prediction_name;
                    row_time{7} = chosen_method;
                    row_time{8} = chosen_threshold_value;
                    row_time{9} = chosen_area_mm;
                    row_time{10} = total_tissue_area_in_mm;
                    row_time{11} = convert_tic_to_time(parse_time+tEnd_load);
                    row_time{12}= convert_tic_to_time(tEnd_compute_qupath_feature);
                    row_time{13} = convert_tic_to_time(parse_time +  tEnd_load + tEnd_compute_qupath_feature);
                    temp_table  = cell2table(row_time,'VariableNames',table_header_names);
                    Time_stamp_table = [Time_stamp_table;temp_table];

                    %Saving such that we have partial results while
                    %code runs

                    switch lower(area_threshold_method)
                        case 'zero'
                            output_csv_file_name =strcat(output_folder_path_mag,'Time_elapsed_',num2str(MagnificationIndex,'%d'),'_batch_',num2str(batch_id,'%d'),'_',threshold_type,'_prediction_qupath_feature_0_',file_suffix,'.csv');
                        case 'adaptive'
                            output_csv_file_name =strcat(output_folder_path_mag,'Time_elapsed_',num2str(MagnificationIndex,'%d'),'_batch_',num2str(batch_id,'%d'),'_',threshold_type,'_prediction_qupath_feature_adaptive_',file_suffix,'.csv');
                    end

                    writetable(Time_stamp_table, output_csv_file_name);

                else
                    fprintf('All data have already been saved to:\n%s\n',output_feature_mat_file_name);
                end

                tEnd_iter = toc(tStart_iter);
                fprintf('Time taken for one slide is %d hours %d minutes and %2.2f seconds.\n', floor(tEnd_iter/3600),floor(rem(tEnd_iter,3600)/60), rem(tEnd_iter,60));
            end
        end
    end
    tEnd = toc(tStart);
    fprintf('Time taken for all slide is %d hours %d minutes and %2.2f seconds.\n', floor(tEnd/3600),floor(rem(tEnd,3600)/60), rem(tEnd,60));
end