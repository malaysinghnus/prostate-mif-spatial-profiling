%Function  to do cleaner scatter plots for various automated thresholding
%method
%Tophat 27 sigma 2 images are processed.
% Ultivue features are loaded and plots
%INPUT
%batch_id: Batch ID for the data
% pattern: slideID of slides to process
% threshold type: automated thresholding method, the methods are as defined
% on 11 Feb 2021.

%OUTPUT
% Saved to location same as original qptiff.

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020
function run_detection_clean_scatter_plots_overlaid_prediction(batch_id, pattern,threshold_type,area_threshold_method)

    disk_radius = 27;

    function_params.type='tophat';
    function_params.disk_radius=disk_radius;
    function_params.smooth=2;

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




            imds = imageDatastore(path_to_qptiff,'FileExtensions', {'.qptiff'}) ;
            qptiff_name =imds.Files{1};

            fprintf("QPTIFF folder: %s\nSlide: %s\nQPTIFF:\n%s\n",path_to_qptiff,slideID,qptiff_name);

            VPIO = VectraPolarisIO(qptiff_name) ;
            VPIO.Filters.Markers = VPIO.filter2marker(kit_name,VPIO.Filters.Name) ;
            fprintf('QPTIFF Name:  %s\n' , qptiff_name);
            target_WSI_prediction_size= [VPIO.ImSize(1:2)];
            Ly = target_WSI_prediction_size(1);
            Lx = target_WSI_prediction_size(2);


            path_to_qptiff_tophat = strcat(path_to_qptiff,filesep,'output',filesep);

            imds_tophat = imageDatastore(path_to_qptiff_tophat,'FileExtensions', {'.qptiff'}) ;
            for index_t = 1:length(imds_tophat.Files)
                if(contains(imds_tophat.Files{index_t},'qupath_improved_tophat_27'))

                    qptiff_name_tophat =imds_tophat.Files{index_t};
                    break;
                end
            end

            qptiff_name_to_read = qptiff_name_tophat;

            DAPI_mask =  watershed_and_combination(path_to_qptiff,slideID,infolder_from_qupath, outfolder_watershed, outfolder_tile_combined);


            %Background removal with tophat =27 and  sigma 2
            %Mutually exclusive and exhaustive phenotypes with spatial distance matrix of  all Ultivue Phenotypes

            str_name = strrep(strcat('top_hat_',num2str(function_params.disk_radius,'%d')),'.','_');

            measurement_mat_file_name = [path_to_qptiff slideID '_nuclei_measurements_' str_name  '_20201201.mat']; %With tophat background removal in all channels.


            switch lower(threshold_type)

                case 'manual_gmm'
                    qptiff_name_to_read = qptiff_name;
                    measurement_mat_file_name =[path_to_qptiff slideID '_nuclei_measurements_20191231.mat']; %original nuclei measurements
                    output_feature_mat_file_name = [path_to_qptiff slideID '_qupath_feature_enhanced_20200820.mat']; %Mutually exclusive and exhaustive phenotypes with spatial distance matrix of Exclusive panCK with each Ultivue Phenotypes



                case 'manual_mean'
                    qptiff_name_to_read = qptiff_name;
                    measurement_mat_file_name =[path_to_qptiff slideID '_nuclei_measurements_20191231.mat']; %original nuclei measurements
                    output_feature_mat_file_name = [path_to_qptiff slideID '_qupath_feature_enhanced_20220501.mat']; %Mutually exclusive and exhaustive phenotypes with spatial distance matrix of Exclusive panCK with each Ultivue Phenotypes


                case 'moments'

                    output_feature_mat_file_name = [path_to_qptiff slideID '_qupath_feature_enhanced_20201201.mat']; % Moments and tophat background removal.

                case 'moments_non_zero'
                    output_feature_mat_file_name = [path_to_qptiff slideID '_qupath_feature_enhanced_moments_non_zero_20201201.mat']; % Moments non zero and tophat background removal.

                case 'rosin'
                    output_feature_mat_file_name = [path_to_qptiff slideID '_qupath_feature_enhanced_rosin_20201201.mat']; % Rosin and tophat background removal.

                case 'rosin_non_zero'
                    output_feature_mat_file_name = [path_to_qptiff slideID '_qupath_feature_enhanced_rosin_non_zero_20201201.mat']; % Rosin non zero and tophat background removal.

                case 'mu_3sigma'
                    output_feature_mat_file_name = [path_to_qptiff slideID '_qupath_feature_enhanced_mu_3sigma_20201201.mat']; % Mu +3 sigma and tophat background removal.

                case 'mu_3sigma_moderate'
                    output_feature_mat_file_name = [path_to_qptiff slideID '_qupath_feature_enhanced_mu_3sigma_moderate_20201201.mat']; % Mu +3 sigma  moderate and tophat background removal.

                case 'mu_3sigma_strong'
                    output_feature_mat_file_name = [path_to_qptiff slideID '_qupath_feature_enhanced_mu_3sigma_strong_20201201.mat']; % Mu +3 sigma  moderate and tophat background removal.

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
                    fprintf('manual_gmm\n');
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

            if(isfile(output_feature_mat_file_name))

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
                    fprintf('No saved Nuclei Measurements at:\n%s\n Skipping..,',measurement_mat_file_name);
                    continue;
                end
                list_temp = [nuclei_Measurements{1}.MeanIntensity];
                nuclei_count  = length(list_temp);
                fprintf('#Num_nuclei:%d\n',nuclei_count);


                fprintf('Plotting  qupath features..\n');

                DAPI_centroids = double(cat(1,nuclei_Measurements{1}.Centroid)); %


                switch lower(threshold_type)

                    case 'manual_gmm'

                        %Original QPTIFF with no processing
                        %Mutually exclusive and exhaustive phenotypes with spatial distance matrix of  all Ultivue Phenotypes

                        output_fig_file_name = [path_to_qptiff  slideID '_plot_ultivue.jpg'];
                        output_mat_data_file_name =[path_to_qptiff  slideID '_plot_ultivue_data_stats.mat'];


                    case 'manual_mean'
                        %Original QPTIFF with no processing
                        %Mutually exclusive and exhaustive phenotypes with spatial distance matrix of  all Ultivue Phenotypes


                        output_fig_file_name = [path_to_qptiff  slideID '_plot_ultivue_manual_mean.jpg'];
                        output_mat_data_file_name =[path_to_qptiff  slideID '_plot_ultivue_manual_mean_data_stats.mat'];


                    otherwise

                        %                 if(~contains(threshold_type,'manual_gmm'))
                        %Background removal with tophat =27 and  sigma 2
                        %Mutually exclusive and exhaustive phenotypes with spatial distance matrix of  all Ultivue Phenotypes

                        threshold_type_file_name_print = strrep(strcat('top_hat_',num2str(function_params.disk_radius,'%d'),'_',threshold_type),'.','_');
                        output_fig_file_name = [path_to_qptiff  slideID '_plot_ultivue_' threshold_type_file_name_print '.jpg'];
                        output_mat_data_file_name =[path_to_qptiff  slideID '_plot_ultivue_' threshold_type_file_name_print '_ultivue_data_stats.mat'];

                        %                 else



                end

                load(output_mat_data_file_name,  'nuclei_information','kit_name_print',  'idx_ultivue','qupath_feature_enhanced');

                tStart_dapi_fig  =tic;

                non_ultivue_count = nuclei_information.nuclei_count;

                for spatial_phenotype_index_i =1:nuclei_information.spatial_phenotype_count+1
                    legend_char{spatial_phenotype_index_i} = 'Not_assigned';
                end

                nf = java.text.DecimalFormat;
                for spatial_phenotype_index_i =1:nuclei_information.spatial_phenotype_count
                    phenotype_i_centroid_count = qupath_feature_enhanced(nuclei_information.spatial_phenotype_index_list(spatial_phenotype_index_i));
                    if(phenotype_i_centroid_count >0)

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

                    case 'rosin_non_zero'
                        threshold_type_header = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'Rosin Non Zero');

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

                %plotting ultivue phenotypes

                [newDefaultColors_gradient,~]=colorGradient([1 0 1 ],[0 0.5 0.5],nuclei_information.spatial_phenotype_count-4);
                 ultivue_color_map = [0 0 0 ; 0 1 0 ; 1 1 0 ;1 0 0 ; 0 1 1 ;newDefaultColors_gradient];  % Black, Green, Yellow, Red, Cyan, Magenta to Faint Cyan
%                 ultivue_color_map = [0.3 0.3 0.3 ; 0 1 0 ; 1 1 0 ;1 0 0 ; 0 1 1 ;newDefaultColors_gradient];  % Gray, Green, Yellow, Red, Cyan, Magenta to Faint Cyan

                %check for phenotypes with no detection. update the colormap and
                %legend accordingly.
                legend_index=1;
                clear ultivue_color_map_updated legend_char_updated
                for spatial_phenotype_index_i =1:nuclei_information.spatial_phenotype_count+1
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

                %Finding grading and batch id for scatter plot
                filename_slide ='G:\Malay_Analysis_Prostate\_docs\Slide_ID_with_date_batch_1_3.csv';  %Permanent link batch 1 to 3
                if(~isfile(filename_slide))
                    filename_slide ='D:\codes\Multiplex_Ultivue\_docs\Slide_ID_with_date_batch_1_3.csv'; %Permanent link batch 1 to 3
                end
                phenotype_table_slide = readtable(filename_slide,'PreserveVariableNames',true);
                row_index = (string(phenotype_table_slide.Slide_ID) == string(extractBefore(slideID,'_S')));
                if(sum(row_index(:)== 1))
                    grading = string(cell2mat(phenotype_table_slide.Grading(row_index)));
                    threshold_type_header_info = strcat('Batch:',num2str(batch_id,'%d'),',',32,char(grading),',');
                else
                    threshold_type_header_info='NA,';
                end

                %                 threshold_type_header  = strcat(threshold_type_header,',',32,'WSI, Cell Area:',32,num2str(nuclei_information.total_tissue_area_in_mm,'%1.2f'),32,'mm^2');

                threshold_type_header_cell = {threshold_type_header;strcat(threshold_type_header_info,32,'WSI, Cell Area:',32,num2str(nuclei_information.total_tissue_area_in_mm,'%1.2f'),32,'mm^2')};
                
                output_fig_file_name_gray = strrep(output_fig_file_name,'.jpg','_gray.jpg');
                ultivue_color_map_gray = ultivue_color_map;
                ultivue_color_map_gray(1,:) = [0.3 0.3 0.3];
                plot_ultivue_phenotypes(output_fig_file_name_gray,slideID,DAPI_centroids,idx_ultivue,ultivue_color_map_gray,nuclei_information.nuclei_count,kit_name_print,legend_char,inclusive_legend_char,threshold_type_header_cell,Ly,Lx);
                plot_ultivue_phenotypes_without_legend(output_fig_file_name,slideID,DAPI_centroids,idx_ultivue,ultivue_color_map,nuclei_information.nuclei_count,kit_name_print,legend_char,inclusive_legend_char,threshold_type_header_cell,Ly,Lx);
                plot_ultivue_phenotypes_overlaid_prediction(output_fig_file_name,slideID,DAPI_centroids,idx_ultivue,ultivue_color_map,nuclei_information.nuclei_count,kit_name_print,legend_char,inclusive_legend_char,threshold_type_header_cell,path_to_qptiff,area_threshold_method,qptiff_name_to_read,kit_name,DAPI_mask,threshold_type);

                clear VPIO;
                tEnd_dapi_fig  = toc(tStart_dapi_fig);


                fprintf('Time taken to plot qupath feature enhanced is %d hours %d minutes and %2.2f seconds.\n', floor(tEnd_dapi_fig/3600),floor(rem(tEnd_dapi_fig,3600)/60), rem(tEnd_dapi_fig,60));
                fprintf('All plots saved to:\n%s\n%s\n%s\n',output_fig_file_name);
            else
                fprintf('All data not saved yet to:\n%s\n',output_feature_mat_file_name);
            end

            tEnd_iter = toc(tStart_iter);
            fprintf('Time taken for one slide is %d hours %d minutes and %2.2f seconds.\n', floor(tEnd_iter/3600),floor(rem(tEnd_iter,3600)/60), rem(tEnd_iter,60));
        end
    end
    tEnd = toc(tStart);
    fprintf('Time taken for all slide is %d hours %d minutes and %2.2f seconds.\n', floor(tEnd/3600),floor(rem(tEnd,3600)/60), rem(tEnd,60));
end