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
function run_detection_clean_scatter_plots_prediction(batch_id, pattern,threshold_type,area_threshold_method)

    disk_radius = 27;
    function_params.type='tophat';
    function_params.disk_radius=disk_radius;
    function_params.smooth=2;

    tStart = tic;

    min_index=3;

    [root_folder,folder_path,out_folder_path_watershed,out_folder_path_combined,max_index] = define_all_paths(batch_id);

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

            [threshold_list,kit_name,qptiff_folder_path] = define_threshold_and_path(outfolder_tile_combined,root_folder,batch_id);



            path_to_qptiff = strcat(qptiff_folder_path, path_list(index).name,filesep);
            slideID = path_list(index).name;

            fprintf("QPTIFF: %s\nSlide: %s\n",path_to_qptiff,slideID);


            %Find list of Predictions
            prediction_folder = [path_to_qptiff 'output' filesep];
            prediction_list = dir([prediction_folder '*_Prediction_*.tif']);
            %             tEnd_parse = toc(tStart_iter);


            %Loop over all predictions
            for prediction_index =1:length(prediction_list)
                prediction_mask_file_name  = strcat(prediction_folder,prediction_list(prediction_index).name);
                prediction_name = extractBefore(extractAfter(prediction_list(prediction_index).name,'_Prediction_'),'.tif');

                fprintf('Processing Prediction:- %s.\n',prediction_name);

                %Background removal with tophat =27 and  sigma 2
                %Mutually exclusive and exhaustive phenotypes with spatial distance matrix of  all Ultivue Phenotypes

                str_name = strrep(strcat('top_hat_',num2str(function_params.disk_radius,'%d')),'.','_');

                switch lower(area_threshold_method)
                    case 'zero'
                        measurement_mat_file_name = [path_to_qptiff slideID '_nuclei_measurements_' str_name '_' prediction_name '_20201201_0.mat']; %With tophat background removal in all channels.
                    case 'adaptive'
                        measurement_mat_file_name = [path_to_qptiff slideID '_nuclei_measurements_' str_name '_' prediction_name '_20201201_adaptive.mat']; %With tophat background removal in all channels.
                end


                switch lower(threshold_type)

                    case 'moments'
                        output_feature_mat_file_name = [path_to_qptiff slideID '_qupath_feature_enhanced_' prediction_name '_20201201.mat']; % Moments and tophat background removal.

                    case 'moments_non_zero'
                        output_feature_mat_file_name = [path_to_qptiff slideID '_qupath_feature_enhanced_moments_non_zero_' prediction_name '_20201201.mat']; % Moments non zero and tophat background removal.

                    case 'rosin'
                        output_feature_mat_file_name = [path_to_qptiff slideID '_qupath_feature_enhanced_rosin_' prediction_name '_20201201.mat']; % Rosin and tophat background removal.

                    case 'rosin_non_zero'
                        output_feature_mat_file_name = [path_to_qptiff slideID '_qupath_feature_enhanced_rosin_non_zero_' prediction_name '_20201201.mat']; % Rosin non zero and tophat background removal.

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



                if(isfile(output_feature_mat_file_name))


                    fprintf('All data have already been saved to:\n%s\n',output_feature_mat_file_name);

                    threshold_type_file_name_print = strrep(strcat('top_hat_',num2str(function_params.disk_radius,'%d'),'_',threshold_type),'.','_');


                    threshold_type_file_name_print  = strcat(threshold_type_file_name_print,'_',prediction_name);
                    switch lower(area_threshold_method)
                        case 'zero'

                            output_mat_data_file_name =[path_to_qptiff  slideID '_plot_ultivue_' threshold_type_file_name_print   '_0_ultivue_data_stats.mat'];
                            output_fig_file_name = [path_to_qptiff  slideID '_plot_ultivue_' threshold_type_file_name_print '_0.jpg'];

                        case 'adaptive'

                            output_mat_data_file_name =[path_to_qptiff  slideID '_plot_ultivue_' threshold_type_file_name_print   '_adaptive_ultivue_data_stats.mat'];
                            output_fig_file_name = [path_to_qptiff  slideID '_plot_ultivue_' threshold_type_file_name_print '_adaptive.jpg'];
                    end

                    load(measurement_mat_file_name, 'prediction_name','prediction_nuclei_Measurements','channel_names','kit_name','channel_index_list','total_tissue_area_in_pixel','total_tissue_area_in_mm',...
                        'chosen_threshold_value','chosen_method','chosen_area_mm');
                    load(output_mat_data_file_name,  'nuclei_information',   'kit_name_print',    'legend_char',    'inclusive_legend_char',    'threshold_type',  'idx_ultivue',  'qupath_feature_enhanced','threshold_automated'); % For future stats

                    load(output_feature_mat_file_name, 'nuclei_information','channel_names','kit_name','threshold_list','total_tissue_area_in_pixel','total_tissue_area_in_mm','channel_index_list');



                    DAPI_centroids = double(cat(1,prediction_nuclei_Measurements{1}.Centroid)); %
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

                    switch lower(threshold_type)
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

                    filename_slide ='G:\Malay_Analysis_Prostate\_docs\Slide_ID_with_date_batch_recurrence_metastasis_1_3.csv';  %Permanent link batch 1 to 3
                    if(~isfile(filename_slide))
                        filename_slide ='D:\codes\Multiplex_Ultivue\_docs\Slide_ID_with_date_batch_recurrence_metastasis_1_3.csv'; %Permanent link batch 1 to 3
                    end
                    if(~isfile(filename_slide))
                        filename_slide ='Y:\Malay_Analysis_Prostate\Slide_ID_with_date_batch_recurrence_metastasis_1_3.csv'; %Permanent link batch 1 to 3
                    end
                    %                     phenotype_table_slide = readtable(filename_slide,'PreserveVariableNames',true);
                    phenotype_table_slide = readtable(filename_slide);
                    row_index = (string(phenotype_table_slide.Slide_ID) == string(extractBefore(slideID,'_S')));
                    if(sum(row_index(:)== 1))
                        grading = string(cell2mat(phenotype_table_slide.Grading(row_index)));
                        threshold_type_header = strcat(threshold_type_header,',',32,'Batch:',num2str(batch_id,'%d'),',',32,char(grading));
                    end



                    threshold_type_header_cell = {threshold_type_header;strcat(threshold_type_header_prediction,',',32,chosen_method,':',32,num2str(chosen_threshold_value,'%d'),',',32,...
                        'Area:',32,num2str(chosen_area_mm,'%1.2f'),32,'mm^2, Cell Area:',32,num2str(total_tissue_area_in_mm,'%1.2f'),32,'mm^2')};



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



                    %plotting ultivue

                    [newDefaultColors_gradient,~]=colorGradient([1 0 1 ],[0 0.5 0.5],nuclei_information.spatial_phenotype_count-4);
                    ultivue_color_map = [0 0 0 ; 0 1 0 ; 1 1 0 ;1 0 0 ; 0 1 1 ;newDefaultColors_gradient];  % Black, Green, Yellow, Red, Cyan, Magenta to Faint Cyan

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


                    imds = imageDatastore(path_to_qptiff,'FileExtensions', {'.qptiff'}) ;
                    qptiff_name =imds.Files{1};

                    VPIO = VectraPolarisIO(qptiff_name) ;
                    VPIO.Filters.Markers = VPIO.filter2marker(kit_name,VPIO.Filters.Name) ;
                    fprintf('QPTIFF Name:  %s\n' , qptiff_name);
                    target_WSI_prediction_size= [VPIO.ImSize(1:2)];
                    Ly = target_WSI_prediction_size(1);
                    Lx = target_WSI_prediction_size(2);

                    plot_ultivue_phenotypes(output_fig_file_name,slideID,DAPI_centroids,idx_ultivue,ultivue_color_map,nuclei_information.nuclei_count,kit_name_print,legend_char,inclusive_legend_char,threshold_type_header_cell,Ly,Lx);
                    plot_ultivue_phenotypes_without_legend(output_fig_file_name,slideID,DAPI_centroids,idx_ultivue,ultivue_color_map,nuclei_information.nuclei_count,kit_name_print,legend_char,inclusive_legend_char,threshold_type_header_cell,Ly,Lx);

                else
                    fprintf('Data not saved  in %s\n',output_feature_mat_file_name);
                end

                tEnd_iter = toc(tStart_iter);
                fprintf('Time taken for one slide is %d hours %d minutes and %2.2f seconds.\n', floor(tEnd_iter/3600),floor(rem(tEnd_iter,3600)/60), rem(tEnd_iter,60));
            end
        end
    end
    tEnd = toc(tStart);
    fprintf('Time taken for all slide is %d hours %d minutes and %2.2f seconds.\n', floor(tEnd/3600),floor(rem(tEnd,3600)/60), rem(tEnd,60));
end