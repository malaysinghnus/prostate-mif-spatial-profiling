%Function to read all phenotypes in MAT format and then convert them to
%CSV format for use by SIgN
%INPUT
% batch_id,pattern,threshold_type,file_suffix
%OUTPUT

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020


function save_all_phenotypes_to_csv(batch_id,pattern,threshold_type_list,file_suffix)

    tStart = tic;

    table_header_names=["Patient_ID","Kit","Batch","Lx","Ly","Channel_Name_1","Channel_Name_2","Channel_Name_3","Channel_Name_4","Channel_Name_5",...
        "WSI_area_mm" ,"HE_G3_area_mm","HE_G4_area_mm","HE_G5_area_mm","HE_Normal_area_mm","HE_Stroma_area_mm",...
        "WSI_cell_count" ,"HE_G3_cell_count","HE_G4_cell_count","HE_G5_cell_count","HE_Normal_cell_count","HE_Stroma_cell_count",...
        "HE_G3_time","HE_G4_time","HE_G5_time","HE_Normal_time","HE_Stroma_time","Phenotype_detection_time", "Total_Time","Slide_ID"];


    table_header_expression_names=["Cell_ID","Centroid_X","Centroid_Y","Cell_Area_pixel", "Mean_Cell_Intensity_1","Mean_Cell_Intensity_2","Mean_Cell_Intensity_3","Mean_Cell_Intensity_4","Mean_Cell_Intensity_5",...
        "WSI_Index", "HE_G3_Index","HE_G4_Index","HE_G5_Index","HE_Normal_Index","HE_Stroma_Index"];

    table_header_detection_names=["Cell_ID","Centroid_X","Centroid_Y", "Channel_Positive_1", "Channel_Positive_2","Channel_Positive_3","Channel_Positive_4","Channel_Positive_5"];


    Time_stamp_table = cell2table(cell(0,length(table_header_names)), 'VariableNames', table_header_names);


    nf = java.text.DecimalFormat;
    area_threshold_method ='adaptive';
    disk_radius = 27;
    function_params.type='tophat';
    function_params.disk_radius=disk_radius;
    function_params.smooth=2;

    str_name = strrep(strcat('top_hat_',num2str(function_params.disk_radius,'%d')),'.','_');

    root_folder_out ='Z:\Malay_workspace\codes\Multiplex_Ultivue\IMCB_Prostate_Multiplex_Data_CSV\';
    slide_id_to_patient_id_csv_file ='G:\Malay_Analysis_Prostate\_docs\slide_id_to_patient_id.txt';

    phenotype_table_slide = readtable(slide_id_to_patient_id_csv_file,'PreserveVariableNames',true);



    min_index=3;

    [root_folder,folder_path,out_folder_path_watershed,out_folder_path_combined,max_index] = define_all_paths(batch_id);

    path_list = dir(folder_path);

    if(~isempty(pattern))
        %Selecting the patients for analysis.
        path_list_table = struct2table(path_list);
        name_list = table2array(path_list_table(1:end,1));
        all_index = 1:length(path_list);
        index_list = all_index(contains(name_list(:),pattern));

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

            fprintf('\n\nIn Folder : %s index=%d/%d\n', infolder_from_qupath,index,min(max_index,length(path_list)));
            fprintf('Out Watershed Folder : %s \n',outfolder_watershed);
            fprintf('Out Combined Folder : %s \n',outfolder_tile_combined);

            [threshold_list,kit_name,qptiff_folder_path] = define_threshold_and_path(outfolder_tile_combined,root_folder,batch_id);
            root_folder_in = 'Z:\Malay_workspace\codes\Multiplex_Ultivue\';
            switch batch_id
                case {1,2}
                    qptiff_folder_path_pdl1 =[root_folder_in 'Prostate_S2_PDL1_Nov_2019\'];
                    qptiff_folder_path_pd1 =[root_folder_in 'Prostate_S3_PD1_Nov_2019\'];
                    qptiff_folder_path_tact =[root_folder_in 'Prostate_S4_Tact_Nov_2019\'];

                case 3

                    qptiff_folder_path_pdl1 =[root_folder_in 'Prostate_S2_PDL1_July_2020\'];
                    qptiff_folder_path_pd1 =[root_folder_in 'Prostate_S3_PD1_July_2020\'];
                    qptiff_folder_path_tact =[root_folder_in 'Prostate_S4_Tact_July_2020\'];
            end


            switch lower(kit_name)
                case {'pd-l1','pdl1'}
                    qptiff_folder_path=qptiff_folder_path_pdl1;
                case {'pd-1','pd1'}
                    qptiff_folder_path=qptiff_folder_path_pd1;
                case {'t-act','tact'}
                    qptiff_folder_path =qptiff_folder_path_tact;
            end



            path_to_qptiff = strcat(qptiff_folder_path, path_list(index).name,filesep);
            slideID = path_list(index).name;
            slideID_use = extractBefore(slideID,'_S');

            row_index = (string(phenotype_table_slide.Slide_ID) == string(slideID_use));
            if(sum(row_index(:)== 1))
                patient_ID = string(cell2mat(phenotype_table_slide.Patient_ID(row_index)));
                threshold_type_header_info = strcat('Batch:',num2str(batch_id,'%d'),',',32,char(patient_ID),',');

            end
            fprintf("QPTIFF: %s\nSlide: %s and PatientID: %s\n",path_to_qptiff,slideID,patient_ID);
            fprintf("Threshold Info: %s\n",threshold_type_header_info);

            switch kit_name

                case{'pd-l1','pdl1'}
                    path_fig_out = [root_folder_out '\Prostate_S2_PDL1'];
                case{'pd-1','pd1'}
                    path_fig_out = [root_folder_out '\Prostate_S3_PD1'];
                case{'t-act','tact'}
                    path_fig_out = [root_folder_out '\Prostate_S4_Tact'];
            end
            path_csv_out = strcat(path_fig_out,filesep,patient_ID); %Slide specific folder

            if(~isfolder(path_csv_out))
                mkdir(path_csv_out);
            end

            output_ultivue_expression_csv =char(strcat(path_csv_out, filesep, patient_ID, '_cell_ultivue_expression.csv'));

%             if(~isfile(output_ultivue_expression_csv)) %If CSV are not already saved

                fprintf('Saving to File:%s \n\n',output_ultivue_expression_csv);
                qptiff_folder_path_HE = 'Z:\Malay_workspace\codes\Multiplex_Ultivue\Prostate_S1_HE_Nov_2019\';
                path_to_mat_HE_uint8 = strcat(qptiff_folder_path_HE,filesep,slideID_use,'_S1_HE_20x',filesep,slideID_use,'_S1_HE_20x_unit8.mat');

                %Check all paths
                if(isfile(path_to_mat_HE_uint8))
                    fprintf('File:%s OK\n\n',path_to_mat_HE_uint8);
                end

                DAPI_mask = watershed_and_combination(path_to_qptiff,slideID,infolder_from_qupath, outfolder_watershed, outfolder_tile_combined);
                [Ly,Lx]=size(DAPI_mask);

                fprintf('Reading prediction mask and WSI nuclei measurements with background removal for prediction nuclei measurements..\n');
                WSI_measurement_mat_file_name = [path_to_qptiff slideID '_nuclei_measurements_' str_name '_20201201.mat']; %With tophat background removal in all channels.
                load(WSI_measurement_mat_file_name, 'nuclei_Measurements','channel_names','qptiff_name','kit_name','channel_index_list');
                WSI_nuclei_Measurements = nuclei_Measurements;

                output_mat_data_file_name =[path_to_qptiff slideID '_plot_ultivue_data_stats.mat'];
                load(output_mat_data_file_name, 'nuclei_information','kit_name_print');


                prediction_folder = [path_to_qptiff 'output' filesep];
                prediction_mask_file_name_HE_G3 = strcat(prediction_folder,slideID,'_Prediction_HE_G3.tif');
                prediction_mask_file_name_HE_G4 = strcat(prediction_folder,slideID,'_Prediction_HE_G4.tif');
                prediction_mask_file_name_HE_G5 = strcat(prediction_folder,slideID,'_Prediction_HE_G5.tif');
                prediction_mask_file_name_HE_Normal = strcat(prediction_folder,slideID,'_Prediction_HE_Normal.tif');
                prediction_mask_file_name_HE_Stroma = strcat(prediction_folder,slideID,'_Prediction_HE_Stroma.tif');


                centroids = double(cat(1,WSI_nuclei_Measurements{1}.Centroid));
                centroid_count_size = length(centroids);
                centroid_count = centroid_count_size(1);

                centroid_y_vec = ceil(centroids(:,2));
                centroid_x_vec = ceil(centroids(:,1));




                measurement_mat_file_name = [path_to_qptiff slideID '_nuclei_measurements_' str_name '_HE_G3_20201201_adaptive.mat']; %With tophat background removal in all channels.
                [t_HE_G3,HE_G3_nuclei_count, DAPI_HE_G3_index, HE_G3_area_mm ]= define_prediction_DAPI_mask_CSV(DAPI_mask,prediction_mask_file_name_HE_G3,area_threshold_method,measurement_mat_file_name,centroid_y_vec,centroid_x_vec,centroid_count);

                measurement_mat_file_name = [path_to_qptiff slideID '_nuclei_measurements_' str_name '_HE_G4_20201201_adaptive.mat']; %With tophat background removal in all channels.
                [t_HE_G4,HE_G4_nuclei_count,DAPI_HE_G4_index, HE_G4_area_mm ]= define_prediction_DAPI_mask_CSV(DAPI_mask,prediction_mask_file_name_HE_G4,area_threshold_method,measurement_mat_file_name,centroid_y_vec,centroid_x_vec,centroid_count);

                measurement_mat_file_name = [path_to_qptiff slideID '_nuclei_measurements_' str_name '_HE_G5_20201201_adaptive.mat']; %With tophat background removal in all channels.
                [t_HE_G5,HE_G5_nuclei_count,DAPI_HE_G5_index, HE_G5_area_mm ]= define_prediction_DAPI_mask_CSV(DAPI_mask,prediction_mask_file_name_HE_G5,area_threshold_method,measurement_mat_file_name,centroid_y_vec,centroid_x_vec,centroid_count);

                measurement_mat_file_name = [path_to_qptiff slideID '_nuclei_measurements_' str_name '_HE_Normal_20201201_adaptive.mat']; %With tophat background removal in all channels.
                [t_HE_Normal,HE_Normal_nuclei_count,DAPI_HE_Normal_index, HE_Normal_area_mm ]= define_prediction_DAPI_mask_CSV(DAPI_mask,prediction_mask_file_name_HE_Normal,area_threshold_method,measurement_mat_file_name,centroid_y_vec,centroid_x_vec,centroid_count);

                measurement_mat_file_name = [path_to_qptiff slideID '_nuclei_measurements_' str_name '_HE_Stroma_20201201_adaptive.mat']; %With tophat background removal in all channels.
                [t_HE_Stroma,HE_Stroma_nuclei_count,DAPI_HE_Stroma_index, HE_Stroma_area_mm ] = define_prediction_DAPI_mask_CSV(DAPI_mask,prediction_mask_file_name_HE_Stroma,area_threshold_method,measurement_mat_file_name,centroid_y_vec,centroid_x_vec,centroid_count);

                
                area_vec = [WSI_nuclei_Measurements{1}.Area];

                channel_data_1 = [WSI_nuclei_Measurements{1}.MeanIntensity];
                channel_data_2 = [WSI_nuclei_Measurements{2}.MeanIntensity];
                channel_data_3 = [WSI_nuclei_Measurements{3}.MeanIntensity];
                channel_data_4 = [WSI_nuclei_Measurements{4}.MeanIntensity];
                channel_data_5 = [WSI_nuclei_Measurements{5}.MeanIntensity];



                nuclei_count = length(channel_data_5);
                fprintf('Num nuclei: %d\n',nuclei_count);

                cell_id_list = 1:nuclei_count;
                cell_id_list = cell_id_list';
                DAPI_index = true(nuclei_count,1);

                ultivue_expression_table = table(cell_id_list, centroid_x_vec,centroid_y_vec, area_vec, channel_data_1,channel_data_2,channel_data_3,channel_data_4,channel_data_5,...
                    DAPI_index,DAPI_HE_G3_index,DAPI_HE_G4_index,DAPI_HE_G5_index,DAPI_HE_Normal_index,DAPI_HE_Stroma_index,...
                    'VariableNames',table_header_expression_names);


                % %Save ultivue expression matrix
                writetable(ultivue_expression_table, output_ultivue_expression_csv);

                tStart_detect=tic;

                for threshold_id =1:length(threshold_type_list)
                    threshold_type = threshold_type_list{threshold_id};

                    threshold_type_file_name_print = strrep(strcat('top_hat_',num2str(function_params.disk_radius,'%d'),'_',threshold_type),'.','_');
                    output_mat_data_file_name =[path_to_qptiff slideID '_plot_ultivue_' threshold_type_file_name_print '_ultivue_data_stats.mat'];
                    load(output_mat_data_file_name, 'threshold_automated');



                    tStart_vec=tic;

                    fprintf('Channel 2 Thresholding method %s= %2.3f, Manual Threshold = %2.3f for %s.\n',threshold_type,threshold_automated(2), threshold_list(2),cell2mat(channel_names(2)));
                    fprintf('Channel 3 Thresholding method %s= %2.3f, Manual Threshold = %2.3f for %s.\n',threshold_type,threshold_automated(3), threshold_list(3),cell2mat(channel_names(3)));
                    fprintf('Channel 4 Thresholding method %s= %2.3f, Manual Threshold = %2.3f for %s.\n',threshold_type,threshold_automated(4), threshold_list(4),cell2mat(channel_names(4)));
                    fprintf('Channel 5 Thresholding method %s= %2.3f, Manual Threshold = %2.3f for %s.\n',threshold_type,threshold_automated(5), threshold_list(5),cell2mat(channel_names(5)));

                    fprintf('Computing 4 single phenotypes for binary TIF...\n\n');

                    index_vector_automated{1} = channel_data_2 >threshold_automated(2);
                    index_vector_automated{2} = channel_data_3 >threshold_automated(3);
                    index_vector_automated{3} = channel_data_4 >threshold_automated(4);
                    index_vector_automated{4} = channel_data_5 >threshold_automated(5);

                    tEnd_vec = toc(tStart_vec);
                    fprintf('Time taken for feature computation using index vectors %d hours %d minutes and %2.2f seconds \n', floor(tEnd_vec/3600),floor(rem(tEnd_vec,3600)/60), rem(tEnd_vec,60));
                    fprintf('\nFeature computed.\nSaving phenotypes to CSV...\n');

                    %Save phenotype matrix
                    phenotype_table = table(cell_id_list, centroid_x_vec,centroid_y_vec, DAPI_index, index_vector_automated{1},index_vector_automated{2},index_vector_automated{3},index_vector_automated{4},...
                        'VariableNames',table_header_detection_names);

                    output_phenotype_csv =char(strcat(path_csv_out, filesep, patient_ID, '_cell_ultivue_', threshold_type_file_name_print, '_phenotype.csv'));
                    writetable(phenotype_table, output_phenotype_csv);
                end

                tEnd_detect = toc(tStart_detect);
                tEnd_total = toc(tStart_iter);

                clear row_time;
                row_time{1} = patient_ID;
                row_time{2} = kit_name_print;
                row_time{3} = batch_id;
                row_time{4} = Lx;
                row_time{5} = Ly;

                row_time{6} = cell2mat(channel_names(1));
                row_time{7} = cell2mat(channel_names(2));
                row_time{8} = cell2mat(channel_names(3));
                row_time{9} = cell2mat(channel_names(4));
                row_time{10} = cell2mat(channel_names(5));


                row_time{11} = nuclei_information.total_tissue_area_in_mm;
                row_time{12} = HE_G3_area_mm;
                row_time{13} = HE_G4_area_mm;
                row_time{14} = HE_G5_area_mm ;
                row_time{15} = HE_Normal_area_mm ;
                row_time{16} = HE_Stroma_area_mm ;


                row_time{17} = nuclei_count;
                row_time{18} = HE_G3_nuclei_count;
                row_time{19} = HE_G4_nuclei_count;
                row_time{20} = HE_G5_nuclei_count;
                row_time{21} = HE_Normal_nuclei_count;
                row_time{22} = HE_Stroma_nuclei_count;

                row_time{23} = convert_tic_to_time(t_HE_G3);
                row_time{24} = convert_tic_to_time(t_HE_G4);
                row_time{25} = convert_tic_to_time(t_HE_G5);
                row_time{26} = convert_tic_to_time(t_HE_Normal);
                row_time{27} = convert_tic_to_time(t_HE_Stroma);
                row_time{28} = convert_tic_to_time(tEnd_detect);
                row_time{29} = convert_tic_to_time(tEnd_total);
                row_time{30} = slideID_use;

                clear temp_table;
                temp_table = cell2table(row_time,'VariableNames',table_header_names);
                Time_stamp_table = [Time_stamp_table;temp_table];

                %Saving such that we have partial results while
                %code runs
                output_csv_file_name =strcat('Z:\Malay_workspace\codes\Multiplex_Ultivue\IMCB_Prostate_Multiplex_Data_CSV\Patient_information_',num2str(batch_id,'%d'),'_csv_save_',file_suffix,'.csv');
                writetable(Time_stamp_table, output_csv_file_name);
%             end
            tEnd_iter = toc(tStart_iter);
            fprintf('Time taken for one slide is %d hours %d minutes and %2.2f seconds.\n', floor(tEnd_iter/3600),floor(rem(tEnd_iter,3600)/60), rem(tEnd_iter,60));
        end
    end
    Time_stamp_table_share = Time_stamp_table(:,1:22);
    output_csv_file_name =strcat('Z:\Malay_workspace\codes\Multiplex_Ultivue\IMCB_Prostate_Multiplex_Data_CSV\Shared_Patient_information_',num2str(batch_id,'%d'),'_csv_save_',file_suffix,'.csv');
    writetable(Time_stamp_table_share, output_csv_file_name);
    tEnd = toc(tStart);
    fprintf('Time taken for all slide is %d hours %d minutes and %2.2f seconds.\n', floor(tEnd/3600),floor(rem(tEnd,3600)/60), rem(tEnd,60));
end