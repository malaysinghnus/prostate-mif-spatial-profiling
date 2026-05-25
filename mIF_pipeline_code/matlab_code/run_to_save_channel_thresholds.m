% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020
function run_to_save_channel_thresholds(batch_id, pattern,threshold_type,MagnificationIndex,area_threshold_method,file_suffix)

output_folder_path='Z:\Malay_workspace\codes\Multiplex_Ultivue\HE_prediction_merging_data_20210311\';

if(~isfolder(output_folder_path))
    output_folder_path='Y:\Malay_Analysis_Prostate\HE_prediction_merging_data_20210311\';
end
if(~isfolder(output_folder_path))
    output_folder_path='W:\Malay_workspace\codes\Multiplex_Ultivue\HE_prediction_merging_data_20210311\';
end


%     output_folder_path='D:\Malay_Analysis_Prostate\HE_prediction_merging_data_20210311\';
%     output_folder_path='Y:\Malay_Analysis_Prostate\HE_prediction_merging_data_20210311\';
times = 2^(MagnificationIndex-1);
output_folder_path_mag = strcat(output_folder_path, 'By_',num2str(times,'%d'),filesep);
times = 2^(MagnificationIndex-1);
table_header_names=["slide_ID","Times","Magnification_Index","Kit","Threshold_type","DAPI_thres","Channel_2_Threshold","Channel_3_Threshold","Channel_4_Threshold","Channel_5_Threshold"];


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

        [threshold_list,kit_name,qptiff_folder_path] = define_threshold_and_path_for_manual_mean(outfolder_tile_combined,root_folder,batch_id);



        path_to_qptiff = strcat(qptiff_folder_path, path_list(index).name,filesep);
        slideID = path_list(index).name;

        fprintf("QPTIFF: %s\nSlide: %s\n",path_to_qptiff,slideID);




        str_name = strrep(strcat('top_hat_',num2str(function_params.disk_radius,'%d')),'.','_');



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



%         fprintf('All data processed and saved to:\n%s\n%s\n%s\n%s\n',output_mat_data_file_name,output_mat_ultivue_name,output_feature_mat_file_name,output_fig_file_name);

        %                     table_header_names=["slide_ID","Times","Magnification_Index","Kit","Threshold_type","Prediction","parse_time","feature_time","Total_Time"];
        %Add entry to table
        row_time{1} = slideID;
        row_time{2} = times;
        row_time{3} = MagnificationIndex;
        row_time{4} = kit_name;
        row_time{5} = threshold_type;
        row_time{6} = threshold_automated(1);
        row_time{7} = threshold_automated(2);
        row_time{8} = threshold_automated(3);
        row_time{9} = threshold_automated(4);
        row_time{10} = threshold_automated(5);

        temp_table  = cell2table(row_time,'VariableNames',table_header_names);
        Time_stamp_table = [Time_stamp_table;temp_table];

        %Saving such that we have partial results while
        %code runs

        switch lower(area_threshold_method)
            case 'zero'
                output_csv_file_name =strcat(output_folder_path_mag,'Thresholds_',num2str(MagnificationIndex,'%d'),'_batch_',num2str(batch_id,'%d'),'_',threshold_type,'_prediction_qupath_feature_0_',file_suffix,'.csv');
            case 'adaptive'
                output_csv_file_name =strcat(output_folder_path_mag,'Thresholds_',num2str(MagnificationIndex,'%d'),'_batch_',num2str(batch_id,'%d'),'_',threshold_type,'_prediction_qupath_feature_adaptive_',file_suffix,'.csv');
        end

        writetable(Time_stamp_table, output_csv_file_name);

    end

    tEnd_iter = toc(tStart_iter);
    fprintf('Time taken for one slide is %d hours %d minutes and %2.2f seconds.\n', floor(tEnd_iter/3600),floor(rem(tEnd_iter,3600)/60), rem(tEnd_iter,60));
end

tEnd = toc(tStart);
fprintf('Time taken for all slide is %d hours %d minutes and %2.2f seconds.\n', floor(tEnd/3600),floor(rem(tEnd,3600)/60), rem(tEnd,60));
end