% Function to plot detection data
%INPUT
%batch_id: Batch ID for the data
% pattern: slideID of slides to process
%OUTPUT
% Plots are saved to location same as original qptiff.

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function run_to_plot_detection_data(batch_id,pattern)
    
    min_index =3;
    [root_folder,folder_path,out_folder_path_watershed,out_folder_path_combined,max_index] = define_all_paths(batch_id);
    path_list = dir(folder_path);

    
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

    % for sensitivity=[0.5,0.2]
    %
    % disk_list = [21,31];
    %


    for index=index_list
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

            %         Define the list of mat files with all idx_ultivue

            %             [index_vector_merged, idx_list,name_list,file_name_list] = find_detection_list (path_to_qptiff);

            consolidated_data = find_detection_data(path_to_qptiff);



            %Define Inclusive and Exclusive pairs for each channel
            spatial_phenotype_index_list = [16:19,30];  %Exclusive and Negative
            switch lower(kit_name)
                case{'pd-l1','pdl1'}
                    kit_name_print = 'PD-L1';
                    %                     spatial_phenotype_index_list = [16:19,23,25];

                case{'pd-1','pd1'}
                    kit_name_print = 'PD-1';
                    %                     spatial_phenotype_index_list = [16:21,23,26];

                case{'t-act','tact'}
                    kit_name_print = 'T-act';
                    %                     spatial_phenotype_index_list = [16:23,26];

            end
            spatial_phenotype_count = length(spatial_phenotype_index_list);

            %             inclusive_spatial_phenotype_index_list = [1:15,30];
            inclusive_spatial_phenotype_index_list = [1:4,91]; %Inclusive and non-ultivue
            inclusive_spatial_phenotype_count = length(inclusive_spatial_phenotype_index_list);

            phenotype_name = get_phenotype_name(kit_name);
            phenotype_name{91} = 'Non_Ultivue';

            for idx_i = 1:spatial_phenotype_count
                phenotype_exclusive_names{idx_i} = phenotype_name{spatial_phenotype_index_list(idx_i)};
            end

            for idx_i = 1:inclusive_spatial_phenotype_count
                phenotype_inclusive_names{idx_i} = phenotype_name{inclusive_spatial_phenotype_index_list(idx_i)};
            end

            column_names=["Method","Nuclei_Count",phenotype_inclusive_names,phenotype_exclusive_names];

            phenotype_data_table = cell2table(cell(0,length(column_names)), 'VariableNames', column_names);



            for counter=1:consolidated_data.counter
                cc=1;
                row_data{cc} = consolidated_data.combined_name_list{counter};
                cc = cc+1;
                                row_data{cc}= consolidated_data.combined_nuclei_information{counter}.nuclei_information.nuclei_count;
                                cc = cc+1;
                for idx_i = 1:spatial_phenotype_count
                    row_data{cc} = consolidated_data.combined_qupath_feature_enhanced_list{counter}.qupath_feature_enhanced(inclusive_spatial_phenotype_index_list(idx_i)) ;
                    cc = cc+1;
                end

                for idx_i = 1:inclusive_spatial_phenotype_count

                    row_data{cc} = consolidated_data.combined_qupath_feature_enhanced_list{counter}.qupath_feature_enhanced(spatial_phenotype_index_list(idx_i)) ;

                    cc = cc+1;
                end
                clear temp_table
                temp_table =cell2table(row_data,'VariableNames',column_names);
                phenotype_data_table = [phenotype_data_table;temp_table];
                
            end
            
            phenotype_data_table=sortrows(phenotype_data_table,'Method','ascend');

            %Save to CSV
            output_csv_file_name =[path_to_qptiff 'Consolidated_phenotype_ultivue_data_stats.csv'];
            writetable(phenotype_data_table, output_csv_file_name);
            
            %Plots
            output_fig_file_name =[path_to_qptiff 'Consolidated_phenotype_ultivue_data_stats_plot'];
            plot_ultivue_stats(output_fig_file_name,phenotype_data_table);
            
            clear combined_name_list combined_file_name_list combined_idx_list combined_qupath_feature_enhanced_list combined_threshold_data_list combined_nuclei_information combined_kit_name_print combined_legend_char combined_inclusive_legend_char combined_threshold_type;
            fprintf("Done\n");
            tEnd_iter = toc(tStart_iter);
            fprintf('Time taken for saving and plotting %s is %s (hh:mm:ss).\n',slideID, convert_tic_to_time(tEnd_iter));
            
        end
    end
end
