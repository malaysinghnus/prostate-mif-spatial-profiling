% All rights reserved, Malay Singh, A*STAR, BII CVPD 2022
function run_to_save_threshold_curve_blur(batch_id, pattern,output_folder)
    tStart = tic;
    
    min_index=3;
    
    disk_radius = 27;
    function_params.type='gaussian';
    function_params.disk_radius=disk_radius;
    function_params.smooth=2;
    
    save_improved_qptiff =true;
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
    
            [threshold_list,kit_name,qptiff_folder_path] = define_threshold_and_path_for_manual_mean(outfolder_tile_combined,root_folder,batch_id);
            path_to_qptiff = strcat(qptiff_folder_path, path_list(index).name,filesep);
            %
            if(contains(function_params.type,'tophat'))
                qptiff_suffix = char(strcat(function_params.type,'_',num2str(function_params.disk_radius,'%d')));
            end
            if(contains(function_params.type,'adaptive'))
                qptiff_suffix =  char(strrep(strcat(function_params.type,'_',num2str(function_params.sensitivity,'%1.2f')),'.','_'));
    
            end
    
            if(contains(function_params.type,'gaussian'))
                qptiff_suffix = char(strcat(function_params.type,'_',num2str(function_params.smooth,'%d')));
            end
    
    
    
            path_to_qptiff = strcat(qptiff_folder_path, path_list(index).name,filesep);
            slideID = path_list(index).name;
            fprintf("QPTIFF: %s\nSlide: %s\n",path_to_qptiff,slideID);
    
            
            output_mat_data_file_name =[path_to_qptiff  slideID '_qupath_improved_' qptiff_suffix  '_threshold_curve_data.mat'];
            output_plot_file = strrep(output_mat_data_file_name,'_data.mat', '_plot.jpg');
            output_csv_file = strcat(output_folder,filesep, slideID, '_',qptiff_suffix, '_threshold_curve_plot.csv');
            title_plot = strcat('Threshold Curves For: ',32,strrep(slideID,'_',' '),32,'Blur (\sigma) ',num2str(function_params.smooth,'%1.2f'),')');
    
            if(~isfile(output_mat_data_file_name))
                tStart_compute = tic;
                fprintf('Computing threshold data and save to:\n  %s \n', output_mat_data_file_name);
                output_mask_tif_file_name = [path_to_qptiff filesep 'output' filesep path_list(index).name '_global_tissue_mask.tif'];
                Tissue_mask=imread(output_mask_tif_file_name); %Get the global tissue mask
                [tissue_Measurements,channel_names,qptiff_name,channel_index_list] = read_qptiff_compute_tissue_measurements_blur(path_to_qptiff,slideID,kit_name,Tissue_mask,function_params,save_improved_qptiff);
                save(output_mat_data_file_name, 'tissue_Measurements','channel_names','qptiff_name','kit_name','threshold_list','channel_index_list');
                fprintf('Saved to:\n  %s \nPlotting threshold data..\n%s\n', output_mat_data_file_name,output_plot_file);
                plot_threshold_curves(tissue_Measurements,channel_names,title_plot,output_plot_file,output_csv_file)
                tEnd_compute = toc(tStart_compute);
                fprintf('Time taken for one slide is %s \n', convert_tic_to_time(tEnd_compute));
            else
                fprintf('Loading: %s \nPlotting threshold data..\n%s\n', output_mat_data_file_name,output_plot_file);
                load(output_mat_data_file_name, 'tissue_Measurements','channel_names');
                plot_threshold_curves(tissue_Measurements,channel_names,title_plot,output_plot_file,output_csv_file)
            end
        end
        close all;
        tEnd_iter = toc(tStart_iter);
        fprintf('Time taken for one slide is %s \n', convert_tic_to_time(tEnd_iter));
    end
    tEnd = toc(tStart);
    fprintf('Time taken for all slide is %s \n', convert_tic_to_time(tEnd));
end