% Function to save and plot FL histogram data
%INPUT
%batch_id: Batch ID for the data
% pattern: slideID of slides to process
%OUTPUT
% Plots and mat files are saved to location same as original qptiff.

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function save_plot_FL_histogram_consolidated(batch_id,pattern)

    tStart_func = tic;
    
    [root_folder,folder_path,out_folder_path_watershed,out_folder_path_combined,max_index] = define_all_paths(batch_id);
    
    %
    %     %Save to MAT
    %     output_consolidated_mat_file_name =[root_folder  filesep 'Consolidated_histogram_data_batch_' num2str(batch_id,'%d') '.mat'];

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
    
    
    counter_PDL1 =1;
    counter_PD1 =1;
    counter_Tact =1;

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
            %Save to MAT
            output_mat_file_name =[path_to_qptiff slideID '_' 'histogram_data.mat'];


            if(~isfile(output_mat_file_name))
                fprintf('Not found %s \n' ,output_mat_file_name);
                return;
            else
                fprintf('Loading histogram data %s \n' ,output_mat_file_name);
                load(output_mat_file_name,'pixel_information', 'channel_names');

                switch lower(kit_name)
                    case{'pd-l1','pdl1'}
                        consolidated_data_PDL1{counter_PDL1}.pixel_information =pixel_information;
                        consolidated_data_PDL1{counter_PDL1}.channel_names = channel_names;
                        consolidated_data_PDL1{counter_PDL1}.slideID = slideID;
                        counter_PDL1 = counter_PDL1+1;

                    case{'pd-1','pd1'}

                        consolidated_data_PD1{counter_PD1}.pixel_information =pixel_information;
                        consolidated_data_PD1{counter_PD1}.channel_names = channel_names;
                        consolidated_data_PD1{counter_PD1}.slideID = slideID;
                        counter_PD1 = counter_PD1+1;
                    case{'t-act','tact'}

                        consolidated_data_Tact{counter_Tact}.pixel_information =pixel_information;
                        consolidated_data_Tact{counter_Tact}.channel_names = channel_names;
                        consolidated_data_Tact{counter_Tact}.slideID = slideID;
                        counter_Tact = counter_Tact+1;
                end
                clear  masked_pixel_information pixel_information channel_names
            end




            fprintf("Done\n");
            clear masked_pixel_information pixel_information

            tEnd_iter = toc(tStart_iter);
            fprintf('Time taken for saving and plotting %s is %s (hh:mm:ss).\n',slideID, convert_tic_to_time(tEnd_iter));
        end
    end

    %Saving data
    switch batch_id 
        case {1,2}
            
            qptiff_folder_path =[root_folder  'Prostate_S2_PDL1_Nov_2019\'];
            output_consolidated_mat_file_name = [qptiff_folder_path 'Consolidated_PDL1_histogram_data_batch_' num2str(batch_id,'%d') '.mat'];
            save(output_consolidated_mat_file_name,'consolidated_data_PDL1','-v7.3');
            plot_consolidated_histograms(batch_id,consolidated_data_PDL1,'PDL1',qptiff_folder_path);
            
            qptiff_folder_path =[root_folder  'Prostate_S3_PD1_Nov_2019\'];
            if(~isfolder(qptiff_folder_path))
                qptiff_folder_path = 'D:\Malay_Analysis_Prostate\Prostate_S3_PD1_Nov_2019\';
            end
            
            output_consolidated_mat_file_name = [qptiff_folder_path 'Consolidated_PD1_histogram_data_batch_' num2str(batch_id,'%d') '.mat'];
            save(output_consolidated_mat_file_name,'consolidated_data_PD1','-v7.3');
            plot_consolidated_histograms(batch_id,consolidated_data_PD1,'PD1',qptiff_folder_path);

            qptiff_folder_path =[root_folder  'Prostate_S4_Tact_Nov_2019\'];
            
            if(~isfolder(qptiff_folder_path))
                qptiff_folder_path = 'F:\Malay_Analysis_Prostate\Prostate_S4_Tact_Nov_2019\';                
            end
            output_consolidated_mat_file_name = [qptiff_folder_path 'Consolidated_Tact_histogram_data_batch_' num2str(batch_id,'%d') '.mat'];
            save(output_consolidated_mat_file_name,'consolidated_data_Tact','-v7.3');
            plot_consolidated_histograms(batch_id,consolidated_data_Tact,'Tact',qptiff_folder_path);

        case 3

            qptiff_folder_path =[root_folder  'Prostate_S2_PDL1_July_2020\'];
            output_consolidated_mat_file_name = [qptiff_folder_path 'Consolidated_PDL1_histogram_data_batch_' num2str(batch_id,'%d') '.mat'];
            save(output_consolidated_mat_file_name,'consolidated_data_PDL1','-v7.3');
            plot_consolidated_histograms(batch_id,consolidated_data_PDL1,'PDL1',qptiff_folder_path);

            qptiff_folder_path =[root_folder  'Prostate_S3_PD1_July_2020\'];
            output_consolidated_mat_file_name = [qptiff_folder_path 'Consolidated_PD1_histogram_data_batch_' num2str(batch_id,'%d') '.mat'];
            save(output_consolidated_mat_file_name,'consolidated_data_PD1','-v7.3');
            plot_consolidated_histograms(batch_id,consolidated_data_PD1,'PD1',qptiff_folder_path);

            qptiff_folder_path =[root_folder  'Prostate_S4_Tact_July_2020\'];
            output_consolidated_mat_file_name = [qptiff_folder_path 'Consolidated_Tact_histogram_data_batch_' num2str(batch_id,'%d') '.mat'];
            save(output_consolidated_mat_file_name,'consolidated_data_Tact','-v7.3');
            plot_consolidated_histograms(batch_id,consolidated_data_Tact,'Tact',qptiff_folder_path);


    end



    close all;


    tEnd_func = toc(tStart_func);
    fprintf('Time taken for saving and plotting everything is: %s (hh:mm:ss).\n',convert_tic_to_time(tEnd_func));
end
