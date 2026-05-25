%Function to parse minibatch sampled data
% All rights reserved, Malay Singh, A*STAR, BII, CVPD 2022
%INPUT
%OUTPUT
function run_to_parse_minibatch_sampled(min_index,num_sample_target,batch_id,base_path,num_images)
    tStart = tic;      
    
    [root_folder,folder_path,out_folder_path_watershed,out_folder_path_combined,max_index] = define_all_paths(batch_id);
    
    path_list = dir(folder_path);    
    
    clear sample_list
    valid_list_PDL1 = [];
    valid_list_PD1 = [];
    valid_list_Tact = [];
    
    
    %Get list of images
    
    for index=min_index:min(max_index,length(path_list))
        infolder = strcat(path_list(index).folder,filesep,path_list(index).name);
        if(isfolder(infolder))
%             outfolder = strcat(out_folder_path_watershed,filesep,path_list(index).name);
            outfolder_combined=strcat(out_folder_path_combined,filesep,path_list(index).name);
            
            [threshold_list,kit_name,qptiff_folder_path] = define_threshold_and_path(outfolder_combined,root_folder,batch_id);
            
            path_to_qptiff = strcat(qptiff_folder_path, path_list(index).name,filesep);
            slideID = path_list(index).name;
            output_mat_file_name = [path_to_qptiff slideID '_nuclei_measurements_20191231.mat'];
    
            if(isfile(output_mat_file_name))
                if(contains(outfolder_combined,'PDL1'))
                    valid_list_PDL1 = [valid_list_PDL1,index];
                end
                if(contains(outfolder_combined,'PD1'))
                    valid_list_PD1 = [valid_list_PD1,index];
                end
                if(contains(outfolder_combined,'Tact'))
                    valid_list_Tact = [valid_list_Tact,index];
                end
            end
        end
    end

    sample_list = generate_minibatches(batch_id,valid_list_PDL1,valid_list_PD1,valid_list_Tact,num_images );

    %Run for each minibatch
    for sample_index = 1:length(sample_list)
     
    
        path_to_save_PDL1 = strcat(base_path,filesep,'n_',num2str(num_sample_target,'%d'),'_minibatch_',num2str(sample_index,'%d'),filesep,'PDL1\');
        path_to_save_PD1 = strcat(base_path,filesep,'n_',num2str(num_sample_target,'%d'),'_minibatch_',num2str(sample_index,'%d'),filesep,'PD1\');
        path_to_save_Tact = strcat(base_path,filesep,'n_',num2str(num_sample_target,'%d'),'_minibatch_',num2str(sample_index,'%d'),filesep,'Tact\');
    
    
        %parse
        folder_name = path_to_save_PDL1;
        if(isfolder(folder_name))
            switch num_images
                case 5
                    mat_list= dir([folder_name '*all_merged_mean_cell_intensity_pdf_with_manual_crop_*5_image_data.mat']);
                case 10
                    mat_list= dir([folder_name '*all_merged_mean_cell_intensity_pdf_with_manual_crop_*10_image_data.mat']);
                case 8
                    mat_list= [dir([folder_name '*all_merged_mean_cell_intensity_pdf_with_manual_crop_*8_image_data.mat']),dir([folder_name '*all_merged_mean_cell_intensity_pdf_with_manual_crop_*6_image_data.mat'])];
            end
            parse_mat_to_csv_manual_crop_sampled(folder_name,mat_list);
    
        end
    
        folder_name = path_to_save_PD1;
        if(isfolder(folder_name))
            switch num_images
                case 5
                    mat_list= dir([folder_name '*all_merged_mean_cell_intensity_pdf_with_manual_crop_*5_image_data.mat']);
                case 10
                    mat_list= dir([folder_name '*all_merged_mean_cell_intensity_pdf_with_manual_crop_*10_image_data.mat']);
                case 8
                    mat_list= [dir([folder_name '*all_merged_mean_cell_intensity_pdf_with_manual_crop_*8_image_data.mat']),dir([folder_name '*all_merged_mean_cell_intensity_pdf_with_manual_crop_*6_image_data.mat'])];
            end
            parse_mat_to_csv_manual_crop_sampled(folder_name,mat_list);
        end
    
        folder_name = path_to_save_Tact;
        if(isfolder(folder_name))
            switch num_images
                case 5
                    mat_list= dir([folder_name '*all_merged_mean_cell_intensity_pdf_with_manual_crop_*5_image_data.mat']);
                case 10
                    mat_list= dir([folder_name '*all_merged_mean_cell_intensity_pdf_with_manual_crop_*10_image_data.mat']);
                case 8
%                     mat_list= [dir([folder_name '*all_merged_mean_cell_intensity_pdf_with_manual_crop_*8_image_data.mat']),dir([folder_name '*all_merged_mean_cell_intensity_pdf_with_manual_crop_*5_image_data.mat'])];
                    mat_list= [dir([folder_name '*all_merged_mean_cell_intensity_pdf_with_manual_crop_*7_image_data.mat']),dir([folder_name '*all_merged_mean_cell_intensity_pdf_with_manual_crop_*8_image_data.mat'])];
            end
            parse_mat_to_csv_manual_crop_sampled(folder_name,mat_list);
        end
    end    
    tEnd = toc(tStart);
    fprintf('Time taken for for all image :- %s\n\n',convert_tic_to_time(tEnd));
end