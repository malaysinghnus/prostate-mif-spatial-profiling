%Script to  Script to do background removal in the FL channels along with consistent visualization.


% 1) First Batch 1 and 2
% 2) Batch 3


% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020
clear all; close all; clc;


sample_count =100;
patch_width=50;
batch_id = 1;
min_index=3;


    disk_radius = 27;

    function_params.type='tophat';
    function_params.disk_radius=disk_radius;
    function_params.smooth=2;
 

tStart = tic;

[root_folder,folder_path,out_folder_path_watershed,out_folder_path_combined,max_index] = define_all_paths(batch_id);




path_list = dir(folder_path);
save_qptiff = false;
save_binary_tif = false;
save_dbscan_plot = false;

%All slides in each batch
 pattern = [];
 
%  "1023_17_S2_PDL1","3703_16_S3_PD1","896_17_S2_PDL1","14117_18_S2_PDL1","17825_18_S4_Tact","4347_18_S2_PDL1",...
%      "960_18_S2_PDL1","15298_18_S2_PDL1","17982_17_A21_S2_PDL1","11868_14_S2_PDL1","13641_16_A11_S2_PDL1","15220_15_A18_S4_Tact",...
%      "20258_17_A23_S4_Tact","3275_16_A9_S3_PD1","13427_12_A20_S2_PDL1","22289_16_A28_S2_PDL1","7592_12_A10_S4_Tact","994_16_A20_S3_PD1",...
%      "4371_14_A32_S2_PDL1","13116_18_A17_S4_Tact","P7715_A18_S3_PD1","P7775_A17_S2_PDL1","P7884_A16_S2_PDL1","P8364_A12_S2_PDL1",...
%      "P8940_A18_S3_PD1","P9734_A17_S2_PDL1","P9501_A19_S3_PD1","P9568_A9_S4_Tact","P8886_A10_S4_Tact","P8023_A16_S2_PDL1"]; 
%  
 

if(~isempty(pattern))
    path_list_table = struct2table(path_list);
    name_list = table2array(path_list_table(1:end,1));
    all_index = 1:length(path_list);
    index_list =  all_index(contains(name_list(:),pattern));
    max_index = max(index_list);
else
    index_list =min_index:max_index;
end

 

 
for index= index_list  %min_index:max_index  %length(path_list)    index_list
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
        
%         [index_vector_merged, idx_list,name_list,file_name_list] = find_detection_list (path_to_qptiff);
        
        
        str_name = strrep(strcat('top_hat_',num2str(function_params.disk_radius,'%d')),'.','_');
        
        original_measurement_mat_file_name = [path_to_qptiff slideID '_nuclei_measurements_20191231.mat']; %original nuclei measurements
        improved_measurement_mat_file_name = [path_to_qptiff slideID '_nuclei_measurements_' str_name  '_20201201.mat']; %With tophat background removal in all channels.
        
        if(and(isfile(original_measurement_mat_file_name),isfile(improved_measurement_mat_file_name)))
           
            
            tStart_load = tic;
            fprintf('Loading Nuclei Measurements from:\n%s\nand\n%s\n',original_measurement_mat_file_name,improved_measurement_mat_file_name);
            
            
            load(original_measurement_mat_file_name, 'nuclei_Measurements','qptiff_name');
            
            nuclei_Measurements_original = nuclei_Measurements;
            
            load(improved_measurement_mat_file_name, 'nuclei_Measurements');
            
            nuclei_Measurements_improved = nuclei_Measurements;
            
            tEnd_load= toc(tStart_load);
            
            clear nuclei_Measurements;
            
            fprintf('Time taken to load nuclei measurements  %d hours %d minutes and %2.2f seconds\n', floor(tEnd_load/3600),floor(rem(tEnd_load,3600)/60), rem(tEnd_load,60));
            
            
            if(~isfile(qptiff_name)) % When we have run the measureements generation code at some other computer
                %To sanity check the qptiff_name
                imds = imageDatastore(path_to_qptiff,'FileExtensions', {'.qptiff'}) ;
                qptiff_name =imds.Files{1};
                clear imds;
            end
            fprintf('Time taken to load nuclei measurements  %d hours %d minutes and %2.2f seconds\n', floor(tEnd_load/3600),floor(rem(tEnd_load,3600)/60), rem(tEnd_load,60));
            
            list_temp = [nuclei_Measurements_original{1}.MeanIntensity];
            nuclei_count  = length(list_temp);
            fprintf('#Num_nuclei:%d\n',nuclei_count);
            DAPI_centroids = double(cat(1,nuclei_Measurements_original{1}.Centroid)); %
            
            tStart_DAPI = tic;
            fprintf('Initiating  regionprops for PixelIdxList and feature computation ...\n');
            
            
            DAPI_mask =  watershed_and_combination(path_to_qptiff,slideID,infolder_from_qupath, outfolder_watershed, outfolder_tile_combined);
            
            
            tEnd_DAPI = toc(tStart_DAPI);
            fprintf('Time taken to compute DAPI binary masks %d hours %d minutes and %2.2f seconds \n', floor(tEnd_DAPI/3600),floor(rem(tEnd_DAPI,3600)/60), rem(tEnd_DAPI,60));
            
            tStart_write = tic;            
            
            fprintf('Initiating  regionprops for PixelIdxList ...\n');
            nuclei_Measurements_pixel_list_ID = regionprops(DAPI_mask,DAPI_mask,'PixelIdxList');
            pixel_list_binary_merged_1 = nuclei_Measurements_pixel_list_ID(index_vector_merged{1});
            pixel_list_binary_merged_2 = nuclei_Measurements_pixel_list_ID(index_vector_merged{2});
            pixel_list_binary_merged_3 = nuclei_Measurements_pixel_list_ID(index_vector_merged{3});
            pixel_list_binary_merged_4 = nuclei_Measurements_pixel_list_ID(index_vector_merged{4});
            
            tEnd_write = toc(tStart_write);
            fprintf('Time taken to define phenotype channels in binary masks %d hours %d minutes and %2.2f seconds \n', floor(tEnd_write/3600),floor(rem(tEnd_write,3600)/60), rem(tEnd_write,60));
            
            output_name =char(strcat('output_single_detection_all_QC'));
            nuclei_information.phenotype_name = get_phenotype_name(kit_name);
            
            for channel_index=2:5
                phen_name = nuclei_information.phenotype_name{channel_index-1};
                centroid_index= index_vector_merged{channel_index-1};
                if(sum(centroid_index(:))>0)
                    switch channel_index
                        case 2
                            sample_and_compare_single_detections_multiple(DAPI_mask,channel_index,nuclei_Measurements_pixel_list_ID,pixel_list_binary_merged_1,idx_list,name_list,file_name_list,kit_name, phen_name,path_to_qptiff,slideID,sample_count,patch_width,output_name);
                        case 3
                            sample_and_compare_single_detections_multiple(DAPI_mask,channel_index,nuclei_Measurements_pixel_list_ID,pixel_list_binary_merged_2,idx_list,name_list,file_name_list,kit_name, phen_name,path_to_qptiff,slideID,sample_count,patch_width,output_name);
                        case 4
                            sample_and_compare_single_detections_multiple(DAPI_mask,channel_index,nuclei_Measurements_pixel_list_ID,pixel_list_binary_merged_3,idx_list,name_list,file_name_list,kit_name, phen_name,path_to_qptiff,slideID,sample_count,patch_width,output_name);
                        case 5
                            sample_and_compare_single_detections_multiple(DAPI_mask,channel_index,nuclei_Measurements_pixel_list_ID,pixel_list_binary_merged_4,idx_list,name_list,file_name_list,kit_name, phen_name,path_to_qptiff,slideID,sample_count,patch_width,output_name);
                    end
                end
                
            end
        else
            fprintf(' Nuclei Measurements file not found skipping.. \n%s\n',original_measurement_mat_file_name);
        end
        
        
        tEnd_iter_full = toc(tStart_iter);
        fprintf('Time taken for one image is %d hours %d minutes and %2.2f seconds for slide %s\n\n', floor(tEnd_iter_full/3600),floor(rem(tEnd_iter_full,3600)/60), rem(tEnd_iter_full,60),qptiff_name);
    end
end
% end
tEnd = toc(tStart);
fprintf('Done for all images %d hours %d minutes and %2.2f seconds for slides.\n', floor(tEnd/3600),floor(rem(tEnd,3600)/60), rem(tEnd,60));
