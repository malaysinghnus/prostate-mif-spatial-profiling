%Function to define paths and thresholds for processing using batch id
%INPUT
% outfolder_tile_combined: output tile folder
% root_folder: root folder
% batch_id: Batch ID for the data

%OUTPUT
%[threshold_list,kit_name,qptiff_folder_path]

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function [threshold_list,kit_name,qptiff_folder_path] = define_threshold_and_path_for_manual_mean(outfolder_tile_combined,root_folder,batch_id)
    
    switch batch_id
        case {1,2}
            fprintf("Batch ID: %d\n",batch_id);
            if(contains(outfolder_tile_combined,'PDL1'))
    
                threshold_list = [20,15.35,18.1,6.56,15.72];
                kit_name = 'pd-l1';
                qptiff_folder_path =[root_folder  'Prostate_S2_PDL1_Nov_2019\'];
    
            end
            if(contains(outfolder_tile_combined,'PD1'))
                threshold_list = [20,19,9.95,5.02,16.58];
                kit_name = 'pd-1';
                qptiff_folder_path =[root_folder  'Prostate_S3_PD1_Nov_2019\'];
            end
    
            if(contains(outfolder_tile_combined,'Tact'))
                threshold_list = [20,26.01,18,5.58,12.26];
                kit_name = 't-act';
                qptiff_folder_path =[root_folder  'Prostate_S4_Tact_Nov_2019\'];
            end
        case 3
            fprintf("Batch ID: %d\n",batch_id);
    
            if(contains(outfolder_tile_combined,'PDL1'))
                threshold_list = [20,10,9.71,4,12.14];
                kit_name = 'pd-l1';
                qptiff_folder_path =[root_folder  'Prostate_S2_PDL1_July_2020\'];
    
            end
            if(contains(outfolder_tile_combined,'PD1'))
                threshold_list = [20,13,3.1,7.3,6.14];
                kit_name = 'pd-1';
                qptiff_folder_path =[root_folder  'Prostate_S3_PD1_July_2020\'];
            end
    
            if(contains(outfolder_tile_combined,'Tact'))
                threshold_list = [20,23,15.86,2,15.43];
                kit_name = 't-act';
                qptiff_folder_path =[root_folder  'Prostate_S4_Tact_July_2020\'];
            end
    
    
    
        case 4 %Only Tact
            fprintf("Batch ID: %d\n",batch_id);
    
            
            if(contains(outfolder_tile_combined,'Tact'))
                threshold_list = [20,23,15.86,2,15.43];
                kit_name = 't-act';
                qptiff_folder_path =[root_folder  'Prostate_S4_Tact_Jan_2024\'];
            end
    
    
    
        case 5
            %Only PD1 and PDL1
            fprintf("Batch ID: %d\n",batch_id);           
    
            if(contains(outfolder_tile_combined,'PDL1'))
                threshold_list = [20,10,9.71,4,12.14];
                kit_name = 'pd-l1';
                qptiff_folder_path =[root_folder  'Prostate_S2_PDL1_Jan_2024\'];
    
            end
            if(contains(outfolder_tile_combined,'PD1'))
                threshold_list = [20,13,3.1,7.3,6.14];
                kit_name = 'pd-1';
                qptiff_folder_path =[root_folder  'Prostate_S3_PD1_Jan_2024\'];
            end
      
        case 6
            %Only PD1 and PDL1 v1
            fprintf("Batch ID: %d\n",batch_id);
            
    
            if(contains(outfolder_tile_combined,'PDL1'))
                threshold_list = [20,10,9.71,4,12.14];
                kit_name = 'pd-l1';
                qptiff_folder_path =[root_folder  'Prostate_S2_PDL1_Jan_2024_v1\'];
    
            end
            if(contains(outfolder_tile_combined,'PD1'))
                threshold_list = [20,13,3.1,7.3,6.14];
                kit_name = 'pd-1';
                qptiff_folder_path =[root_folder  'Prostate_S3_PD1_Jan_2024_v1\'];
            end

        otherwise
            fprintf("Batch ID not defined. Exiting\n");
            return;
    end
    
    if(~isfolder(qptiff_folder_path))
        fprintf("qptiff folder path does not exit. Please check:\n%s\nExiting\n",qptiff_folder_path);
        return;
    end
end