%Function to define paths for processing using batch id
%INPUT
%batch_id: Batch ID for the data
%OUTPUT
%[root_folder,folder_path,out_folder_path_watershed,out_folder_path_combined,max_index]

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function [root_folder,folder_path,out_folder_path_watershed,out_folder_path_combined,max_index] = define_all_paths_for_manual_mean(batch_id)
    
    root_folder='Z:\Malay_workspace\codes\Multiplex_Ultivue\';

    if(~isfolder(root_folder))
        root_folder='W:\Malay_workspace\codes\Multiplex_Ultivue\';
    end

    switch batch_id
        case {1,2}
            fprintf("Batch ID: %d\n",batch_id);

            folder_path = [root_folder 'global_nuclei_mask_Nov_2019'];
            out_folder_path_watershed = [root_folder  'global_nuclei_mask_watershed_Nov_2019'];
            out_folder_path_combined = [root_folder 'global_nuclei_mask_combined_Nov_2019'];
            max_index=1287; %1287

           
        case 3
            fprintf("Batch ID: %d\n",batch_id);            
            folder_path = [root_folder 'global_nuclei_mask_July_2020'];
            out_folder_path_watershed = [root_folder  'global_nuclei_mask_watershed_July_2020'];
            out_folder_path_combined = [root_folder 'global_nuclei_mask_combined_July_2020'];
            max_index=1056; %1056
   
        case 4 
            %Only Tact
            fprintf("Batch ID: %d\n",batch_id);            
            folder_path = [root_folder 'global_nuclei_mask_Jan_2024'];
            out_folder_path_watershed = [root_folder  'global_nuclei_mask_watershed_Jan_2024'];
            out_folder_path_combined = [root_folder 'global_nuclei_mask_combined_Jan_2024'];
            max_index=107; %1056           
           



        case 5
            %Only PD1 and PDL1
            fprintf("Batch ID: %d\n",batch_id);            
            folder_path = [root_folder 'global_nuclei_mask_Jan_2024_no_tact'];
            out_folder_path_watershed = [root_folder  'global_nuclei_mask_watershed_Jan_2024_no_tact'];
            out_folder_path_combined = [root_folder 'global_nuclei_mask_combined_Jan_2024_no_tact'];
            max_index=1056; %1056           
           



        case 6
            fprintf("Batch ID: %d\n",batch_id);            
            folder_path = [root_folder 'global_nuclei_mask_Jan_2024_no_tact_v1'];
            out_folder_path_watershed = [root_folder  'global_nuclei_mask_watershed_Jan_2024_no_tact_v1'];
            out_folder_path_combined = [root_folder 'global_nuclei_mask_combined_Jan_2024_no_tact_v1'];
            max_index=1056; %1056           

        otherwise
            fprintf("Batch ID not defined. Exiting\n");
            return;
    end
    path_list = dir(folder_path);
    max_index=length(path_list); % For better robust definition
end
