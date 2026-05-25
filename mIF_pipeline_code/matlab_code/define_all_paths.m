%Function to define paths for processing using batch id
%INPUT
%batch_id: Batch ID for the data
%OUTPUT
%[root_folder,folder_path,out_folder_path_watershed,out_folder_path_combined,max_index]

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function [root_folder,folder_path,out_folder_path_watershed,out_folder_path_combined,max_index] = define_all_paths(batch_id)

    switch batch_id
        case {1,2}
            fprintf("Batch ID: %d\n",batch_id);
            root_folder='D:\codes\Multiplex_Ultivue\';
            folder_path = [root_folder 'global_nuclei_mask_Nov_2019'];
            out_folder_path_watershed = [root_folder  'global_nuclei_mask_watershed_Nov_2019'];
            out_folder_path_combined = [root_folder 'global_nuclei_mask_combined_Nov_2019'];
            max_index=1287; %1287

            %If we are using batch 1 and 2 at lvl 5
            if(~isfolder(root_folder))
                root_folder = 'G:\Malay_Analysis_Prostate\';
                folder_path = [root_folder 'global_nuclei_mask_Nov_2019'];
                out_folder_path_watershed = [root_folder  'global_nuclei_mask_watershed_Nov_2019'];
                out_folder_path_combined = [root_folder 'global_nuclei_mask_combined_Nov_2019'];
                max_index=1287; %1287
            end

            if(~isfolder(root_folder))
                root_folder = 'Y:\Malay_Analysis_Prostate\';
                folder_path = [root_folder 'global_nuclei_mask_Nov_2019'];
                out_folder_path_watershed = [root_folder  'global_nuclei_mask_watershed_Nov_2019'];
                out_folder_path_combined = [root_folder 'global_nuclei_mask_combined_Nov_2019'];
                max_index=1287; %1287
            end
        case 3
            fprintf("Batch ID: %d\n",batch_id);
            root_folder = 'G:\Malay_Analysis_Prostate\';
            folder_path = [root_folder 'global_nuclei_mask_July_2020'];
            out_folder_path_watershed = [root_folder  'global_nuclei_mask_watershed_July_2020'];
            out_folder_path_combined = [root_folder 'global_nuclei_mask_combined_July_2020'];
            max_index=1056; %1056

            if(~isfolder(root_folder))
                root_folder = 'Y:\Malay_Analysis_Prostate\';
                folder_path = [root_folder 'global_nuclei_mask_July_2020'];
                out_folder_path_watershed = [root_folder  'global_nuclei_mask_watershed_July_2020'];
                out_folder_path_combined = [root_folder 'global_nuclei_mask_combined_July_2020'];
                max_index=1056; %1056
            end

        case 10
            %Narrow band rescan
            fprintf("Batch ID: %d\n",batch_id);
            root_folder='D:\codes\Multiplex_Ultivue\';
            folder_path = [root_folder 'global_nuclei_mask_Aug_2020'];
            out_folder_path_watershed = [root_folder  'global_nuclei_mask_watershed_Aug_2020'];
            out_folder_path_combined = [root_folder 'global_nuclei_mask_combined_Aug_2020'];
            max_index=38; %38

        otherwise
            fprintf("Batch ID not defined. Exiting\n");
            return;
    end
    path_list = dir(folder_path);
    max_index=length(path_list); % For better robust definition
end
