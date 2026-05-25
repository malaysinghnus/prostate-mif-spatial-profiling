%Function to define paths and thresholds for processing using batch id
%INPUT
% outfolder_tile_combined: output tile folder
% root_folder: root folder
% batch_id: Batch ID for the data

%OUTPUT
%[threshold_list,kit_name,qptiff_folder_path]

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function [threshold_list,kit_name,qptiff_folder_path] = define_threshold_and_path(outfolder_tile_combined,root_folder,batch_id)

    switch batch_id
        case {1,2}
            fprintf("Batch ID: %d\n",batch_id);
            if(contains(outfolder_tile_combined,'PDL1'))
                %                 threshold_list = [20,7,13,11,16]; %As per manual observation with both PDFs using all images and merged pdf
                threshold_list = [20,16,18,7,16]; %As per manual observation with both PDFs using all images and merged pdf
                kit_name = 'pd-l1';
                qptiff_folder_path =[root_folder  'Prostate_S2_PDL1_Nov_2019\'];
                
            end
            if(contains(outfolder_tile_combined,'PD1'))
                %                 threshold_list = [20,6,4,10,20]; %As per manual observation with both PDFs using all images and merged pdf
                threshold_list = [20,20,10,5,16]; %As per manual observation with both PDFs using all images and merged pdf
                kit_name = 'pd-1';
                qptiff_folder_path =[root_folder  'Prostate_S3_PD1_Nov_2019\'];
                
                if(~isfolder(qptiff_folder_path))
                    qptiff_folder_path = 'D:\Malay_Analysis_Prostate\Prostate_S3_PD1_Nov_2019\';
                end
                
                
                if(~isfolder(qptiff_folder_path))
                    qptiff_folder_path = 'Y:\Malay_Analysis_Prostate\Prostate_S3_PD1_Nov_2019\';
                end
            end
            
            if(contains(outfolder_tile_combined,'Tact'))
                %                 threshold_list = [20,25,8,10,16]; %As per manual observation with both PDFs using all images and merged pdf
                threshold_list = [20,26,18,5,12]; %As per manual observation with both PDFs using all images and merged pdf
                kit_name = 't-act';
                qptiff_folder_path =[root_folder  'Prostate_S4_Tact_Nov_2019\'];
                if(~isfolder(qptiff_folder_path))
                    qptiff_folder_path = 'F:\Malay_Analysis_Prostate\Prostate_S4_Tact_Nov_2019\';
                end
            end
        case 3
            fprintf("Batch ID: %d\n",batch_id);
            
            if(contains(outfolder_tile_combined,'PDL1'))
                threshold_list = [20,10,10,4,12]; %As per manual observation with both PDFs using all images and merged pdf
                kit_name = 'pd-l1';
                qptiff_folder_path =[root_folder  'Prostate_S2_PDL1_July_2020\'];
                
            end
            if(contains(outfolder_tile_combined,'PD1'))
                threshold_list = [20,13,3,7,8]; %As per manual observation with both PDFs using all images and merged pdf
                kit_name = 'pd-1';
                qptiff_folder_path =[root_folder  'Prostate_S3_PD1_July_2020\'];
                
                if(~isfolder(qptiff_folder_path))
                    qptiff_folder_path = 'Y:\Malay_Analysis_Prostate\Prostate_S3_PD1_July_2020\';
                end            
            end
            
            
            
            
            
            if(contains(outfolder_tile_combined,'Tact'))
                threshold_list = [20,23,16,2,19]; %As per manual observation with both PDFs using all images and merged pdf
                kit_name = 't-act';
                qptiff_folder_path =[root_folder  'Prostate_S4_Tact_July_2020\'];
            end
            
            
        case 10
            %Narrow band rescan
            fprintf("Batch ID: %d\n",batch_id);
            if(contains(outfolder_tile_combined,'PDL1'))
                
                threshold_list = [20,16,18,7,16];%Not to be used
                kit_name = 'pd-l1';
                qptiff_folder_path =[root_folder  'Prostate_S2_PDL1_Aug_2020\'];
                
            end
            if(contains(outfolder_tile_combined,'PD1'))
                
                threshold_list = [20,20,10,5,16];%Not to be used
                kit_name = 'pd-1';
                qptiff_folder_path =[root_folder  'Prostate_S3_PD1_Aug_2020\'];
                
            end
            
            if(contains(outfolder_tile_combined,'Tact'))
                threshold_list = [20,26,18,5,12]; %Not to be used
                kit_name = 't-act';
                qptiff_folder_path =[root_folder  'Prostate_S4_Tact_Aug_2020\'];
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