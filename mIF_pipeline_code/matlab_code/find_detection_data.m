% Function to find all the detected phenotype idx
% INPUT
% path_to_qptiff: Path to QPTIFF file
% OUTPUT
% eps_list: list of epsilon used
%
% Steps:
% 1)Find the list mat files saved for phenotype detections
% 2) Read the file for idx
% 3) Return the variables.
%
% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function consolidated_data = find_detection_data(path_to_qptiff)


    list= dir([path_to_qptiff '*.mat' ]);
    counter =1;

    for idx  = 1:length(list)
        mat_name = list(idx).name;

        if(contains(mat_name,'ultivue_data_stats'))

            mat_full_name = strcat(path_to_qptiff,filesep,mat_name);
            if(contains(mat_name,'moments'))
                load(mat_full_name,'nuclei_information',   'kit_name_print',    'legend_char',    'inclusive_legend_char',    'threshold_type',  'idx_ultivue',  'qupath_feature_enhanced','threshold_automated');
                threshold_list =threshold_automated;
                
                if(contains(mat_name,'ultivue_top_hat_27_moments'))
                    str_name='Top Hat (27), blur sigma= 2 and Moments';
                    str_file_name='top_hat_27_moments';
                end

                if(contains(mat_name,'ultivue_top_hat_25_moments'))
                    str_name='Top Hat (25), blur sigma= 2 and Moments';
                    str_file_name='top_hat_25_moments';
                end               
                
                if(contains(mat_name,'ultivue_moments'))
                    str_name='Moments';
                    str_file_name='moments';
                end

            else
                load(mat_full_name,'nuclei_information',   'kit_name_print',    'legend_char',    'inclusive_legend_char',    'threshold_type',  'idx_ultivue',  'qupath_feature_enhanced','threshold_list');
                str_name='Manual GMM';
                str_file_name='manual_gmm';
            end
            fprintf("Full Name %s\n", mat_full_name);

            combined_idx_list{counter}.idx_ultivue = idx_ultivue;
            
            X = idx_ultivue;
            temp  = (X==1);
            non_ultivue_count = sum(temp(:));
            qupath_feature_enhanced=[qupath_feature_enhanced,non_ultivue_count];
            combined_qupath_feature_enhanced_list{counter}.qupath_feature_enhanced = qupath_feature_enhanced;
            combined_threshold_data_list{counter}.threshold_list = threshold_list;
            combined_name_list{counter} = str_name;
            combined_file_name_list{counter} = str_file_name;

            combined_nuclei_information{counter}.nuclei_information =nuclei_information;
            combined_kit_name_print{counter}.kit_name_print =kit_name_print;
            combined_legend_char{counter}.legend_char =legend_char;
            combined_inclusive_legend_char{counter}.inclusive_legend_char =inclusive_legend_char;
            combined_threshold_type{counter}.threshold_type =threshold_type;

            clear nuclei_information kit_name_print legend_char inclusive_legend_char threshold_type idx_ultivue qupath_feature_enhanced threshold_automated threshold_list;
            counter = counter+1;            
        end
    end
    
    counter = counter-1;
    
    fprintf("\nChannel wise overlapping detections across methods:\n%s\n",path_to_qptiff);
    
    for id_x = 1:counter
        fprintf("%s\n",combined_name_list{id_x} );
    end
       
    consolidated_data.combined_idx_list=combined_idx_list;
    consolidated_data.combined_qupath_feature_enhanced_list=combined_qupath_feature_enhanced_list;
    consolidated_data.combined_threshold_data_list=combined_threshold_data_list;
    consolidated_data.combined_name_list=combined_name_list;
    consolidated_data.combined_file_name_list= combined_file_name_list;
    consolidated_data.combined_nuclei_information=combined_nuclei_information;
    consolidated_data.combined_kit_name_print=combined_kit_name_print;
    consolidated_data.combined_legend_char=combined_legend_char;
    consolidated_data.combined_inclusive_legend_char=combined_inclusive_legend_char;
    consolidated_data.combined_threshold_type=combined_threshold_type;
    consolidated_data.counter=counter;
end