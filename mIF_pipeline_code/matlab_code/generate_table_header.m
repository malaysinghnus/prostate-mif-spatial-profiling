%Function to generate table header for consolidated spatial phenotype
%features 
%INPUT
% header_names_in: Left most headers
% phenotype_pair_placeholder_list: Phenotype pair list

%OUTPUT
% header_names: Contains header_names_in and list of header according to spatial phenotype metrics
% Steps:
% 1) Initialize header_names by header_names_in
% 2) For each phenotype pair in phenotype_pair_placeholder_list all pair wise metric name in order
% 3) Return the header_names.


% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function header_names = generate_table_header(header_names_in, phenotype_pair_placeholder_list)

    header_names = [header_names_in];
    for idx= 1:length(phenotype_pair_placeholder_list)

        temp_str= strcat(phenotype_pair_placeholder_list(idx),'_mean_of_min');
        header_names = [header_names, temp_str];    
        temp_str = strcat(phenotype_pair_placeholder_list(idx),'_mean_of_mean');
        header_names = [header_names, temp_str];
        temp_str = strcat(phenotype_pair_placeholder_list(idx),'_mean_of_median');
        header_names = [header_names, temp_str];
        temp_str = strcat(phenotype_pair_placeholder_list(idx),'_mean_of_mode');
        header_names = [header_names, temp_str];
        temp_str = strcat(phenotype_pair_placeholder_list(idx),'_mean_of_neighbour_count');
        header_names = [header_names, temp_str];
        temp_str = strcat(phenotype_pair_placeholder_list(idx),'_mean_of_neighbour_density_mm');
        header_names = [header_names, temp_str];
                                
         
        temp_str= strcat(phenotype_pair_placeholder_list(idx),'_median_of_min');
        header_names = [header_names, temp_str];    
        temp_str = strcat(phenotype_pair_placeholder_list(idx),'_median_of_mean');
        header_names = [header_names, temp_str];
        temp_str = strcat(phenotype_pair_placeholder_list(idx),'_median_of_median');
        header_names = [header_names, temp_str];
        temp_str = strcat(phenotype_pair_placeholder_list(idx),'_median_of_mode');
        header_names = [header_names, temp_str];
        temp_str = strcat(phenotype_pair_placeholder_list(idx),'_median_of_neighbour_count');
        header_names = [header_names, temp_str];
        temp_str = strcat(phenotype_pair_placeholder_list(idx),'_median_of_neighbour_density_mm');
        header_names = [header_names, temp_str];
       
        
        temp_str= strcat(phenotype_pair_placeholder_list(idx),'_mode_of_min');
        header_names = [header_names, temp_str];    
        temp_str = strcat(phenotype_pair_placeholder_list(idx),'_mode_of_mean');
        header_names = [header_names, temp_str];
        temp_str = strcat(phenotype_pair_placeholder_list(idx),'_mode_of_median');
        header_names = [header_names, temp_str];
        temp_str = strcat(phenotype_pair_placeholder_list(idx),'_mode_of_mode');
        header_names = [header_names, temp_str];
        temp_str = strcat(phenotype_pair_placeholder_list(idx),'_mode_of_neighbour_count');
        header_names = [header_names, temp_str];
        temp_str = strcat(phenotype_pair_placeholder_list(idx),'_mode_of_neighbour_density_mm');
        header_names = [header_names, temp_str];
    end
end
