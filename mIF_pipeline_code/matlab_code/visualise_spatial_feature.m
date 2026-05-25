%Function to visualize the spatial features
% INPUT
% nuclei_information: Nuclei Information 
% OUTPUT
% Data is saved accoring to paths in nuclei_information

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function visualise_spatial_feature(nuclei_information)
    for spatial_phenotype_pair_index =1:nuclei_information.spatial_phenotype_pair_index_count
        phenotype_spatial_pair_distance_metric_temp = nuclei_information.phenotype_spatial_pair_distance_metric{spatial_phenotype_pair_index};
        plot_spatial_histogram(nuclei_information.path_to_qptiff,nuclei_information.slideID, nuclei_information.kit_name, phenotype_spatial_pair_distance_metric_temp);

    end
    
end