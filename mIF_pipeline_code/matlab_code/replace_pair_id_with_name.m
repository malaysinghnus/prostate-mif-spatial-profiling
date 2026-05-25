%Function to read QPTIFF and do nuclei measurements using DAPI mask
%INPUT
%phenotype_pair_list: List of phenotype pair names in ID format used in CSV
%headers

%OUTPUT:
% phenotype_full_list:  List of phenotype pair names in full elaborate
% format for plotting purpose

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function phenotype_full_list = replace_pair_id_with_name(phenotype_pair_list)

    phenotype_full_list = phenotype_pair_list;


    for i = 1:length(phenotype_pair_list)
        kit_name = extractBefore(phenotype_pair_list{i},'_phenotype_pair_id_');
        %     pair_id = extractBefore(extractAfter(phenotype_list{i},'_phenotype_pair_id_'),'_');
        stat_name = extractAfter(extractAfter(phenotype_pair_list{i},'_phenotype_pair_id_'),'_');
        string_search = extractBefore(phenotype_pair_list{i},stat_name);
        string_search = string_search(1:end-1);
        [phenotype_pair_name_clist, phenotype_pair_placeholder_list] = get_phenotype_pair_names(kit_name);
        spatial_pair_index = find(phenotype_pair_placeholder_list == string_search);
        phenotype_full_list{i}  = strcat(kit_name,'_',phenotype_pair_name_clist(spatial_pair_index),'_',stat_name);
        phenotype_full_list{i} =  strrep(phenotype_full_list{i},'_positive','');
    end


end