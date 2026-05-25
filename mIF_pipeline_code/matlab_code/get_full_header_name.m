%Function to do parse all the consolidated data for all detection methods
%INPUT
% phenotype_table_all: phenotype data table
%OUTPUT
% header_table : tabel with initial and full name

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function header_table =get_full_header_name(phenotype_table_all)

    tt_name= [phenotype_table_all.Properties.VariableNames'];
    tt_name_full = [];
    for column_index = 1:length(tt_name)
        column_name = char(tt_name(column_index));
        if(contains(column_name,'pair'))
            kit_name2 = extractBefore(column_name,'_phenotype_pair_id_');
            stat_name = extractAfter(extractAfter(column_name,'_phenotype_pair_id_'),'_');
            string_search = extractBefore(column_name,stat_name);
            string_search = string_search(1:end-1);
            [phenotype_pair_name_clist, phenotype_pair_placeholder_list] = get_phenotype_pair_names(kit_name2);
            spatial_pair_index = find(phenotype_pair_placeholder_list == string_search);
            column_name = strcat(kit_name2,'_',phenotype_pair_name_clist(spatial_pair_index),'_',stat_name);
            column_name = strrep(column_name,'_positive','');
        end
        tt_name_full  = [tt_name_full; string(column_name)];
    end
    header_table = table(string(tt_name), tt_name_full, 'VariableNames',{'Field_Name','Full_Field_Name'});
end