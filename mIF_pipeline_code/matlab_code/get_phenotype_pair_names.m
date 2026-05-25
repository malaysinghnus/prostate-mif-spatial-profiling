%Function to generate the names of the  phenotype pairs for spatial features according to the kit.
% INPUT:
% kit_name: Name of the kit to define the phenotype_name. 'pdl1','pd1','tact'

% OUTPUT [NP2 x1 vector] N is the number of kit wise phenotype.
% phenotype_pair_name_clist: List of phenotype names according to all
% possible Ultivue kit phenotype pair combinatins
% phenotype_pair_placeholder_list: placeholder name list. we need this list
% for storing the data in CSV format. Name of column header can't be more
% than 63 characters. We use placeholder to save the information. This
% encoding is used for get proper pair name while t-test plotting and so
% on. 

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020


function [phenotype_pair_name_clist, phenotype_pair_placeholder_list] = get_phenotype_pair_names(kit_name)

    phenotype_name = get_phenotype_name(kit_name);
    switch lower(kit_name)
        case{'pd-l1','pdl1'}
            kit_name_print = 'PDL1';
            spatial_phenotype_index_list = [16:19,23,25];
        case{'pd-1','pd1'}
            kit_name_print = 'PD1';
            spatial_phenotype_index_list = [16:21,23,26];
        case{'t-act','tact'}
            kit_name_print = 'Tact';
            spatial_phenotype_index_list = [16:23,26];
    end

    spatial_phenotype_count = length(spatial_phenotype_index_list);
    phenotype_pair_count=1;
    for spatial_phenotype_index_i =1:spatial_phenotype_count
        phenotype_i_name = phenotype_name{spatial_phenotype_index_list(spatial_phenotype_index_i)};
        for spatial_phenotype_index_j =1:spatial_phenotype_count
            if(spatial_phenotype_index_j~=spatial_phenotype_index_i)
                phenotype_j_name = phenotype_name{spatial_phenotype_index_list(spatial_phenotype_index_j)};
                phenotype_pair_name_clist {phenotype_pair_count} = strcat(phenotype_j_name, '_from_',phenotype_i_name);
                phenotype_pair_placeholder_list{phenotype_pair_count}=strrep(strcat(kit_name_print,'_phenotype_pair_id_',num2str(phenotype_pair_count,'%d')),'-','_');

                %                 fprintf('Pair:%s\n',phenotype_pair_name_clist {phenotype_pair_count});
                phenotype_pair_count=phenotype_pair_count+1;
            end
        end
    end
    phenotype_pair_name_clist= string(phenotype_pair_name_clist);
    phenotype_pair_placeholder_list = string(phenotype_pair_placeholder_list);
end



