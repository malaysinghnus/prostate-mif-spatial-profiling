%Function to parse the input table and plot patient wise trends
%INPUT:
%phenotype_table:
%class_name:
%output_folder:
% kit_names
% detection_method_name

%OUTPUT
%All analysis plots are saved in output_folder according to class name
%pairs
% All rights reserved, Malay Singh, A*STAR, BII, CVPD, 2021

function parse_and_plot_patient_wise_trend(phenotype_table, class_name,output_folder,kit_names,detection_method_name)


    front_index = [1,2]; %Slide_ID and tissue type
    %Ultivue Phenotypes
    spatial_phenotype_index_list_PDL1 = [16:19,23,25];
    spatial_phenotype_index_list_temp = [16:21,23,26];
    spatial_phenotype_index_list_PD1 = spatial_phenotype_index_list_temp+29;
    spatial_phenotype_index_list_temp = [16:23,26];
    spatial_phenotype_index_list_Tact = spatial_phenotype_index_list_temp+58;
    spatial_phenotype_index_list_Ultivue = [spatial_phenotype_index_list_PDL1,spatial_phenotype_index_list_PD1,spatial_phenotype_index_list_Tact];

    name_list_all=phenotype_table.Properties.VariableNames;
    index_list = 1:length(name_list_all);

    for kit_id = 1:length(kit_names)
        kit_name = kit_names{kit_id};

        switch kit_name
            case 'All_kits_density'
                unit = 'Cell Density (#cells/mm^2)';

                column_index_list_all= index_list(and(~contains(name_list_all,'pair'),and(~contains(name_list_all,'neighbour'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'density'))))); %Only +ves and density phenotypes
                column_index_list_all = column_index_list_all(spatial_phenotype_index_list_Ultivue);

            case 'All_kits_spatial_mean_of_mean'
                unit = 'Mean of Mean Neighbour Distance (Micron)';
                column_index_list_all= index_list(contains(name_list_all,'mean_of_mean')); %All 3 kits spatial

            case 'All_kits_spatial_mean_of_min'
                unit ='Mean of Nearest Neighbour Distance (Micron)';
                column_index_list_all= index_list(contains(name_list_all,'mean_of_min')); %All 3 kits spatial

            case 'All_kits_spatial_mean_of_neighbour_density_mm'
                unit = 'Mean of Neighbour Density (#cells/mm^2)';
                column_index_list_all= index_list(contains(name_list_all,'mean_of_neighbour_density_mm')); %All 3 kits spatial

        end

        column_index_list = [front_index,column_index_list_all];

        phenotype_table_use = phenotype_table(:,column_index_list);


        output_folder_path = strcat(output_folder,filesep,kit_name);

        if(~isfolder(output_folder_path))
            mkdir(output_folder_path);
        end

        fprintf('Phenotype Type: %s\nClass Type: %s\nSaving to:%s\n',kit_name,class_name,output_folder_path);


        %         phenotype_table_use = sortrows(phenotype_table_use,'Slide_ID');


        name_list=phenotype_table_use.Properties.VariableNames;
        index_list_t = 1:length(name_list);

        for phenotype_index = 3:length(name_list)
            phenotype_table_t = phenotype_table_use(:,[front_index,phenotype_index]);


            Tissue_names = ["Slide_ID","HE_Stroma","HE_Normal","HE_G3","HE_G4","HE_G5"];

            Tissue_phenotype_table = cell2table(cell(0,length(Tissue_names)), 'VariableNames', Tissue_names);


            patient_list = sort(unique(phenotype_table_t.Slide_ID));
            for slide_id = 1:length(patient_list)
                patient_name =patient_list{slide_id};

                rows_index = (string(phenotype_table_t.Slide_ID) == string(patient_name));
                patient_table = phenotype_table_t(rows_index,:);
                temp_row = get_row_from_patient_table(patient_table,patient_name);

                clear temp_table
                temp_table =cell2table(temp_row,'VariableNames',Tissue_names);
                Tissue_phenotype_table = [Tissue_phenotype_table;temp_table];

                close all;
            end
            phenotype_name =char(name_list{phenotype_index});

            t_name = char(phenotype_name);
            if(contains(t_name,'pair'))
                kit_name2 = extractBefore(t_name,'_phenotype_pair_id_');
                stat_name = extractAfter(extractAfter(t_name,'_phenotype_pair_id_'),'_');
                string_search = extractBefore(t_name,stat_name);
                string_search = string_search(1:end-1);
                [phenotype_pair_name_clist, phenotype_pair_placeholder_list] = get_phenotype_pair_names(kit_name2);
                spatial_pair_index = find(phenotype_pair_placeholder_list == string_search);
                t_name = strcat(kit_name2,'_',phenotype_pair_name_clist(spatial_pair_index),'_',stat_name);
                t_name = strrep(t_name,'_positive','');
            end


            fprintf('Table Generated for: %s\n',t_name);
            plot_patient_trends(Tissue_phenotype_table,unit,class_name,phenotype_name,output_folder_path,detection_method_name);
            close all;
        end
        close all;
    end
end