%Function to parse the input table and plot bar-plots across all classes.
%INPUT:
%input_folder: Path to csv file
%phenotype_table: Already loaded table from the csv file.
%column_index_list: Column index  list on which the t-test is to be done
%kit_name: Name of kit.

%OUTPUT
%All analysis plots are saved in input_folder  according to class name
%pairs
% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function parse_csv_and_condensed_correlation_plot(input_folder,phenotype_table,column_index_list,kit_name,class_type,detection_method_name_title,kit_group)

    clear class_name_list;
    close all;
    %     class_name_list = sort(unique( [phenotype_table.Grading]));
    class_name_suffix = '_grading_wise';
    switch class_type
        case 'Grading (Gleason Score)'
            class_name_list = sort(unique( [phenotype_table.Grading]));
            %             class_name_list{1} = '6(3+3)';
            %             class_name_list{2} = '7(3+4)';
            %             class_name_list{3} = '7(4+3)';
            %             class_name_list{4} = '9(4+5)';
            class_name_suffix = '_grading_wise';
            %We skip others as their N<5;
        case 'HE Prediction'
            class_name_list = sort(unique( [phenotype_table.Grading]));
            %             class_name_list{1} = 'HE_Stroma';
            %             class_name_list{2} = 'HE_Normal';
            %             class_name_list{3} = 'HE_G3';
            %             class_name_list{4} = 'HE_G4';
            %             class_name_list{5} = 'HE_G5';
            class_name_suffix = '_prediction_wise';
  
        case 'Metastasis'            
            class_name_list{1} = 'No_Metastasis';
            class_name_list{2} = 'Metastasis';            
            class_name_suffix = '_metastasis_wise';
  
        case 'Recurrence'            
            class_name_list{1} = 'No_Local_recurrence';
            class_name_list{2} = 'Local_recurrence';
            class_name_suffix = '_recurrence_wise';
    end


    switch kit_name
        case 'All_kits_density'
            unit = 'Cell Density (#cells/mm^2)';

        case 'All_kits_spatial_mean_of_mean'
            unit = 'Mean of Mean Neighbour Distance (Micron)';

        case 'All_kits_spatial_mean_of_min'
            unit ='Mean of Nearest Neighbour Distance (Micron)';

        case 'All_kits_spatial_mean_of_neighbour_density_mm'
            unit = 'Mean of Neighbour Density (#cells/mm^2)';
    end



    for class_index_1 = 1:length(class_name_list)

        class_name_1= cell2mat(class_name_list(class_index_1));



        switch class_type
            case 'Grading (Gleason Score)'
                switch kit_name
                    case {'All_kits','All_kits_density','All_kits_mean','All_kits_median','All_kits_mode', ...
                            'All_kits_spatial_median_of_min','All_kits_spatial_mode_of_min',  'All_kits_spatial_mean_of_mean',...
                            'All_kits_spatial_mean_of_min','All_kits_spatial_mean_of_neighbour_density_mm','All_kits_spatial_median_of_neighbour_density_mm'}
                        rows_index = (string(cell2mat(phenotype_table.Grading)) == string(class_name_1));
                    case {'All_kits_merged', 'All_kits_merged_mean','All_kits_merged_median','All_kits_merged_mode' ,...
                            'All_kits_merged_spatial_median_of_min','All_kits_merged_spatial_mode_of_min',  'All_kits_merged_spatial_mean_of_mean',...
                            'All_kits_merged_spatial_mean_of_min','All_kits_merged_spatial_mean_of_neighbour_density_mm','All_kits_merged_spatial_median_of_neighbour_density_mm'}
                        rows_index = (string(phenotype_table.Grading) == string(class_name_1));
                end

            case 'HE Prediction'

                switch kit_name
                    case {'All_kits','All_kits_density','All_kits_mean','All_kits_median','All_kits_mode', ...
                            'All_kits_spatial_median_of_min','All_kits_spatial_mode_of_min',  'All_kits_spatial_mean_of_mean',...
                            'All_kits_spatial_mean_of_min','All_kits_spatial_mean_of_neighbour_density_mm','All_kits_spatial_median_of_neighbour_density_mm'}
                        rows_index = (string(phenotype_table.Grading) == string(class_name_1));
                    case {'All_kits_merged', 'All_kits_merged_mean','All_kits_merged_median','All_kits_merged_mode' ,...
                            'All_kits_merged_spatial_median_of_min','All_kits_merged_spatial_mode_of_min',  'All_kits_merged_spatial_mean_of_mean',...
                            'All_kits_merged_spatial_mean_of_min','All_kits_merged_spatial_mean_of_neighbour_density_mm','All_kits_merged_spatial_median_of_neighbour_density_mm'}

                        rows_index = (string(cell2mat(phenotype_table.Grading)) == string(class_name_1));
                end
                
            case 'Metastasis'
                
                if(contains(class_name_1,'No_Metastasis'))
                    rows_index = (string(cell2mat(phenotype_table.Metastasis)) == "N");
                else
                    rows_index = (string(cell2mat(phenotype_table.Metastasis)) == "Y");
                end
                
                
            case 'Recurrence'
                
                if(contains(class_name_1,'No_Local_recurrence'))
                    rows_index = (string(cell2mat(phenotype_table.Local_recurrence)) == "N");
                else
                    rows_index = (string(cell2mat(phenotype_table.Local_recurrence)) == "Y");
                end
                    
                
        end
        features_table{class_index_1} = phenotype_table(rows_index,:);
    end

    features_table{length(class_name_list)+1} = phenotype_table;
    class_name_list{length(class_name_list)+1} = 'All';
    
    switch class_type        
        case {'Recurrence','Metastasis'}
            folder_root_plot = strcat(input_folder, kit_name,'_Metastasis_Recurrence');
        otherwise
            folder_root_plot = strcat(input_folder, kit_name);
    end
    if(~isfolder(folder_root_plot))
        mkdir(folder_root_plot);
    end


    for table_index = 1:length(features_table)
        class_name_file = class_name_list{table_index};
        class_name_file = strrep(class_name_file,' ','_');
        class_name_file = strrep(class_name_file,'+','_plus_');
        class_name_file = strrep(class_name_file,')','');
        class_name_file = strrep(class_name_file,'(','_');
        class_name_file = strrep(class_name_file,'__','_');

        phenotype_table_t = features_table{table_index};
        phenotype_table_selected = rmmissing(phenotype_table_t(:,column_index_list)); %remove NaN
        if(height(phenotype_table_selected)>1)

            phenotype_matrix = table2array(phenotype_table_selected);
            R = corrcoef(phenotype_matrix);

            t= phenotype_table_selected.Properties.VariableNames;
            t2 = t;

            for index=1:length(t)
                column_name = char(t{index});
                if(contains(column_name,'pair'))
                    kit_name2 = extractBefore(column_name,'_phenotype_pair_id_');
                    stat_name = extractAfter(extractAfter(column_name,'_phenotype_pair_id_'),'_');
                    string_search = extractBefore(column_name,stat_name);
                    string_search = string_search(1:end-1);
                    [phenotype_pair_name_clist, phenotype_pair_placeholder_list] = get_phenotype_pair_names(kit_name2);
                    spatial_pair_index = find(phenotype_pair_placeholder_list == string_search);
                    column_name = strcat(kit_name2,'_',phenotype_pair_name_clist(spatial_pair_index),'_',stat_name);
                    column_name =  strrep(column_name,'_positive','');
                end
                t{index} = char(column_name);
                t2{index+1} = char(strcat('Phenotype_',num2str(index,'%d')));
            end

            switch kit_name
                case 'All_kits_density'
                    t = extractBefore(t,'_density');
                otherwise
                    t = extractBefore(t,'_mean_of');
            end

            t2{1} ='Phenotype_name';
            corelation_table = cell2table(cell(0,length(t2)), 'VariableNames', t2);
            row_table_1 = t2;
            for R_i = 1:length(R)
                row_table_1{R_i+1} =  t{R_i};
            end
            temp_table = cell2table(row_table_1,'VariableNames',t2);
            corelation_table = [corelation_table;temp_table];
            clear row_table_1;

            for R_i = 1:length(R)
                row_table_1{1} =  t{R_i};
                for R_j = 1:length(R)
                    row_table_1{R_j+1} =  R(R_i,R_j);
                end
                temp_table = cell2table(row_table_1,'VariableNames',t2);
                corelation_table = [corelation_table;temp_table];
            end
            csv_file_name = strcat(folder_root_plot,'\Correlation_phenotype_',kit_name,class_name_suffix,'_',class_name_file,'.csv');
            if(~isempty(kit_group))
                csv_file_name = strcat(folder_root_plot,'\Correlation_phenotype_',kit_name,class_name_suffix,'_',class_name_file,'_',kit_group,'.csv');
            end
            writetable(corelation_table,csv_file_name);

            xvalues = strrep(t,'_',' ');
            yvalues = xvalues;

            close all;
            fig_cor = figure(1);
            h=heatmap(xvalues,yvalues,R);
            caxis([-1 1]); %So that all heatmaps are consistent
            %      colormap(jet);
            %     min_cdata = min(cdata);
            %     max_cdata = max(cdata);
            colormap_use =  jet(20);
            colormap(colormap_use);

            if(~isempty(kit_group))
                 switch kit_name
                    case 'All_kits_density'
                        set(gca,'XData',xvalues,'FontSize',10);
                        set(gca,'YData',yvalues,'FontSize',10);
                    otherwise
                        set(gca,'XData',xvalues,'FontSize',7);
                        set(gca,'YData',yvalues,'FontSize',7);
                end
            else
                switch kit_name
                    case 'All_kits_density'
                        set(gca,'XData',xvalues,'FontSize',6);
                        set(gca,'YData',yvalues,'FontSize',6);
                    otherwise
                        set(gca,'XData',xvalues,'FontSize',3);
                        set(gca,'YData',yvalues,'FontSize',3);
                end
            end
            %     ylabel('Phenotype names');
            %     xlabel('Phenotype names');
            if(~isempty(kit_group))
                title({strrep(kit_group,'_',' ');strcat(detection_method_name_title,32, ' in ',32,strrep(class_name_list{table_index},'_',' '),32,' Group, N=',num2str(height(phenotype_table_selected),'%d')); strcat('Within',32,class_type,':',32,unit)});
            else
                title({strcat(detection_method_name_title,32, ' in ',32,strrep(class_name_list{table_index},'_',' '),32,' Group, N=',num2str(height(phenotype_table_selected),'%d')); strcat('Within',32,class_type,':',32,unit)});
            end
            set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
            print(fig_cor, '-djpeg',strrep(csv_file_name,'.csv','.jpg'), '-r400');
            close all;
        end
    end
end