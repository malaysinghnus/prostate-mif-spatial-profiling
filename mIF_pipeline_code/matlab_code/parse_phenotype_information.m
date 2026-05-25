%Function  to plot significance heatmaps
%INPUT
% consolidated_statistics_table: significance table
%  in_path: path to save

%OUTPUT
% Saved to location in_path

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2021



function parse_phenotype_information(consolidated_statistics_table,in_path)

    phenotype_list_ultivue = {'PDL1_CD8_Exclusive_density' ,'PDL1_CD68_Exclusive_density' ,'PDL1_PDL1_Exclusive_density' ,'PDL1_panCK_Exclusive_density' ,...
        'PDL1_CD68_PDL1_Exclusive_Pro_Tumor_Macrophage_density' ,'PDL1_PDL1_panCK_Exclusive_Immune_Evading_Carcinoma_density','PD1_CD45RO_Exclusive_density' ,'PD1_PD1_Exclusive_density' ,'PD1_CD3_Exclusive_density' ,...
        'PD1_panCK_Exclusive_density' ,'PD1_CD45RO_PD1_Exclusive_Exhausted_Memory_Cell_density' ,'PD1_CD45RO_CD3_Exclusive_Memory_T_Cell_density' ,'PD1_PD1_CD3_Exclusive_Exhausted_T_Cell_density' ,...
        'PD1_CD45RO_PD1_CD3_Exclusive_ExhaustedMemoryTCell_density' ,'Tact_Ki67_Exclusive_density' ,'Tact_GranB_Exclusive_density' ,'Tact_CD3_Exclusive_density' ,'Tact_panCK_Exclusive_density' ,...
        'Tact_Ki67GranB_Excl_ActivatedCytotoxicLymphocyte_density' ,'Tact_Ki67_CD3_Exclusive_ActivatedTCell_density' ,'Tact_Ki67_panCK_Exclusive_ProliferativeTumorIndex_density' ,'Tact_GranB_CD3_Exclusive_CytotoxicTCell_density' ,...
        'Tact_Ki67GranB_CD3_Excl_ActivatedCytotoxicTCell_density' };

    %     'PDL1_CD8_positive_Exclusive'; %PDL1 Kit
    % 'PDL1_CD68_positive_Exclusive'; %PDL1 Kit
    % 'PDL1_PDL1_positive_Exclusive'; %PDL1 Kit
    % 'PDL1_panCK_positive_Exclusive'; %PDL1 Kit
    % 'PDL1_CD68_PDL1_positive_Exclusive_Pro_Tumor_Macrophage'; %PDL1 Kit Pro_Tumor_Macrophage
    % 'PDL1_PDL1_panCK_positive_Exclusive_Immune_Evading_Carcinoma'; %PDL1 Kit Immune_Evading_Carcinoma
    % 'PD1_CD45RO_positive_Exclusive'; %PD1 Kit
    % 'PD1_PD1_positive_Exclusive'; %PD1 Kit
    % 'PD1_CD3_positive_Exclusive'; %PD1 Kit
    % 'PD1_panCK_positive_Exclusive'; %PD1 Kit
    % 'PD1_CD45RO_PD1_positive_Exclusive_Exhausted_Memory_Cell';%PD1 Kit Exhausted_Memory_Cell
    % 'PD1_CD45RO_CD3_positive_Exclusive_Memory_T_Cell'; %PD1 Kit Memory_T_Cell
    % 'PD1_PD1_CD3_positive_Exclusive_Exhausted_T_Cell'; %PD1 Kit Exhausted_T_Cell
    % 'PD1_CD45RO_PD1_CD3_positive_Exclusive_Exhausted_Memory_T_Cell';%PD1 Kit Exhausted_Memory_T_Cell
    % 'Tact_Ki67_positive_Exclusive'; %Tact Kit
    % 'Tact_GranzymeB_positive_Exclusive'; %Tact Kit
    % 'Tact_CD3_positive_Exclusive'; %Tact Kit
    % 'Tact_panCK_positive_Exclusive'; %Tact Kit
    % 'Tact_Ki67_GranzymeB_positive_Exclusive_Activated_Cytotoxic_Lymphocyte';%Tact Kit Activated_Cytotoxic_Lymphocyte
    % 'Tact_Ki67_CD3_positive_Exclusive_Activated_T_Cell'; %Tact Kit Activated_T_Cell
    % 'Tact_Ki67_panCK_positive_Exclusive_Proliferative_Tumor_Index'; %Tact Kit Proliferative_Tumor_Index
    % 'Tact_GranzymeB_CD3_positive_Exclusive_Cytotoxic_T_Cell';  %Tact Kit Cytotoxic_T_Cell
    % 'Tact_Ki67_GranzymeB_CD3_positive_Exclusive_Activated_Cytotoxic_T_Cell'; %Tact Kit Activated_Cytotoxic_T_Cell
    %
    %
    % 'PDL1_CD8_Exclusive_density' ,
    % 'PDL1_CD68_Exclusive_density' ,
    % 'PDL1_PDL1_Exclusive_density' ,
    % 'PDL1_panCK_Exclusive_density' ,
    % 'PDL1_CD68_PDL1_Exclusive_Pro_Tumor_Macrophage_density' ,
    % 'PDL1_PDL1_panCK_Exclusive_Immune_Evading_Carcinoma_density',
    % 'PD1_CD45RO_Exclusive_density' ,
    % 'PD1_PD1_Exclusive_density' ,
    % 'PD1_CD3_Exclusive_density' ,
    % 'PD1_panCK_Exclusive_density' ,
    % 'PD1_CD45RO_PD1_Exclusive_Exhausted_Memory_Cell_density' ,
    % 'PD1_CD45RO_CD3_Exclusive_Memory_T_Cell_density' ,
    % 'PD1_PD1_CD3_Exclusive_Exhausted_T_Cell_density' ,
    % 'PD1_CD45RO_PD1_CD3_Exclusive_ExhaustedMemoryTCell_density' ,
    % 'Tact_Ki67_Exclusive_density' ,
    % 'Tact_GranB_Exclusive_density' ,
    % 'Tact_CD3_Exclusive_density' ,
    % 'Tact_panCK_Exclusive_density' ,
    % 'Tact_Ki67GranB_Excl_ActivatedCytotoxicLymphocyte_density' ,
    % 'Tact_Ki67_CD3_Exclusive_ActivatedTCell_density' ,
    % 'Tact_Ki67_panCK_Exclusive_ProliferativeTumorIndex_density' ,
    % 'Tact_GranB_CD3_Exclusive_CytotoxicTCell_density' ,
    % 'Tact_Ki67GranB_CD3_Excl_ActivatedCytotoxicTCell_density' ,

    output_csv_file_name_pair =strcat(in_path,'All_significant_summary_pair.csv');
    output_csv_file_name_phenotype_name =strcat(in_path,'All_significant_summary_phenotype_name.csv');
    output_csv_file_name_phenotype_type =strcat(in_path,'All_significant_summary_phenotype_type.csv');
    output_csv_file_name_detection_method =strcat(in_path,'All_significant_summary_detection_method.csv');

    consolidated_statistics_table =sortrows(consolidated_statistics_table,"Phenotype_Name",'ascend');

    pair_list = unique([consolidated_statistics_table.Pair]);
    phenotype_list = unique([consolidated_statistics_table.Phenotype_Name]);
    phenotype_type_list = unique([consolidated_statistics_table.Type]);
    detection_method_name_list = unique([consolidated_statistics_table.Detection_Name]);

    fprintf('Pair count: %d\nPhenotype count: %d\nPhenotype Type count: %d\nDetection Name count: %d\n',length(pair_list),length(phenotype_list),length(phenotype_type_list),length(detection_method_name_list));

    tt_phenotype_name=cell2table(tabulate(consolidated_statistics_table.Phenotype_Name),'VariableNames',["Phenotype_Name","Count","Percentage"]);
    tt_phenotype_name =sortrows(tt_phenotype_name,"Count",'descend');

    tt_phenotype_type=cell2table(tabulate(consolidated_statistics_table.Type),'VariableNames',["Type","Count","Percentage"]);
    tt_phenotype_type =sortrows(tt_phenotype_type,"Count",'descend');

    tt_detection_name=cell2table(tabulate(consolidated_statistics_table.Detection_Name),'VariableNames',["Detection_Name","Count","Percentage"]);
    tt_detection_name =sortrows(tt_detection_name,"Count",'descend');

    tt_pair=cell2table(tabulate(consolidated_statistics_table.Pair),'VariableNames',["Detection_Name","Count","Percentage"]);
    tt_pair =sortrows(tt_pair,"Count",'descend');

    writetable(tt_pair,output_csv_file_name_pair);
    writetable(tt_phenotype_name,output_csv_file_name_phenotype_name);
    writetable(tt_phenotype_type,output_csv_file_name_phenotype_type);
    writetable(tt_detection_name,output_csv_file_name_detection_method);

    for pair_index = 1:length(pair_list)
        pair_list_name (pair_index)  = strcat("Count_",pair_list(pair_index));
        pair_list_name_p(pair_index)  = strcat("Pvalue_",pair_list(pair_index));
    end

    %Table 1: rows for phenotype name. columns for pairs
    table_header_phenotype_name = ["Phenotype_Name",pair_list_name,"Count_All"];
    table_header_phenotype_name_p = ["Phenotype_Name",pair_list_name_p,"Count_All"];

    %Table 2: rows for phenotype type. columns for pairs
    table_header_phenotype_type = ["Type",pair_list_name,"Count_All"];

    %Table 3: rows for phenotype type. columns for pairs
    table_header_detection_name = ["Detection_Name",pair_list_name,"Count_All"];

    close all;


    table_phenotype_name_count = cell2table(cell(0,length(table_header_phenotype_name)), 'VariableNames', table_header_phenotype_name);
    table_phenotype_name_ultivue_count = cell2table(cell(0,length(table_header_phenotype_name)), 'VariableNames', table_header_phenotype_name);
    table_phenotype_type_count = cell2table(cell(0,length(table_header_phenotype_type)), 'VariableNames', table_header_phenotype_type);
    table_detection_method_count = cell2table(cell(0,length(table_header_detection_name)), 'VariableNames', table_header_detection_name);
    table_detection_method_ultivue_count = cell2table(cell(0,length(table_header_detection_name)), 'VariableNames', table_header_detection_name);

    for phenotype_index = 1:length(phenotype_list)
        row_table_1{1} =  phenotype_list(phenotype_index);
        row_index_p = (string(consolidated_statistics_table.Phenotype_Name) == string(phenotype_list(phenotype_index)));
        consolidated_statistics_table_t = consolidated_statistics_table(row_index_p,:);
        for pair_index = 1:length(pair_list)
            row_table_1{pair_index+1} =  0;
            row_index = (string(consolidated_statistics_table_t.Pair) == string(pair_list(pair_index)));
            if(sum(row_index(:)== 1))
                temp_table_t = consolidated_statistics_table_t(row_index,:);
                row_table_1{pair_index+1} =  height(temp_table_t);
            end
        end
        row_table_1{length(pair_list)+2} = height(consolidated_statistics_table_t);
        temp_table = cell2table(row_table_1,'VariableNames',table_header_phenotype_name);
        table_phenotype_name_count = [table_phenotype_name_count;temp_table];
        clear temp_table row_table_1
    end

    clear row_table_1
    for phenotype_index = 1:length(phenotype_list_ultivue)
        row_table_1{1} =  phenotype_list_ultivue{phenotype_index};

        row_index_p = (string(consolidated_statistics_table.Phenotype_Name) == string(phenotype_list_ultivue{phenotype_index}));
        consolidated_statistics_table_t = consolidated_statistics_table(row_index_p,:);
        for pair_index = 1:length(pair_list)
            row_table_1{pair_index+1} =  0;
            row_index = (string(consolidated_statistics_table_t.Pair) == string(pair_list(pair_index)));
            if(sum(row_index(:)== 1))
                temp_table_t = consolidated_statistics_table_t(row_index,:);
                row_table_1{pair_index+1} =  height(temp_table_t);
            end
        end
        row_table_1{length(pair_list)+2} = height(consolidated_statistics_table_t);

        temp_table = cell2table(row_table_1,'VariableNames',table_header_phenotype_name);
        table_phenotype_name_ultivue_count = [table_phenotype_name_ultivue_count;temp_table];
        clear temp_table row_table_1
    end
    clear row_table_2
    for type_index = 1:length(phenotype_type_list)
        row_table_2{1} =  phenotype_type_list(type_index);

        row_index_p = (string(consolidated_statistics_table.Type) == string(phenotype_type_list(type_index)));
        consolidated_statistics_table_t = consolidated_statistics_table(row_index_p,:);
        for pair_index = 1:length(pair_list)
            row_table_2{pair_index+1} =  0;
            row_index = (string(consolidated_statistics_table_t.Pair) == string(pair_list(pair_index)));
            if(sum(row_index(:)== 1))
                temp_table_t = consolidated_statistics_table_t(row_index,:);
                row_table_2{pair_index+1} =  height(temp_table_t);
            end
        end
        row_table_2{length(pair_list)+2} = height(consolidated_statistics_table_t);
        temp_table = cell2table(row_table_2,'VariableNames',table_header_phenotype_type);
        table_phenotype_type_count = [table_phenotype_type_count;temp_table];
        clear temp_table row_table_2
    end
    clear row_table_3
    for detection_name_index = 1:length(detection_method_name_list)
        row_table_3{1} =  detection_method_name_list(detection_name_index);

        row_index_p = (string(consolidated_statistics_table.Detection_Name) == string(detection_method_name_list(detection_name_index)));
        consolidated_statistics_table_t = consolidated_statistics_table(row_index_p,:);
        for pair_index = 1:length(pair_list)
            row_table_3{pair_index+1} = 0;
            if(and(contains(string(pair_list(pair_index)),'HE'),contains(string(detection_method_name_list(detection_name_index)),'HE')))
                row_table_3{pair_index+1} =  NaN;
            end
            %             if(contains(string(detection_method_name_list(detection_name_index)),'WSI'))
            %                 if(or(or(contains(string(detection_method_name_list(detection_name_index)),'Rosin'),...
            %                         contains(string(detection_method_name_list(detection_name_index)),'Moderate')),...
            %                         contains(string(detection_method_name_list(detection_name_index)),'Strong')))
            %                     row_table_3{pair_index+1} =  0;
            %                 else
            %                     row_table_3{pair_index+1} =  -10;
            %                 end
            %             end
            row_index = (string(consolidated_statistics_table_t.Pair) == string(pair_list(pair_index)));
            if(sum(row_index(:)== 1))
                temp_table_t = consolidated_statistics_table_t(row_index,:);
                row_table_3{pair_index+1} =  height(temp_table_t);
            end
        end
        row_table_3{length(pair_list)+2} = height(consolidated_statistics_table_t);
        temp_table = cell2table(row_table_3,'VariableNames',table_header_detection_name);
        table_detection_method_count = [table_detection_method_count;temp_table];
        clear temp_table row_table_3
    end
    clear row_table_3
    row_index_p = (string(consolidated_statistics_table.Type) == "Cell Density (#cells/mm^2)");
    consolidated_statistics_table_t = consolidated_statistics_table(row_index_p,:);
    row_index_p= zeros(height(consolidated_statistics_table_t),1);

    for phenotype_index = 1:length(phenotype_list_ultivue)
        row_index_t = (string(consolidated_statistics_table_t.Phenotype_Name) == string(phenotype_list_ultivue{phenotype_index}));
        row_index_p= or(row_index_p,row_index_t);
    end

    consolidated_statistics_table_ultivue = consolidated_statistics_table_t(row_index_p,:);
    clear row_table_3
    for detection_name_index = 1:length(detection_method_name_list)
        row_table_3{1} =  detection_method_name_list(detection_name_index);

        row_index_p = (string(consolidated_statistics_table_ultivue.Detection_Name) == string(detection_method_name_list(detection_name_index)));
        consolidated_statistics_table_t = consolidated_statistics_table_ultivue(row_index_p,:);
        for pair_index = 1:length(pair_list)
            row_table_3{pair_index+1} = 0;
            if(and(contains(string(pair_list(pair_index)),'HE'),contains(string(detection_method_name_list(detection_name_index)),'HE')))
                row_table_3{pair_index+1} =  NaN;
            end
            %             if(contains(string(detection_method_name_list(detection_name_index)),'WSI'))
            %                 if(or(or(contains(string(detection_method_name_list(detection_name_index)),'Rosin'),...
            %                         contains(string(detection_method_name_list(detection_name_index)),'Moderate')),...
            %                         contains(string(detection_method_name_list(detection_name_index)),'Strong')))
            %                     row_table_3{pair_index+1} =  0;
            %                 else
            %                     row_table_3{pair_index+1} =  -10;
            %                 end
            %             end
            row_index = (string(consolidated_statistics_table_t.Pair) == string(pair_list(pair_index)));
            if(sum(row_index(:)== 1))
                temp_table_t = consolidated_statistics_table_t(row_index,:);
                row_table_3{pair_index+1} =  height(temp_table_t);
            end
        end
        row_table_3{length(pair_list)+2} = height(consolidated_statistics_table_t);
        temp_table = cell2table(row_table_3,'VariableNames',table_header_detection_name);
        table_detection_method_ultivue_count = [table_detection_method_ultivue_count;temp_table];
        clear temp_table row_table_3
    end


    close all;

    output_csv_file_name_phenotype_name =strcat(in_path,'All_significant_pairwise_phenotype_name.csv');
    output_csv_file_name_phenotype_name_ultivue =strcat(in_path,'All_significant_pairwise_phenotype_name_ultivue.csv');
    output_csv_file_name_phenotype_type =strcat(in_path,'All_significant_pairwise_phenotype_type.csv');
    output_csv_file_name_detection_method =strcat(in_path,'All_significant_pairwise_detection_method.csv');
    output_csv_file_name_detection_method_ultivue =strcat(in_path,'All_significant_pairwise_detection_method_ultivue.csv');

    table_phenotype_name_count =sortrows(table_phenotype_name_count,"Count_All",'descend');
    table_phenotype_name_ultivue_count =sortrows(table_phenotype_name_ultivue_count,"Count_All",'descend');
    table_phenotype_type_count =sortrows(table_phenotype_type_count,"Count_All",'descend');
    table_detection_method_count =sortrows(table_detection_method_count,"Count_All",'descend');
    table_detection_method_ultivue_count =sortrows(table_detection_method_ultivue_count,"Count_All",'descend');

    writetable(table_phenotype_name_count,output_csv_file_name_phenotype_name);
    writetable(table_phenotype_name_ultivue_count,output_csv_file_name_phenotype_name_ultivue);
    writetable(table_phenotype_type_count,output_csv_file_name_phenotype_type);
    writetable(table_detection_method_count,output_csv_file_name_detection_method);
    writetable(table_detection_method_ultivue_count,output_csv_file_name_detection_method_ultivue);

    output_plot_file_name_phenotype_name =strcat(in_path,'All_significant_pairwise_phenotype_name_heatmap.jpg');
    output_plot_file_name_phenotype_name_ultivue =strcat(in_path,'All_significant_pairwise_phenotype_name_ultivue_heatmap.jpg');
    output_plot_file_name_phenotype_type =strcat(in_path,'All_significant_pairwise_phenotype_type_heatmap.jpg');
    output_plot_file_name_detection_method =strcat(in_path,'All_significant_pairwise_detection_method_heatmap.jpg');
    output_plot_file_name_detection_method_ultivue =strcat(in_path,'All_significant_pairwise_detection_method_ultivue_heatmap.jpg');

    %     %     %Data parsed
    close all;
    fig =figure(1);
    cdata =  table2array(table_phenotype_name_count(:,2:end-1));
    xvalues = table_header_phenotype_name(2:end-1);
    xvalues =  clean_class_pair_names(xvalues);
    yvalues = table2array(table_phenotype_name_count(:,1));
    yvalues = strrep(yvalues,'_',' ');

    h=heatmap(xvalues,yvalues,cdata);
    %     colormap(jet);
    min_cdata = min(cdata(cdata>0));
    max_cdata = max(cdata(cdata>0));
    colormap_use = [0 0 0 ; jet(max_cdata- min_cdata)];
    colormap(colormap_use);
    set(gca,'XData',xvalues,'FontSize',6);
    set(gca,'YData',yvalues,'FontSize',7);
    title({'Phenotypes';strcat('All phenotype Count:',32,num2str(length(yvalues),'%d'))});
    xlabel('Class Pairs');
    ylabel('Phenotype names');
    set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
    print(fig, '-djpeg',output_plot_file_name_phenotype_name, '-r400');

    close all;
    fig =figure(1);
    table_temp_grouped =sortrows(table_phenotype_name_count(:,1:7),"Count_7(3+4)_7(4+3)",'descend'); % Count_7(3+4)_7(4+3)
    table_temp_grouped.Sum = sum(table_temp_grouped{:,2:end},2);
    row_index_non_zero = (table_temp_grouped.Sum>0);
    table_temp_grouped = table_temp_grouped(row_index_non_zero,:);
    table_temp_grouped = sortrows(table_temp_grouped,"Sum",'descend');
    yvalues = table2array(table_temp_grouped(:,1));
    yvalues = strrep(yvalues,'_',' ');

    table_temp_grouped = table_temp_grouped(:,2:end-1); %remove first and last column
    cdata =  table2array(table_temp_grouped);
    xvalues = table_header_phenotype_name(2:7);
    xvalues =  clean_class_pair_names(xvalues);
    h=heatmap(xvalues,yvalues,cdata);
    %     colormap(jet);
    min_cdata = min(cdata(cdata>0));
    max_cdata = max(cdata(cdata>0));
    colormap_use = [0 0 0 ; jet(max_cdata- min_cdata)];
    colormap(colormap_use);
    set(gca,'XData',xvalues,'FontSize',6);
    set(gca,'YData',yvalues,'FontSize',7);
    title({'Phenotypes (Across Grading - Gleason Score - Pairs)';strcat('All phenotype Count:',32,num2str(length(yvalues),'%d'))});
    xlabel('Class Pairs');
    ylabel('Phenotype names');
    set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
    print(fig, '-djpeg',strrep(output_plot_file_name_phenotype_name,'_heatmap.jpg','_grading_heatmap.jpg'), '-r400');

    close all;
    fig =figure(1);
    %     table_temp_grouped =sortrows(table_phenotype_name_count(:,[1,8:end-1]),"Count_HE_G3_HE_G4",'descend'); % Count_HE_G3_HE_G4
    table_temp_grouped =sortrows(table_phenotype_name_count(:,[1,8:17]),"Count_HE_G3_HE_G4",'descend'); % Count_HE_G3_HE_G4
    table_temp_grouped.Sum = sum(table_temp_grouped{:,2:end},2);
    row_index_non_zero = (table_temp_grouped.Sum>0);
    table_temp_grouped = table_temp_grouped(row_index_non_zero,:);
    table_temp_grouped = sortrows(table_temp_grouped,"Sum",'descend');
    yvalues = table2array(table_temp_grouped(:,1));
    yvalues = strrep(yvalues,'_',' ');

    table_temp_grouped = table_temp_grouped(:,2:end-1); %remove first and last column
    cdata =  table2array(table_temp_grouped);
    xvalues = table_header_phenotype_name(8:17);
    xvalues =  clean_class_pair_names(xvalues);
    h=heatmap(xvalues,yvalues,cdata);
    %     colormap(jet);
    min_cdata = min(cdata(cdata>0));
    max_cdata = max(cdata(cdata>0));
    colormap_use = [0 0 0 ; jet(max_cdata- min_cdata)];
    colormap(colormap_use);

    set(gca,'XData',xvalues,'FontSize',6);
    set(gca,'YData',yvalues,'FontSize',7);
    title({'Phenotypes (Across HE Prediction Pairs)';strcat('All phenotype Count:',32,num2str(length(yvalues),'%d'))});
    xlabel('Class Pairs');
    ylabel('Phenotype names');
    set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
    print(fig, '-djpeg',strrep(output_plot_file_name_phenotype_name,'_heatmap.jpg','_prediction_heatmap.jpg'), '-r400');




    close all;
    fig =figure(1);
    %     table_temp_grouped =sortrows(table_phenotype_name_count(:,[1,8:end-1]),"Count_HE_G3_HE_G4",'descend'); % Count_HE_G3_HE_G4
    table_temp_grouped =table_phenotype_name_count(:,[1,18:19]);
    table_temp_grouped.Sum = sum(table_temp_grouped{:,2:end},2);
    row_index_non_zero = (table_temp_grouped.Sum>0);
    table_temp_grouped = table_temp_grouped(row_index_non_zero,:);
    table_temp_grouped = sortrows(table_temp_grouped,"Sum",'descend');
    yvalues = table2array(table_temp_grouped(:,1));
    yvalues = strrep(yvalues,'_',' ');

    table_temp_grouped = table_temp_grouped(:,2:end-1); %remove first and last column
    cdata =  table2array(table_temp_grouped);
    xvalues = table_header_phenotype_name(18:19);
    xvalues =  clean_class_pair_names(xvalues);
    h=heatmap(xvalues,yvalues,cdata);
    %     colormap(jet);
    min_cdata = min(cdata(cdata>0));
    max_cdata = max(cdata(cdata>0));
    colormap_use = [0 0 0 ; jet(max_cdata- min_cdata)];
    colormap(colormap_use);

    set(gca,'XData',xvalues,'FontSize',6);
    set(gca,'YData',yvalues,'FontSize',7);
    title({'Phenotypes (Across Metastasis/Local Recurrence Pairs)';strcat('All phenotype Count:',32,num2str(length(yvalues),'%d'))});
    xlabel('Class Pairs');
    ylabel('Phenotype names');
    set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
    print(fig, '-djpeg',strrep(output_plot_file_name_phenotype_name,'_heatmap.jpg','_metastasis_recurrence_heatmap.jpg'), '-r400');


    close all;
    fig =figure(1);
    cdata =  table2array(table_phenotype_name_ultivue_count(:,2:end-1));
    xvalues = table_header_phenotype_name(2:end-1);
    xvalues =  clean_class_pair_names(xvalues);
    yvalues = table2array(table_phenotype_name_ultivue_count(:,1));
    yvalues = strrep(yvalues,'_density','');
    yvalues = strrep(yvalues,'_',' ');

    h=heatmap(xvalues,yvalues,cdata);
    %     colormap(jet);
    min_cdata = min(cdata(cdata>0));
    max_cdata = max(cdata(cdata>0));
    colormap_use = [0 0 0 ; jet(max_cdata- min_cdata)];
    colormap(colormap_use);

    set(gca,'XData',xvalues,'FontSize',6);
    set(gca,'YData',yvalues,'FontSize',7);
    title({'Ultivue Phenotypes, Cell Density (#cells/mm^2)';strcat('All phenotype Count:',32,num2str(length(yvalues),'%d'))});
    xlabel('Class Pairs');
    ylabel('Ultivue Phenotypes');
    set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
    print(fig, '-djpeg',output_plot_file_name_phenotype_name_ultivue, '-r400');

    close all;
    fig =figure(1);




    table_temp_grouped =sortrows(table_phenotype_name_ultivue_count(:,1:7),"Count_7(3+4)_7(4+3)",'descend'); % Count_7(3+4)_7(4+3)
    table_temp_grouped.Sum = sum(table_temp_grouped{:,2:end},2);
    row_index_non_zero = (table_temp_grouped.Sum>0);
    table_temp_grouped = table_temp_grouped(row_index_non_zero,:);
    table_temp_grouped = sortrows(table_temp_grouped,"Sum",'descend');

    yvalues = table2array(table_temp_grouped(:,1));
    yvalues = strrep(yvalues,'_density','');
    yvalues = strrep(yvalues,'_',' ');
    table_temp_grouped = table_temp_grouped(:,2:end-1); %remove first and last column
    cdata =  table2array(table_temp_grouped);
    xvalues = table_header_phenotype_name(2:7);
    xvalues =  clean_class_pair_names(xvalues);

    h=heatmap(xvalues,yvalues,cdata);
    %     colormap(jet);
    min_cdata = min(cdata(cdata>0));
    max_cdata = max(cdata(cdata>0));
    colormap_use = [0 0 0 ; jet(max_cdata- min_cdata)];
    colormap(colormap_use);

    set(gca,'XData',xvalues,'FontSize',6);
    set(gca,'YData',yvalues,'FontSize',7);
    title({'Ultivue Phenotypes(Across Grading - Gleason Score - Pairs), Cell Density (#cells/mm^2)';strcat('All phenotype Count:',32,num2str(length(yvalues),'%d'))});
    xlabel('Class Pairs');
    ylabel('Ultivue Phenotypes');
    set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
    print(fig, '-djpeg',strrep(output_plot_file_name_phenotype_name_ultivue,'_heatmap.jpg','_grading_heatmap.jpg'), '-r400');

    close all;
    fig =figure(1);



    table_temp_grouped =sortrows(table_phenotype_name_ultivue_count(:,[1,8:17]),"Count_HE_G3_HE_G4",'descend'); % Count_HE_G3_HE_G4
    table_temp_grouped.Sum = sum(table_temp_grouped{:,2:end},2);
    row_index_non_zero = (table_temp_grouped.Sum>0);
    table_temp_grouped = table_temp_grouped(row_index_non_zero,:);
    table_temp_grouped = sortrows(table_temp_grouped,"Sum",'descend');

    yvalues = table2array(table_temp_grouped(:,1));

    table_temp_grouped = table_temp_grouped(:,2:end-1); %remove first and last column
    yvalues = strrep(yvalues,'_density','');
    yvalues = strrep(yvalues,'_',' ');
    cdata =  table2array(table_temp_grouped);

    xvalues = table_header_phenotype_name(8:17);
    xvalues =  clean_class_pair_names(xvalues);

    h=heatmap(xvalues,yvalues,cdata);
    %     colormap(jet);
    min_cdata = min(cdata(cdata>0));
    max_cdata = max(cdata(cdata>0));
    colormap_use = [0 0 0 ; jet(max_cdata- min_cdata)];
    colormap(colormap_use);
    set(gca,'XData',xvalues,'FontSize',6);
    set(gca,'YData',yvalues,'FontSize',7);
    title({'Ultivue Phenotypes (Across HE Prediction Pairs), Cell Density (#cells/mm^2)';strcat('All phenotype Count:',32,num2str(length(yvalues),'%d'))});
    xlabel('Class Pairs');
    ylabel('Ultivue Phenotypes');
    set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
    print(fig, '-djpeg',strrep(output_plot_file_name_phenotype_name_ultivue,'_heatmap.jpg','_prediction_heatmap.jpg'), '-r400');





    close all;
    fig =figure(1);



    %     table_temp_grouped =sortrows(table_phenotype_name_ultivue_count(:,[1,8:end-1]),"Count_HE_G3_HE_G4",'descend'); % Count_HE_G3_HE_G4
    table_temp_grouped =table_phenotype_name_ultivue_count(:,[1,18:19]);
    table_temp_grouped.Sum = sum(table_temp_grouped{:,2:end},2);
    row_index_non_zero = (table_temp_grouped.Sum>0);
    table_temp_grouped = table_temp_grouped(row_index_non_zero,:);
    table_temp_grouped = sortrows(table_temp_grouped,"Sum",'descend');

    yvalues = table2array(table_temp_grouped(:,1));

    table_temp_grouped = table_temp_grouped(:,2:end-1); %remove first and last column
    yvalues = strrep(yvalues,'_density','');
    yvalues = strrep(yvalues,'_',' ');
    cdata =  table2array(table_temp_grouped);

    xvalues = table_header_phenotype_name(18:19);
    xvalues =  clean_class_pair_names(xvalues);

    h=heatmap(xvalues,yvalues,cdata);
    %     colormap(jet);
    min_cdata = min(cdata(cdata>0));
    max_cdata = max(cdata(cdata>0));
    colormap_use = [0 0 0 ; jet(max_cdata- min_cdata)];
    colormap(colormap_use);
    set(gca,'XData',xvalues,'FontSize',6);
    set(gca,'YData',yvalues,'FontSize',7);

    title({'Ultivue Phenotypes (Across Metastasis/Local Recurrence Pairs) , Cell Density (#cells/mm^2)';strcat('All phenotype Count:',32,num2str(length(yvalues),'%d'))});
    xlabel('Class Pairs');
    ylabel('Ultivue Phenotypes');
    set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
    print(fig, '-djpeg',strrep(output_plot_file_name_phenotype_name_ultivue,'_heatmap.jpg','_metastasis_recurrence_heatmap.jpg'), '-r400');





    close all;
    fig =figure(1);
    cdata =  table2array(table_phenotype_type_count(:,2:end-1));
    xvalues = table_header_phenotype_type(2:end-1);
    xvalues =  clean_class_pair_names(xvalues);
    yvalues = table2array(table_phenotype_type_count(:,1));
    yvalues = strrep(yvalues,'_',' ');

    h = heatmap(xvalues,yvalues,cdata);
    %     colormap(jet);
    min_cdata = min(cdata(cdata>0));
    max_cdata = max(cdata(cdata>0));
    colormap_use = [0 0 0 ; jet(max_cdata- min_cdata)];
    colormap(colormap_use);

    set(gca,'XData',xvalues,'FontSize',12);
    set(gca,'YData',yvalues,'FontSize',10);
    %     h.Title = 'Phenotype Type';
    h.Title ={'Phenotype Type';strcat('All Type Count:',32,num2str(length(yvalues),'%d'))};
    h.XLabel = 'Class Pairs';
    h.YLabel = 'Phenotype Type';
    set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
    print(fig, '-djpeg',output_plot_file_name_phenotype_type, '-r400');
    close all;




    fig =figure(1);
    table_temp_grouped =sortrows(table_phenotype_type_count(:,1:7),"Count_7(3+4)_7(4+3)",'descend'); % Count_7(3+4)_7(4+3)
    table_temp_grouped.Sum = sum(table_temp_grouped{:,2:end},2);
    row_index_non_zero = (table_temp_grouped.Sum>0);
    table_temp_grouped = table_temp_grouped(row_index_non_zero,:);
    table_temp_grouped = sortrows(table_temp_grouped,"Sum",'descend');
    yvalues = table2array(table_temp_grouped(:,1));
    yvalues = strrep(yvalues,'_',' ');
    table_temp_grouped = table_temp_grouped(:,2:end-1); %remove first and last column
    cdata =  table2array(table_temp_grouped);
    xvalues = table_header_phenotype_type(2:7);
    xvalues =  clean_class_pair_names(xvalues);

    h = heatmap(xvalues,yvalues,cdata);
    %     colormap(jet);
    min_cdata = min(cdata(cdata>0));
    max_cdata = max(cdata(cdata>0));
    colormap_use = [0 0 0 ; jet(max_cdata- min_cdata)];
    colormap(colormap_use);

    set(gca,'XData',xvalues,'FontSize',12);
    set(gca,'YData',yvalues,'FontSize',10);
    h.Title = {'Phenotype Type (Across Grading - Gleason Score - Pairs)';strcat('All Phenotype Type Count:',32,num2str(length(yvalues),'%d'))};
    h.XLabel = 'Class Pairs';
    h.YLabel = 'Phenotype Type';
    set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
    print(fig, '-djpeg',strrep(output_plot_file_name_phenotype_type,'_heatmap.jpg','_grading_heatmap.jpg'), '-r400');
    close all;

    fig =figure(1);


    table_temp_grouped =sortrows(table_phenotype_type_count(:,[1,8:17]),"Count_HE_G3_HE_G4",'descend'); % Count_HE_G3_HE_G4
    table_temp_grouped.Sum = sum(table_temp_grouped{:,2:end},2);
    row_index_non_zero = (table_temp_grouped.Sum>0);
    table_temp_grouped = table_temp_grouped(row_index_non_zero,:);
    table_temp_grouped = sortrows(table_temp_grouped,"Sum",'descend');
    yvalues = table2array(table_temp_grouped(:,1));
    yvalues = strrep(yvalues,'_',' ');
    table_temp_grouped = table_temp_grouped(:,2:end-1); %remove first and last column

    cdata =  table2array(table_temp_grouped);
    xvalues = table_header_phenotype_type(8:17);
    xvalues =  clean_class_pair_names(xvalues);

    h = heatmap(xvalues,yvalues,cdata);
    %     colormap(jet);
    min_cdata = min(cdata(cdata>0));
    max_cdata = max(cdata(cdata>0));
    colormap_use = [0 0 0 ; jet(max_cdata- min_cdata)];
    colormap(colormap_use);

    set(gca,'XData',xvalues,'FontSize',12);
    set(gca,'YData',yvalues,'FontSize',10);
    %     h.Title = 'Phenotype Type (Across HE Prediction Pairs)';
    h.Title = {'Phenotype Type (Across HE Prediction Pairs)';strcat('All Phenotype Type Count:',32,num2str(length(yvalues),'%d'))};
    h.XLabel = 'Class Pairs';
    h.YLabel = 'Phenotype Type';
    set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
    print(fig, '-djpeg',strrep(output_plot_file_name_phenotype_type,'_heatmap.jpg','_prediction_heatmap.jpg'), '-r400');
    close all;

    close all;

    fig =figure(1);


    table_temp_grouped =table_phenotype_type_count(:,[1,18:19]);
    table_temp_grouped.Sum = sum(table_temp_grouped{:,2:end},2);
    row_index_non_zero = (table_temp_grouped.Sum>0);
    table_temp_grouped = table_temp_grouped(row_index_non_zero,:);
    table_temp_grouped = sortrows(table_temp_grouped,"Sum",'descend');
    yvalues = table2array(table_temp_grouped(:,1));
    yvalues = strrep(yvalues,'_',' ');
    table_temp_grouped = table_temp_grouped(:,2:end-1); %remove first and last column

    cdata =  table2array(table_temp_grouped);
    xvalues = table_header_phenotype_type(18:19);
    xvalues =  clean_class_pair_names(xvalues);

    h = heatmap(xvalues,yvalues,cdata);
    %     colormap(jet);
    min_cdata = min(cdata(cdata>0));
    max_cdata = max(cdata(cdata>0));
    colormap_use = [0 0 0 ; jet(max_cdata- min_cdata)];
    colormap(colormap_use);

    set(gca,'XData',xvalues,'FontSize',12);
    set(gca,'YData',yvalues,'FontSize',10);
    %     h.Title = 'Phenotype Type (Across HE Prediction Pairs)';
    h.Title = {'Phenotype Type (Across Metastasis/Local Recurrence Pairs)';strcat('All Phenotype Type Count:',32,num2str(length(yvalues),'%d'))};
    h.XLabel = 'Class Pairs';
    h.YLabel = 'Phenotype Type';
    set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
    print(fig, '-djpeg',strrep(output_plot_file_name_phenotype_type,'_heatmap.jpg','_metastasis_recurrence_heatmap.jpg'), '-r400');
    close all;






    fig =figure(1);
    cdata =  table2array(table_detection_method_count(:,2:end-1));
    xvalues = table_header_detection_name(2:end-1);
    xvalues =  clean_class_pair_names(xvalues);
    yvalues = table2array(table_detection_method_count(:,1));
    yvalues = strrep(yvalues,'_',' ');

    h = heatmap(xvalues,yvalues,cdata,'MissingDataColor',[1.00,1.00,1.00]);
    min_cdata = min(cdata(cdata>0));
    max_cdata = max(cdata(cdata>0));
    colormap_use = [0 0 0 ; jet(max_cdata- min_cdata)];
    colormap(colormap_use);
    set(gca,'XData',xvalues,'FontSize',12);
    set(gca,'YData',yvalues,'FontSize',10);
    h.Title ={'Detection Methods';strcat('All Detection Method Count:',32,num2str(length(yvalues),'%d'))};
    h.XLabel = 'Class Pairs';
    h.YLabel = 'Detection Methods';
    set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
    print(fig, '-djpeg',output_plot_file_name_detection_method, '-r400');

    close all;
    fig =figure(1);
    table_temp_grouped =sortrows(table_detection_method_count(:,1:7),"Count_7(3+4)_7(4+3)",'descend'); % Count_7(3+4)_7(4+3)
    table_temp_grouped.Sum = sum(table_temp_grouped{:,2:end},2);
    row_index_non_zero = (table_temp_grouped.Sum>0);
    table_temp_grouped = table_temp_grouped(row_index_non_zero,:);
    table_temp_grouped = sortrows(table_temp_grouped,"Sum",'descend');

    yvalues = table2array(table_temp_grouped(:,1));
    yvalues = strrep(yvalues,'_',' ');
    table_temp_grouped = table_temp_grouped(:,2:end-1); %remove first and last column
    cdata =  table2array(table_temp_grouped);
    xvalues = table_header_detection_name(2:7);
    xvalues =  clean_class_pair_names(xvalues);

    h = heatmap(xvalues,yvalues,cdata,'MissingDataColor',[1.00,1.00,1.00]);
    min_cdata = min(cdata(cdata>0));
    max_cdata = max(cdata(cdata>0));
    colormap_use = [0 0 0 ; jet(max_cdata- min_cdata)];
    colormap(colormap_use);
    set(gca,'XData',xvalues,'FontSize',12);
    set(gca,'YData',yvalues,'FontSize',10);
    h.Title ={'Detection Methods (Across Grading - Gleason Score - Pairs)';strcat('All Detection Method Count:',32,num2str(length(yvalues),'%d'))};
    h.XLabel = 'Class Pairs';
    h.YLabel = 'Detection Methods';
    set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
    print(fig, '-djpeg',strrep(output_plot_file_name_detection_method,'_heatmap.jpg','_grading_heatmap.jpg'), '-r400');
    close all;

    fig =figure(1);
    table_temp_grouped =sortrows(table_detection_method_count(:,[1,8:17]),"Count_HE_G3_HE_G4",'descend'); % Count_HE_G3_HE_G4
    table_temp_grouped.Sum = sum(table_temp_grouped{:,2:end},2);
    row_index_non_zero = (table_temp_grouped.Sum>0);
    table_temp_grouped = table_temp_grouped(row_index_non_zero,:);
    table_temp_grouped = sortrows(table_temp_grouped,"Sum",'descend');

    yvalues = table2array(table_temp_grouped(:,1));
    yvalues = strrep(yvalues,'_',' ');
    table_temp_grouped = table_temp_grouped(:,2:end-1); %remove first and last column
    cdata =  table2array(table_temp_grouped);
    xvalues = table_header_detection_name(8:17);
    xvalues =  clean_class_pair_names(xvalues);

    h = heatmap(xvalues,yvalues,cdata,'MissingDataColor',[1.00,1.00,1.00]);
    min_cdata = min(cdata(cdata>0));
    max_cdata = max(cdata(cdata>0));
    colormap_use = [0 0 0 ; jet(max_cdata- min_cdata)];
    colormap(colormap_use);
    set(gca,'XData',xvalues,'FontSize',12);
    set(gca,'YData',yvalues,'FontSize',10);
    h.Title = {'Detection Methods (Across HE Prediction Pairs)';strcat('All Detection Method Count:',32,num2str(length(yvalues),'%d'))};
    h.XLabel = 'Class Pairs';
    h.YLabel = 'Detection Methods';
    set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
    print(fig, '-djpeg',strrep(output_plot_file_name_detection_method,'_heatmap.jpg','_prediction_heatmap.jpg'), '-r400');




    close all;

    fig =figure(1);
    table_temp_grouped =table_detection_method_count(:,[1,18:19]);
    table_temp_grouped.Sum = sum(table_temp_grouped{:,2:end},2);
    row_index_non_zero = (table_temp_grouped.Sum>0);
    table_temp_grouped = table_temp_grouped(row_index_non_zero,:);
    table_temp_grouped = sortrows(table_temp_grouped,"Sum",'descend');

    yvalues = table2array(table_temp_grouped(:,1));
    yvalues = strrep(yvalues,'_',' ');
    table_temp_grouped = table_temp_grouped(:,2:end-1); %remove first and last column
    cdata =  table2array(table_temp_grouped);
    xvalues = table_header_detection_name(18:19);
    xvalues =  clean_class_pair_names(xvalues);

    h = heatmap(xvalues,yvalues,cdata,'MissingDataColor',[1.00,1.00,1.00]);
    min_cdata = min(cdata(cdata>0));
    max_cdata = max(cdata(cdata>0));
    colormap_use = [0 0 0 ; jet(max_cdata- min_cdata)];
    colormap(colormap_use);
    set(gca,'XData',xvalues,'FontSize',12);
    set(gca,'YData',yvalues,'FontSize',10);
    h.Title = {'Detection Methods (Across Metastasis/Local Recurrence Pairs)';strcat('All Detection Method Count:',32,num2str(length(yvalues),'%d'))};
    h.XLabel = 'Class Pairs';
    h.YLabel = 'Detection Methods';
    set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
    print(fig, '-djpeg',strrep(output_plot_file_name_detection_method,'_heatmap.jpg','_metastasis_recurrence_heatmap.jpg'), '-r400');


    close all;
    fig =figure(1);

    cdata =  table2array(table_detection_method_ultivue_count(:,2:end-1));
    xvalues = table_header_detection_name(2:end-1);
    xvalues =  clean_class_pair_names(xvalues);
    yvalues = table2array(table_detection_method_ultivue_count(:,1));
    yvalues = strrep(yvalues,'_',' ');

    h = heatmap(xvalues,yvalues,cdata,'MissingDataColor',[1.00,1.00,1.00]);
    min_cdata = min(cdata(cdata>0));
    max_cdata = max(cdata(cdata>0));
    colormap_use = [0 0 0 ; jet(max_cdata- min_cdata)];
    colormap(colormap_use);
    set(gca,'XData',xvalues,'FontSize',12);
    set(gca,'YData',yvalues,'FontSize',10);
    h.Title ={'Ultivue Phenotypes: Detection Methods';strcat('All Detection Method Count:',32,num2str(length(yvalues),'%d'))};
    h.XLabel = 'Class Pairs';
    h.YLabel = 'Detection Methods';
    set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
    print(fig, '-djpeg',output_plot_file_name_detection_method_ultivue, '-r400');

    close all;
    fig =figure(1);
    table_temp_grouped =sortrows(table_detection_method_ultivue_count(:,1:7),"Count_7(3+4)_7(4+3)",'descend'); % Count_7(3+4)_7(4+3)
    table_temp_grouped.Sum = sum(table_temp_grouped{:,2:end},2);
    row_index_non_zero = (table_temp_grouped.Sum>0);
    table_temp_grouped = table_temp_grouped(row_index_non_zero,:);
    table_temp_grouped = sortrows(table_temp_grouped,"Sum",'descend');
    yvalues = table2array(table_temp_grouped(:,1));
    yvalues = strrep(yvalues,'_',' ');

    table_temp_grouped = table_temp_grouped(:,2:end-1); %remove first and last column
    cdata =  table2array(table_temp_grouped);

    xvalues = table_header_detection_name(2:7);
    xvalues =  clean_class_pair_names(xvalues);

    h = heatmap(xvalues,yvalues,cdata,'MissingDataColor',[1.00,1.00,1.00]);
    min_cdata = min(cdata(cdata>0));
    max_cdata = max(cdata(cdata>0));
    colormap_use = [0 0 0 ; jet(max_cdata- min_cdata)];
    colormap(colormap_use);
    set(gca,'XData',xvalues,'FontSize',12);
    set(gca,'YData',yvalues,'FontSize',10);
    h.Title ={'Ultivue Phenotypes: Detection Methods (Across Grading - Gleason Score - Pairs)';strcat('All Detection Method Count:',32,num2str(length(yvalues),'%d'))};
    h.XLabel = 'Class Pairs';
    h.YLabel = 'Detection Methods';
    set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
    print(fig, '-djpeg',strrep(output_plot_file_name_detection_method_ultivue,'_heatmap.jpg','_grading_heatmap.jpg'), '-r400');

    close all;
    fig =figure(1);
    table_temp_grouped =sortrows(table_detection_method_ultivue_count(:,[1,8:17]),"Count_HE_G3_HE_G4",'descend'); % Count_HE_G3_HE_G4
    table_temp_grouped.Sum = sum(table_temp_grouped{:,2:end},2);
    row_index_non_zero = (table_temp_grouped.Sum>0);
    table_temp_grouped = table_temp_grouped(row_index_non_zero,:);
    table_temp_grouped = sortrows(table_temp_grouped,"Sum",'descend');
    yvalues = table2array(table_temp_grouped(:,1));
    yvalues = strrep(yvalues,'_',' ');
    table_temp_grouped = table_temp_grouped(:,2:end-1); %remove first and last column
    cdata =  table2array(table_temp_grouped);
    xvalues = table_header_detection_name(8:17);
    xvalues =  clean_class_pair_names(xvalues);

    h = heatmap(xvalues,yvalues,cdata,'MissingDataColor',[1.00,1.00,1.00]);
    min_cdata = min(cdata(cdata>0));
    max_cdata = max(cdata(cdata>0));
    colormap_use = [0 0 0 ; jet(max_cdata- min_cdata)];
    colormap(colormap_use);
    set(gca,'XData',xvalues,'FontSize',12);
    set(gca,'YData',yvalues,'FontSize',10);
    h.Title = {'Ultivue Phenotypes: Detection Methods (Across HE Prediction Pairs)';strcat('All Detection Method Count:',32,num2str(length(yvalues),'%d'))};
    h.XLabel = 'Class Pairs';
    h.YLabel = 'Detection Methods';
    set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
    print(fig, '-djpeg',strrep(output_plot_file_name_detection_method_ultivue,'_heatmap.jpg','_prediction_heatmap.jpg'), '-r400');
    close all;




    close all;
    fig =figure(1);
    table_temp_grouped =table_detection_method_ultivue_count(:,[1,18:19]);
    table_temp_grouped.Sum = sum(table_temp_grouped{:,2:end},2);
    row_index_non_zero = (table_temp_grouped.Sum>0);
    table_temp_grouped = table_temp_grouped(row_index_non_zero,:);
    table_temp_grouped = sortrows(table_temp_grouped,"Sum",'descend');
    yvalues = table2array(table_temp_grouped(:,1));
    yvalues = strrep(yvalues,'_',' ');
    table_temp_grouped = table_temp_grouped(:,2:end-1); %remove first and last column
    cdata =  table2array(table_temp_grouped);
    xvalues = table_header_detection_name(18:19);
    xvalues =  clean_class_pair_names(xvalues);

    h = heatmap(xvalues,yvalues,cdata,'MissingDataColor',[1.00,1.00,1.00]);
    min_cdata = min(cdata(cdata>0));
    max_cdata = max(cdata(cdata>0));
    colormap_use = [0 0 0 ; jet(max_cdata- min_cdata)];
    colormap(colormap_use);
    set(gca,'XData',xvalues,'FontSize',12);
    set(gca,'YData',yvalues,'FontSize',10);
    h.Title = {'Ultivue Phenotypes: Detection Methods (Across Metastasis/Local Recurrence Pairs)';strcat('All Detection Method Count:',32,num2str(length(yvalues),'%d'))};
    h.XLabel = 'Class Pairs';
    h.YLabel = 'Detection Methods';
    set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
    print(fig, '-djpeg',strrep(output_plot_file_name_detection_method_ultivue,'_heatmap.jpg','_metastasis_recurrence_heatmap.jpg'), '-r400');
    close all;




    %Phenotype grouped according to types
    clear table_phenotype_name_count row_table_1

    for type_index = 1:length(phenotype_type_list)
        row_index_p = (string(consolidated_statistics_table.Type) == string(phenotype_type_list(type_index)));
        consolidated_statistics_table_t = consolidated_statistics_table(row_index_p,:);
        phenotype_list_t = unique([consolidated_statistics_table_t.Phenotype_Name]);
        table_phenotype_name_count = cell2table(cell(0,length(table_header_phenotype_name)), 'VariableNames', table_header_phenotype_name);

        for phenotype_index = 1:length(phenotype_list_t)
            row_table_1{1} =  phenotype_list_t(phenotype_index);
            row_index_t = (string(consolidated_statistics_table_t.Phenotype_Name) == string(phenotype_list_t(phenotype_index)));
            consolidated_statistics_table_t2 = consolidated_statistics_table_t(row_index_t,:);
            for pair_index = 1:length(pair_list)
                row_table_1{pair_index+1} =  0;

                row_index = (string(consolidated_statistics_table_t2.Pair) == string(pair_list(pair_index)));
                if(sum(row_index(:)== 1))
                    temp_table_t = consolidated_statistics_table_t2(row_index,:);
                    row_table_1{pair_index+1} =  height(temp_table_t);
                end
            end
            row_table_1{length(pair_list)+2} = height(consolidated_statistics_table_t2);

            temp_table = cell2table(row_table_1,'VariableNames',table_header_phenotype_name);
            table_phenotype_name_count = [table_phenotype_name_count;temp_table];
            clear temp_table row_table_1
        end

        table_phenotype_name_count =sortrows(table_phenotype_name_count,"Count_All",'descend');


        close all;
        fig =figure(1);
        cdata =  table2array(table_phenotype_name_count(:,2:end-1));
        xvalues = table_header_phenotype_name(2:end-1);
        xvalues =  clean_class_pair_names(xvalues);
        yvalues = table2array(table_phenotype_name_count(:,1));

        switch string(phenotype_type_list(type_index))
            case "Cell Density (#cells/mm^2)"
                output_plot_file_name_phenotype_name =strcat(in_path,'All_significant_pairwise_phenotype_name_density_heatmap.jpg');
                yvalues = strrep(yvalues,'_density','');
                title_string = 'Phenotypes: Cell Density (#cells/mm^2)';
                ylabel_string = 'Cell Density (#cells/mm^2)';
                yfontsize=8;
            case "Mean of Neighbour Density (#cells/mm^2)"
                output_plot_file_name_phenotype_name =strcat(in_path,'All_significant_pairwise_phenotype_name_spatial_mean_of_neighbour_density_mm_heatmap.jpg');
                yvalues = strrep(yvalues,'_Mean_of_Neighbour_Density','');
                title_string = 'Phenotypes: Mean of Neighbour Density (#cells/mm^2)';
                ylabel_string = 'Mean of Neighbour Density (#cells/mm^2)';
                yfontsize=6;
            case "Mean of Mean Neighbour Distance (Micron)"
                output_plot_file_name_phenotype_name =strcat(in_path,'All_significant_pairwise_phenotype_name_spatial_mean_of_mean_heatmap.jpg');
                yvalues = strrep(yvalues,'_Mean_of_Mean_Neighbour_Distance_','');
                title_string = 'Phenotypes: Mean of Mean Neighbour Distance (Micron)';
                ylabel_string = 'Mean of Mean Neighbour Distance (Micron)';
                yfontsize=6;
            case "Mean of Nearest Neighbour Distance (Micron)"
                output_plot_file_name_phenotype_name =strcat(in_path,'All_significant_pairwise_phenotype_name_spatial_mean_of_min_heatmap.jpg');
                yvalues = strrep(yvalues,'_Mean_of_Nearest_Neighbour_Distance_','');
                title_string = 'Phenotypes: Mean of Nearest Neighbour Distance (Micron)';
                ylabel_string = 'Mean of Nearest Neighbour Distance (Micron)';
                yfontsize=6;

        end
        writetable(table_phenotype_name_count,strrep(output_plot_file_name_phenotype_name,'_heatmap.jpg','_data.csv'));

        yvalues = strrep(yvalues,'_',' ');

        h=heatmap(xvalues,yvalues,cdata);
        %         colormap(jet);
        min_cdata = min(cdata(cdata>0));
        max_cdata = max(cdata(cdata>0));
        colormap_use = [0 0 0 ; jet(max_cdata- min_cdata)];
        colormap(colormap_use);
        set(gca,'XData',xvalues,'FontSize',6);
        set(gca,'YData',yvalues,'FontSize',yfontsize+4);
        title({title_string;strcat('All Phenotype Count:',32,num2str(length(yvalues),'%d'))});
        xlabel('Class Pairs');
        ylabel(ylabel_string);
        set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
        print(fig, '-djpeg',output_plot_file_name_phenotype_name, '-r400');



        %grading
        close all;
        fig =figure(1);
        table_temp_grouped =sortrows(table_phenotype_name_count(:,1:7),"Count_7(3+4)_7(4+3)",'descend'); % Count_7(3+4)_7(4+3)
        table_temp_grouped.Sum = sum(table_temp_grouped{:,2:end},2);
        row_index_non_zero = (table_temp_grouped.Sum>0);
        table_temp_grouped = table_temp_grouped(row_index_non_zero,:);
        table_temp_grouped = sortrows(table_temp_grouped,"Sum",'descend');

        yvalues = table2array(table_temp_grouped(:,1));
        yvalues = strrep(yvalues,'_density','');
        yvalues = strrep(yvalues,'_Mean_of_Neighbour_Density','');
        yvalues = strrep(yvalues,'_Mean_of_Mean_Neighbour_Distance_','');
        yvalues = strrep(yvalues,'_Mean_of_Nearest_Neighbour_Distance_','');
        yvalues = strrep(yvalues,'_',' ');

        table_temp_grouped = table_temp_grouped(:,2:end-1); %remove first and last column
        cdata =  table2array(table_temp_grouped);
        xvalues = table_header_phenotype_name(2:7);
        xvalues =  clean_class_pair_names(xvalues);

        h=heatmap(xvalues,yvalues,cdata);
        %         colormap(jet);
        min_cdata = min(cdata(cdata>0));
        max_cdata = max(cdata(cdata>0));
        colormap_use = [0 0 0 ; jet(max_cdata- min_cdata)];
        colormap(colormap_use);

        set(gca,'XData',xvalues,'FontSize',6);
        set(gca,'YData',yvalues,'FontSize',yfontsize+4);
        title({strcat(title_string,32,'(Across Grading - Gleason Score - Pairs)');strcat('All Phenotype Count:',32,num2str(length(yvalues),'%d'))});
        xlabel('Class Pairs');
        ylabel(ylabel_string);
        set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
        print(fig, '-djpeg',strrep(output_plot_file_name_phenotype_name,'_heatmap.jpg','_grading_heatmap.jpg'), '-r400');

        %prediction
        close all;
        fig =figure(1);
        table_temp_grouped =sortrows(table_phenotype_name_count(:,[1,8:17]),"Count_HE_G3_HE_G4",'descend'); % Count_HE_G3_HE_G4
        table_temp_grouped.Sum = sum(table_temp_grouped{:,2:end},2);
        row_index_non_zero = (table_temp_grouped.Sum>0);
        table_temp_grouped = table_temp_grouped(row_index_non_zero,:);
        table_temp_grouped = sortrows(table_temp_grouped,"Sum",'descend');

        yvalues = table2array(table_temp_grouped(:,1));
        yvalues = strrep(yvalues,'_density','');
        yvalues = strrep(yvalues,'_Mean_of_Neighbour_Density','');
        yvalues = strrep(yvalues,'_Mean_of_Mean_Neighbour_Distance_','');
        yvalues = strrep(yvalues,'_Mean_of_Nearest_Neighbour_Distance_','');
        yvalues = strrep(yvalues,'_',' ');

        table_temp_grouped = table_temp_grouped(:,2:end-1); %remove first and last column
        cdata =  table2array(table_temp_grouped);
        xvalues = table_header_phenotype_name(8:17);
        xvalues =  clean_class_pair_names(xvalues);

        h=heatmap(xvalues,yvalues,cdata);
        %         colormap(jet);
        min_cdata = min(cdata(cdata>0));
        max_cdata = max(cdata(cdata>0));
        colormap_use = [0 0 0 ; jet(max_cdata- min_cdata)];
        colormap(colormap_use);

        set(gca,'XData',xvalues,'FontSize',6);
        set(gca,'YData',yvalues,'FontSize',yfontsize+4);
        title({strcat(title_string,32,'(Across HE Prediction Pairs)');strcat('All Phenotype Count:',32,num2str(length(yvalues),'%d'))});
        xlabel('Class Pairs');
        ylabel(ylabel_string);
        set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
        print(fig, '-djpeg',strrep(output_plot_file_name_phenotype_name,'_heatmap.jpg','_prediction_heatmap.jpg'), '-r400');


        %Metastasis  Local Recurrence
        close all;
        fig =figure(1);
        table_temp_grouped =table_phenotype_name_count(:,[1,18:19]);
        table_temp_grouped.Sum = sum(table_temp_grouped{:,2:end},2);
        row_index_non_zero = (table_temp_grouped.Sum>0);
        table_temp_grouped = table_temp_grouped(row_index_non_zero,:);
        table_temp_grouped = sortrows(table_temp_grouped,"Sum",'descend');

        yvalues = table2array(table_temp_grouped(:,1));
        yvalues = strrep(yvalues,'_density','');
        yvalues = strrep(yvalues,'_Mean_of_Neighbour_Density','');
        yvalues = strrep(yvalues,'_Mean_of_Mean_Neighbour_Distance_','');
        yvalues = strrep(yvalues,'_Mean_of_Nearest_Neighbour_Distance_','');
        yvalues = strrep(yvalues,'_',' ');

        table_temp_grouped = table_temp_grouped(:,2:end-1); %remove first and last column
        cdata =  table2array(table_temp_grouped);
        xvalues = table_header_phenotype_name(18:19);
        xvalues =  clean_class_pair_names(xvalues);

        h=heatmap(xvalues,yvalues,cdata);
        %         colormap(jet);
        min_cdata = min(cdata(cdata>0));
        max_cdata = max(cdata(cdata>0));
        colormap_use = [0 0 0 ; jet(max_cdata- min_cdata)];
        colormap(colormap_use);

        set(gca,'XData',xvalues,'FontSize',6);
        set(gca,'YData',yvalues,'FontSize',yfontsize+4);
        title({strcat(title_string,32,'(Across Metastasis/Local Recurrence Pairs)');strcat('All Phenotype Count:',32,num2str(length(yvalues),'%d'))});
        xlabel('Class Pairs');
        ylabel(ylabel_string);
        set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
        print(fig, '-djpeg',strrep(output_plot_file_name_phenotype_name,'_heatmap.jpg','_metastasis_recurrence_heatmap.jpg'), '-r400');





        close all;
        table_phenotype_name_count =  cell2table(cell(0,length(table_header_phenotype_name)), 'VariableNames', table_header_phenotype_name);

        switch string(phenotype_type_list(type_index))
            case "Cell Density (#cells/mm^2)"

                phenotype_list_Exclusive = phenotype_list_t(~contains(phenotype_list_t,'Inclusive'));
                phenotype_list_Inclusive = phenotype_list_t(contains(phenotype_list_t,'Inclusive'));
                clear temp_table row_table_1
                for phenotype_index = 1:length(phenotype_list_Exclusive)
                    row_table_1{1} =  phenotype_list_Exclusive(phenotype_index);

                    row_index_p = (string(consolidated_statistics_table_t.Phenotype_Name) == string(phenotype_list_Exclusive(phenotype_index)));
                    consolidated_statistics_table_t2 = consolidated_statistics_table_t(row_index_p,:);
                    for pair_index = 1:length(pair_list)
                        row_table_1{pair_index+1} =  0;
                        row_index = (string(consolidated_statistics_table_t2.Pair) == string(pair_list(pair_index)));
                        if(sum(row_index(:)== 1))
                            temp_table_t = consolidated_statistics_table_t2(row_index,:);
                            row_table_1{pair_index+1} =  height(temp_table_t);
                        end
                    end
                    row_table_1{length(pair_list)+2} = height(consolidated_statistics_table_t2);
                    temp_table = cell2table(row_table_1,'VariableNames',table_header_phenotype_name);
                    table_phenotype_name_count = [table_phenotype_name_count;temp_table];
                    clear temp_table row_table_1
                end

                table_phenotype_name_count_exclusive =sortrows(table_phenotype_name_count,"Count_All",'descend');
                table_phenotype_name_count =  cell2table(cell(0,length(table_header_phenotype_name)), 'VariableNames', table_header_phenotype_name);

                for phenotype_index = 1:length(phenotype_list_Inclusive)
                    row_table_1{1} =  phenotype_list_Inclusive(phenotype_index);
                    row_index_p = (string(consolidated_statistics_table_t.Phenotype_Name) == string(phenotype_list_Inclusive(phenotype_index)));
                    consolidated_statistics_table_t2 = consolidated_statistics_table_t(row_index_p,:);
                    for pair_index = 1:length(pair_list)
                        row_table_1{pair_index+1} =  0;
                        row_index = (string(consolidated_statistics_table_t2.Pair) == string(pair_list(pair_index)));
                        if(sum(row_index(:)== 1))
                            temp_table_t = consolidated_statistics_table_t2(row_index,:);
                            row_table_1{pair_index+1} =  height(temp_table_t);
                        end
                    end
                    row_table_1{length(pair_list)+2} = height(consolidated_statistics_table_t2);
                    temp_table = cell2table(row_table_1,'VariableNames',table_header_phenotype_name);
                    table_phenotype_name_count = [table_phenotype_name_count;temp_table];
                    clear temp_table row_table_1
                end

                table_phenotype_name_count_inclusive =sortrows(table_phenotype_name_count,"Count_All",'descend');
                clear  table_phenotype_name_count;
                cdata =  table2array(table_phenotype_name_count_inclusive(:,2:end-1));
                xvalues = table_header_phenotype_name(2:end-1);
                xvalues =  clean_class_pair_names(xvalues);
                yvalues = table2array(table_phenotype_name_count_inclusive(:,1));
                yvalues = strrep(yvalues,'_density','');
                yvalues = strrep(yvalues,'_',' ');

                close all;
                fig = figure(1);
                h=heatmap(xvalues,yvalues,cdata);
                %                 colormap(jet);
                min_cdata = min(cdata(cdata>0));
                max_cdata = max(cdata(cdata>0));
                colormap_use = [0 0 0 ; jet(max_cdata- min_cdata)];
                colormap(colormap_use);

                set(gca,'XData',xvalues,'FontSize',6);
                set(gca,'YData',yvalues,'FontSize',yfontsize+4);
                title({strcat(title_string,32,32,'Inclusive only');strcat('All Phenotype Count:',32,num2str(length(yvalues),'%d'))});
                xlabel('Class Pairs');
                ylabel(ylabel_string);
                set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
                print(fig, '-djpeg',strrep(output_plot_file_name_phenotype_name,'_heatmap.jpg','_Inclusive_heatmap.jpg'), '-r400');

                close all;
                fig = figure(1);

                table_temp_grouped =sortrows(table_phenotype_name_count_inclusive(:,1:7),"Count_7(3+4)_7(4+3)",'descend'); % Count_7(3+4)_7(4+3)
                table_temp_grouped.Sum = sum(table_temp_grouped{:,2:end},2);
                row_index_non_zero = (table_temp_grouped.Sum>0);
                table_temp_grouped = table_temp_grouped(row_index_non_zero,:);
                table_temp_grouped = sortrows(table_temp_grouped,"Sum",'descend');

                yvalues = table2array(table_temp_grouped(:,1));
                yvalues = strrep(yvalues,'_density','');
                yvalues = strrep(yvalues,'_',' ');
                table_temp_grouped = table_temp_grouped(:,2:end-1); %remove first and last column
                cdata =  table2array(table_temp_grouped);

                xvalues = table_header_phenotype_name(2:7);
                xvalues =  clean_class_pair_names(xvalues);

                h=heatmap(xvalues,yvalues,cdata);
                %                 colormap(jet);
                min_cdata = min(cdata(cdata>0));
                max_cdata = max(cdata(cdata>0));
                colormap_use = [0 0 0 ; jet(max_cdata- min_cdata)];
                colormap(colormap_use);
                set(gca,'XData',xvalues,'FontSize',6);
                set(gca,'YData',yvalues,'FontSize',yfontsize+4);
                title({strcat(title_string,32,32,'Inclusive only (Across Grading - Gleason Score - Pairs)');strcat('All Phenotype Count:',32,num2str(length(yvalues),'%d'))});
                xlabel('Class Pairs');
                ylabel(ylabel_string);
                set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
                print(fig, '-djpeg',strrep(output_plot_file_name_phenotype_name,'_heatmap.jpg','_Inclusive_grading_heatmap.jpg'), '-r400');

                close all;
                fig = figure(1);


                table_temp_grouped =sortrows(table_phenotype_name_count_inclusive(:,[1,8:17]),"Count_HE_G3_HE_G4",'descend'); % Count_HE_G3_HE_G4
                table_temp_grouped.Sum = sum(table_temp_grouped{:,2:end},2);
                row_index_non_zero = (table_temp_grouped.Sum>0);
                table_temp_grouped = table_temp_grouped(row_index_non_zero,:);
                table_temp_grouped = sortrows(table_temp_grouped,"Sum",'descend');
                yvalues = table2array(table_temp_grouped(:,1));
                yvalues = strrep(yvalues,'_density','');
                yvalues = strrep(yvalues,'_',' ');
                table_temp_grouped = table_temp_grouped(:,2:end-1); %remove first and last column
                cdata =  table2array(table_temp_grouped);
                xvalues = table_header_phenotype_name(8:17);
                xvalues =  clean_class_pair_names(xvalues);

                h=heatmap(xvalues,yvalues,cdata);
                %                 colormap(jet);
                min_cdata = min(cdata(cdata>0));
                max_cdata = max(cdata(cdata>0));
                colormap_use = [0 0 0 ; jet(max_cdata- min_cdata)];
                colormap(colormap_use);

                set(gca,'XData',xvalues,'FontSize',6);
                set(gca,'YData',yvalues,'FontSize',yfontsize+4);
                title({strcat(title_string,32,32,'Inclusive only (Across HE Prediction Pairs)');strcat('All Phenotype Count:',32,num2str(length(yvalues),'%d'))});
                xlabel('Class Pairs');
                ylabel(ylabel_string);
                set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
                print(fig, '-djpeg',strrep(output_plot_file_name_phenotype_name,'_heatmap.jpg','_Inclusive_prediction_heatmap.jpg'), '-r400');
                close all;


                close all;
                fig = figure(1);


                table_temp_grouped =table_phenotype_name_count_inclusive(:,[1,18:19]);
                table_temp_grouped.Sum = sum(table_temp_grouped{:,2:end},2);
                row_index_non_zero = (table_temp_grouped.Sum>0);
                table_temp_grouped = table_temp_grouped(row_index_non_zero,:);
                table_temp_grouped = sortrows(table_temp_grouped,"Sum",'descend');
                yvalues = table2array(table_temp_grouped(:,1));
                yvalues = strrep(yvalues,'_density','');
                yvalues = strrep(yvalues,'_',' ');
                table_temp_grouped = table_temp_grouped(:,2:end-1); %remove first and last column
                cdata =  table2array(table_temp_grouped);
                xvalues = table_header_phenotype_name(18:19);
                xvalues =  clean_class_pair_names(xvalues);

                h=heatmap(xvalues,yvalues,cdata);
                %                 colormap(jet);
                min_cdata = min(cdata(cdata>0));
                max_cdata = max(cdata(cdata>0));
                colormap_use = [0 0 0 ; jet(max_cdata- min_cdata)];
                colormap(colormap_use);

                set(gca,'XData',xvalues,'FontSize',6);
                set(gca,'YData',yvalues,'FontSize',yfontsize+4);
                title({strcat(title_string,32,32,'Inclusive only (Across Metastasis/Local Recurrence Pairs)');strcat('All Phenotype Count:',32,num2str(length(yvalues),'%d'))});
                xlabel('Class Pairs');
                ylabel(ylabel_string);
                set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
                print(fig, '-djpeg',strrep(output_plot_file_name_phenotype_name,'_heatmap.jpg','_Inclusive_metastasis_recurrence_heatmap.jpg'), '-r400');
                close all;


                fig = figure(1);
                cdata =  table2array(table_phenotype_name_count_exclusive(:,2:end-1));
                xvalues = table_header_phenotype_name(2:end-1);
                yvalues = table2array(table_phenotype_name_count_exclusive(:,1));
                yvalues = strrep(yvalues,'_density','');
                yvalues = strrep(yvalues,'_',' ');
                xvalues =  clean_class_pair_names(xvalues);

                h=heatmap(xvalues,yvalues,cdata);
                %                 colormap(jet);
                min_cdata = min(cdata(cdata>0));
                max_cdata = max(cdata(cdata>0));
                colormap_use = [0 0 0 ; jet(max_cdata- min_cdata)];
                colormap(colormap_use);
                set(gca,'XData',xvalues,'FontSize',6);
                set(gca,'YData',yvalues,'FontSize',yfontsize+4);
                title({strcat(title_string,32,32,'Exclusive only');strcat('All Phenotype Count:',32,num2str(length(yvalues),'%d'))});
                xlabel('Class Pairs');
                ylabel(ylabel_string);
                set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
                print(fig, '-djpeg',strrep(output_plot_file_name_phenotype_name,'_heatmap.jpg','_Exclusive_heatmap.jpg'), '-r400');
                close all;



                fig = figure(1);
                table_temp_grouped =sortrows(table_phenotype_name_count_exclusive(:,1:7),"Count_7(3+4)_7(4+3)",'descend'); % Count_7(3+4)_7(4+3)
                table_temp_grouped.Sum = sum(table_temp_grouped{:,2:end},2);
                row_index_non_zero = (table_temp_grouped.Sum>0);
                table_temp_grouped = table_temp_grouped(row_index_non_zero,:);
                table_temp_grouped = sortrows(table_temp_grouped,"Sum",'descend');
                yvalues = table2array(table_temp_grouped(:,1));
                yvalues = strrep(yvalues,'_density','');
                yvalues = strrep(yvalues,'_',' ');

                table_temp_grouped = table_temp_grouped(:,2:end-1); %remove first and last column
                cdata =  table2array(table_temp_grouped);
                xvalues = table_header_phenotype_name(2:7);
                xvalues =  clean_class_pair_names(xvalues);
                h=heatmap(xvalues,yvalues,cdata);
                %                 colormap(jet);
                min_cdata = min(cdata(cdata>0));
                max_cdata = max(cdata(cdata>0));
                colormap_use = [0 0 0 ; jet(max_cdata- min_cdata)];
                colormap(colormap_use);

                set(gca,'XData',xvalues,'FontSize',6);
                set(gca,'YData',yvalues,'FontSize',yfontsize+4);
                title({strcat(title_string,32,32,'Exclusive only (Across Grading - Gleason Score - Pairs)');strcat('All Phenotype Count:',32,num2str(length(yvalues),'%d'))});
                xlabel('Class Pairs');
                ylabel(ylabel_string);
                set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
                print(fig, '-djpeg',strrep(output_plot_file_name_phenotype_name,'_heatmap.jpg','_Exclusive_grading_heatmap.jpg'), '-r400');

                close all;
                fig = figure(1);

                table_temp_grouped =sortrows(table_phenotype_name_count_exclusive(:,[1,8:17]),"Count_HE_G3_HE_G4",'descend'); % Count_HE_G3_HE_G4
                table_temp_grouped.Sum = sum(table_temp_grouped{:,2:end},2);
                row_index_non_zero = (table_temp_grouped.Sum>0);
                table_temp_grouped = table_temp_grouped(row_index_non_zero,:);
                table_temp_grouped = sortrows(table_temp_grouped,"Sum",'descend');

                yvalues = table2array(table_temp_grouped(:,1));
                yvalues = strrep(yvalues,'_density','');
                yvalues = strrep(yvalues,'_',' ');

                table_temp_grouped = table_temp_grouped(:,2:end-1); %remove first and last column
                cdata =  table2array(table_temp_grouped);
                xvalues = table_header_phenotype_name(8:17);
                xvalues =  clean_class_pair_names(xvalues);

                h=heatmap(xvalues,yvalues,cdata);
                %                 colormap(jet);
                min_cdata = min(cdata(cdata>0));
                max_cdata = max(cdata(cdata>0));
                colormap_use = [0 0 0 ; jet(max_cdata- min_cdata)];
                colormap(colormap_use);

                set(gca,'XData',xvalues,'FontSize',6);
                set(gca,'YData',yvalues,'FontSize',yfontsize+4);
                title({strcat(title_string,32,32,'Exclusive only (Across HE Prediction Pairs)');strcat('All Phenotype Count:',32,num2str(length(yvalues),'%d'))});
                xlabel('Class Pairs');
                ylabel(ylabel_string);
                set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
                print(fig, '-djpeg',strrep(output_plot_file_name_phenotype_name,'_heatmap.jpg','_Exclusive_prediction_heatmap.jpg'), '-r400');
                close all;


                close all;
                fig = figure(1);

                table_temp_grouped =table_phenotype_name_count_exclusive(:,[1,18:19]);
                table_temp_grouped.Sum = sum(table_temp_grouped{:,2:end},2);
                row_index_non_zero = (table_temp_grouped.Sum>0);
                table_temp_grouped = table_temp_grouped(row_index_non_zero,:);
                table_temp_grouped = sortrows(table_temp_grouped,"Sum",'descend');

                yvalues = table2array(table_temp_grouped(:,1));
                yvalues = strrep(yvalues,'_density','');
                yvalues = strrep(yvalues,'_',' ');

                table_temp_grouped = table_temp_grouped(:,2:end-1); %remove first and last column
                cdata =  table2array(table_temp_grouped);
                xvalues = table_header_phenotype_name(18:19);
                xvalues =  clean_class_pair_names(xvalues);

                h=heatmap(xvalues,yvalues,cdata);
                %                 colormap(jet);
                min_cdata = min(cdata(cdata>0));
                max_cdata = max(cdata(cdata>0));
                colormap_use = [0 0 0 ; jet(max_cdata- min_cdata)];
                colormap(colormap_use);

                set(gca,'XData',xvalues,'FontSize',6);
                set(gca,'YData',yvalues,'FontSize',yfontsize+4);
                title({strcat(title_string,32,32,'Exclusive only (Across Metastasis/Local Recurrence Pairs)');strcat('All Phenotype Count:',32,num2str(length(yvalues),'%d'))});
                xlabel('Class Pairs');
                ylabel(ylabel_string);
                set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
                print(fig, '-djpeg',strrep(output_plot_file_name_phenotype_name,'_heatmap.jpg','_Exclusive_metastasis_recurrence_heatmap.jpg'), '-r400');
                close all;

            case {"Mean of Neighbour Density (#cells/mm^2)","Mean of Mean Neighbour Distance (Micron)","Mean of Nearest Neighbour Distance (Micron)"}
                phenotype_list_panck = phenotype_list_t(contains(phenotype_list_t,'from_panCK_Exclusive'));
                phenotype_list_not_panck = phenotype_list_t(~contains(phenotype_list_t,'from_panCK_Exclusive'));

                table_phenotype_name_count =  cell2table(cell(0,length(table_header_phenotype_name)), 'VariableNames', table_header_phenotype_name);
                clear temp_table row_table_1
                for phenotype_index = 1:length(phenotype_list_panck)
                    row_table_1{1} =  phenotype_list_panck(phenotype_index);

                    row_index_p = (string(consolidated_statistics_table_t.Phenotype_Name) == string(phenotype_list_panck(phenotype_index)));
                    consolidated_statistics_table_t2 = consolidated_statistics_table_t(row_index_p,:);
                    for pair_index = 1:length(pair_list)
                        row_table_1{pair_index+1} =  0;
                        row_index = (string(consolidated_statistics_table_t2.Pair) == string(pair_list(pair_index)));
                        if(sum(row_index(:)== 1))
                            temp_table_t = consolidated_statistics_table_t2(row_index,:);
                            row_table_1{pair_index+1} =  height(temp_table_t);
                        end
                    end
                    row_table_1{length(pair_list)+2} = height(consolidated_statistics_table_t2);
                    temp_table = cell2table(row_table_1,'VariableNames',table_header_phenotype_name);
                    table_phenotype_name_count = [table_phenotype_name_count;temp_table];
                    clear temp_table row_table_1
                end

                table_phenotype_name_count_panck =sortrows(table_phenotype_name_count,"Count_All",'descend');
                table_phenotype_name_count =  cell2table(cell(0,length(table_header_phenotype_name)), 'VariableNames', table_header_phenotype_name);
                clear temp_table row_table_1

                for phenotype_index = 1:length(phenotype_list_not_panck)
                    row_table_1{1} =  phenotype_list_not_panck(phenotype_index);
                    row_index_p = (string(consolidated_statistics_table_t.Phenotype_Name) == string(phenotype_list_not_panck(phenotype_index)));
                    consolidated_statistics_table_t2 = consolidated_statistics_table_t(row_index_p,:);
                    for pair_index = 1:length(pair_list)
                        row_table_1{pair_index+1} =  0;
                        row_index = (string(consolidated_statistics_table_t2.Pair) == string(pair_list(pair_index)));
                        if(sum(row_index(:)== 1))
                            temp_table_t = consolidated_statistics_table_t2(row_index,:);
                            row_table_1{pair_index+1} =  height(temp_table_t);
                        end
                    end
                    row_table_1{length(pair_list)+2} = height(consolidated_statistics_table_t2);
                    temp_table = cell2table(row_table_1,'VariableNames',table_header_phenotype_name);
                    table_phenotype_name_count = [table_phenotype_name_count;temp_table];
                    clear temp_table row_table_1
                end

                table_phenotype_name_count_not_panck =sortrows(table_phenotype_name_count,"Count_All",'descend');


                clear table_phenotype_name_count ;

                close all;
                fig = figure(1);
                cdata =  table2array(table_phenotype_name_count_panck(:,2:end-1));
                xvalues = table_header_phenotype_name(2:end-1);
                xvalues =  clean_class_pair_names(xvalues);
                yvalues = table2array(table_phenotype_name_count_panck(:,1));
                yvalues = strrep(yvalues,'_Mean_of_Neighbour_Density','');
                yvalues = strrep(yvalues,'_Mean_of_Mean_Neighbour_Distance_','');
                yvalues = strrep(yvalues,'_Mean_of_Nearest_Neighbour_Distance_','');
                yvalues = strrep(yvalues,'_',' ');

                h=heatmap(xvalues,yvalues,cdata);
                %                 colormap(jet);
                min_cdata = min(cdata(cdata>0));
                max_cdata = max(cdata(cdata>0));
                colormap_use = [0 0 0 ; jet(max_cdata- min_cdata)];
                colormap(colormap_use);
                set(gca,'XData',xvalues,'FontSize',6);
                set(gca,'YData',yvalues,'FontSize',yfontsize+2);
                title({strcat(title_string,32,32,'In panCK Exclusive Neighbourhood');strcat('All Phenotype Count:',32,num2str(length(yvalues),'%d'))});
                xlabel('Class Pairs');
                ylabel(ylabel_string);
                set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
                print(fig, '-djpeg',strrep(output_plot_file_name_phenotype_name,'_heatmap.jpg','_from_panCK_Exclusive_heatmap.jpg'), '-r400');



                close all;
                fig = figure(1);
                table_temp_grouped =sortrows(table_phenotype_name_count_panck(:,1:7),"Count_7(3+4)_7(4+3)",'descend'); % Count_7(3+4)_7(4+3)
                table_temp_grouped.Sum = sum(table_temp_grouped{:,2:end},2);
                row_index_non_zero = (table_temp_grouped.Sum>0);
                table_temp_grouped = table_temp_grouped(row_index_non_zero,:);
                table_temp_grouped = sortrows(table_temp_grouped,"Sum",'descend');

                yvalues = table2array(table_temp_grouped(:,1));
                yvalues = strrep(yvalues,'_Mean_of_Neighbour_Density','');
                yvalues = strrep(yvalues,'_Mean_of_Mean_Neighbour_Distance_','');
                yvalues = strrep(yvalues,'_Mean_of_Nearest_Neighbour_Distance_','');
                yvalues = strrep(yvalues,'_',' ');

                table_temp_grouped = table_temp_grouped(:,2:end-1); %remove first and last column
                cdata =  table2array(table_temp_grouped);
                xvalues = table_header_phenotype_name(2:7);
                xvalues =  clean_class_pair_names(xvalues);

                h=heatmap(xvalues,yvalues,cdata);
                %                 colormap(jet);
                min_cdata = min(cdata(cdata>0));
                max_cdata = max(cdata(cdata>0));
                colormap_use = [0 0 0 ; jet(max_cdata- min_cdata)];
                colormap(colormap_use);

                set(gca,'XData',xvalues,'FontSize',6);
                set(gca,'YData',yvalues,'FontSize',yfontsize+2);
                title({strcat(title_string,32,32,'In panCK Exclusive Neighbourhood (Across Grading - Gleason Score - Pairs)');strcat('All Phenotype Count:',32,num2str(length(yvalues),'%d'))});
                xlabel('Class Pairs');
                ylabel(ylabel_string);
                set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
                print(fig, '-djpeg',strrep(output_plot_file_name_phenotype_name,'_heatmap.jpg','_from_panCK_Exclusive_grading_heatmap.jpg'), '-r400');




                close all;
                fig = figure(1);
                table_temp_grouped =sortrows(table_phenotype_name_count_panck(:,[1,8:17]),"Count_HE_G3_HE_G4",'descend'); % Count_HE_G3_HE_G4
                table_temp_grouped.Sum = sum(table_temp_grouped{:,2:end},2);
                row_index_non_zero = (table_temp_grouped.Sum>0);
                table_temp_grouped = table_temp_grouped(row_index_non_zero,:);
                table_temp_grouped = sortrows(table_temp_grouped,"Sum",'descend');

                yvalues = table2array(table_temp_grouped(:,1));
                yvalues = strrep(yvalues,'_Mean_of_Neighbour_Density','');
                yvalues = strrep(yvalues,'_Mean_of_Mean_Neighbour_Distance_','');
                yvalues = strrep(yvalues,'_Mean_of_Nearest_Neighbour_Distance_','');
                yvalues = strrep(yvalues,'_',' ');
                table_temp_grouped = table_temp_grouped(:,2:end-1); %remove first and last column
                cdata =  table2array(table_temp_grouped);
                xvalues = table_header_phenotype_name(8:17);
                xvalues =  clean_class_pair_names(xvalues);

                h=heatmap(xvalues,yvalues,cdata);
                %                 colormap(jet);
                min_cdata = min(cdata(cdata>0));
                max_cdata = max(cdata(cdata>0));
                colormap_use = [0 0 0 ; jet(max_cdata- min_cdata)];
                colormap(colormap_use);

                set(gca,'XData',xvalues,'FontSize',6);
                set(gca,'YData',yvalues,'FontSize',yfontsize+2);
                title({strcat(title_string,32,32,'In panCK Exclusive Neighbourhood (Across HE Prediction Pairs)');strcat('All Phenotype Count:',32,num2str(length(yvalues),'%d'))});
                xlabel('Class Pairs');
                ylabel(ylabel_string);
                set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
                print(fig, '-djpeg',strrep(output_plot_file_name_phenotype_name,'_heatmap.jpg','_from_panCK_Exclusive_prediction_heatmap.jpg'), '-r400');





                close all;
                fig = figure(1);
                table_temp_grouped =table_phenotype_name_count_panck(:,[1,18:19]);
                table_temp_grouped.Sum = sum(table_temp_grouped{:,2:end},2);
                row_index_non_zero = (table_temp_grouped.Sum>0);
                table_temp_grouped = table_temp_grouped(row_index_non_zero,:);
                table_temp_grouped = sortrows(table_temp_grouped,"Sum",'descend');

                yvalues = table2array(table_temp_grouped(:,1));
                yvalues = strrep(yvalues,'_Mean_of_Neighbour_Density','');
                yvalues = strrep(yvalues,'_Mean_of_Mean_Neighbour_Distance_','');
                yvalues = strrep(yvalues,'_Mean_of_Nearest_Neighbour_Distance_','');
                yvalues = strrep(yvalues,'_',' ');
                table_temp_grouped = table_temp_grouped(:,2:end-1); %remove first and last column
                cdata =  table2array(table_temp_grouped);
                xvalues = table_header_phenotype_name(18:19);
                xvalues =  clean_class_pair_names(xvalues);

                h=heatmap(xvalues,yvalues,cdata);
                %                 colormap(jet);
                min_cdata = min(cdata(cdata>0));
                max_cdata = max(cdata(cdata>0));
                colormap_use = [0 0 0 ; jet(max_cdata- min_cdata)];
                colormap(colormap_use);

                set(gca,'XData',xvalues,'FontSize',6);
                set(gca,'YData',yvalues,'FontSize',yfontsize+2);
                title({strcat(title_string,32,32,'In panCK Exclusive Neighbourhood (Across Metastasis/Local Recurrence Pairs)');strcat('All Phenotype Count:',32,num2str(length(yvalues),'%d'))});
                xlabel('Class Pairs');
                ylabel(ylabel_string);
                set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
                print(fig, '-djpeg',strrep(output_plot_file_name_phenotype_name,'_heatmap.jpg','_from_panCK_Exclusive_metastasis_recurrence_heatmap.jpg'), '-r400');


                close all;
                fig = figure(1);
                cdata =  table2array(table_phenotype_name_count_not_panck(:,2:end-1));
                xvalues = table_header_phenotype_name(2:end-1);
                xvalues =  clean_class_pair_names(xvalues);
                yvalues = table2array(table_phenotype_name_count_not_panck(:,1));
                yvalues = strrep(yvalues,'_Mean_of_Neighbour_Density','');
                yvalues = strrep(yvalues,'_Mean_of_Mean_Neighbour_Distance_','');
                yvalues = strrep(yvalues,'_Mean_of_Nearest_Neighbour_Distance_','');
                yvalues = strrep(yvalues,'_',' ');

                h=heatmap(xvalues,yvalues,cdata);
                %                 colormap(jet);
                min_cdata = min(cdata(cdata>0));
                max_cdata = max(cdata(cdata>0));
                colormap_use = [0 0 0 ; jet(max_cdata- min_cdata)];
                colormap(colormap_use);

                set(gca,'XData',xvalues,'FontSize',6);
                set(gca,'YData',yvalues,'FontSize',yfontsize+1);
                title({strcat(title_string,32,32,'NOT In panCK Exclusive Neighbourhood');strcat('All Phenotype Count:',32,num2str(length(yvalues),'%d'))});
                xlabel('Class Pairs');
                ylabel(ylabel_string);
                set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
                print(fig, '-djpeg',strrep(output_plot_file_name_phenotype_name,'_heatmap.jpg','_not_from_panCK_Exclusive_heatmap.jpg'), '-r400');
                close all;

                fig = figure(1);



                table_temp_grouped =sortrows(table_phenotype_name_count_not_panck(:,1:7),"Count_7(3+4)_7(4+3)",'descend'); % Count_7(3+4)_7(4+3)
                table_temp_grouped.Sum = sum(table_temp_grouped{:,2:end},2);
                row_index_non_zero = (table_temp_grouped.Sum>0);
                table_temp_grouped = table_temp_grouped(row_index_non_zero,:);
                table_temp_grouped = sortrows(table_temp_grouped,"Sum",'descend');
                yvalues = table2array(table_temp_grouped(:,1));
                yvalues = strrep(yvalues,'_Mean_of_Neighbour_Density','');
                yvalues = strrep(yvalues,'_Mean_of_Mean_Neighbour_Distance_','');
                yvalues = strrep(yvalues,'_Mean_of_Nearest_Neighbour_Distance_','');
                yvalues = strrep(yvalues,'_',' ');
                table_temp_grouped = table_temp_grouped(:,2:end-1); %remove first and last column
                cdata =  table2array(table_temp_grouped);
                xvalues = table_header_phenotype_name(2:7);
                xvalues =  clean_class_pair_names(xvalues);



                h=heatmap(xvalues,yvalues,cdata);
                %                 colormap(jet);
                min_cdata = min(cdata(cdata>0));
                max_cdata = max(cdata(cdata>0));
                colormap_use = [0 0 0 ; jet(max_cdata- min_cdata)];
                colormap(colormap_use);
                set(gca,'XData',xvalues,'FontSize',6);
                set(gca,'YData',yvalues,'FontSize',yfontsize+1);
                title({strcat(title_string,32,32,'NOT In panCK Exclusive Neighbourhood  (Across Grading - Gleason Score - Pairs)');strcat('All Phenotype Count:',32,num2str(length(yvalues),'%d'))});
                xlabel('Class Pairs');
                ylabel(ylabel_string);
                set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
                print(fig, '-djpeg',strrep(output_plot_file_name_phenotype_name,'_heatmap.jpg','_not_from_panCK_Exclusive_grading_heatmap.jpg'), '-r400');
                close all;


                close all;
                fig = figure(1);
                table_temp_grouped =sortrows(table_phenotype_name_count_not_panck(:,[1,8:17]),"Count_HE_G3_HE_G4",'descend'); % Count_HE_G3_HE_G4
                table_temp_grouped.Sum = sum(table_temp_grouped{:,2:end},2);
                row_index_non_zero = (table_temp_grouped.Sum>0);
                table_temp_grouped = table_temp_grouped(row_index_non_zero,:);
                table_temp_grouped = sortrows(table_temp_grouped,"Sum",'descend');

                yvalues = table2array(table_temp_grouped(:,1));
                yvalues = strrep(yvalues,'_Mean_of_Neighbour_Density','');
                yvalues = strrep(yvalues,'_Mean_of_Mean_Neighbour_Distance_','');
                yvalues = strrep(yvalues,'_Mean_of_Nearest_Neighbour_Distance_','');
                yvalues = strrep(yvalues,'_',' ');
                table_temp_grouped = table_temp_grouped(:,2:end-1); %remove first and last column
                cdata =  table2array(table_temp_grouped);
                xvalues = table_header_phenotype_name(8:17);
                xvalues =  clean_class_pair_names(xvalues);

                h=heatmap(xvalues,yvalues,cdata);
                %                 colormap(jet);
                min_cdata = min(cdata(cdata>0));
                max_cdata = max(cdata(cdata>0));
                colormap_use = [0 0 0 ; jet(max_cdata- min_cdata)];
                colormap(colormap_use);
                set(gca,'XData',xvalues,'FontSize',6);
                set(gca,'YData',yvalues,'FontSize',yfontsize+1);
                title({strcat(title_string,32,32,'NOT In panCK Exclusive Neighbourhood  (Across HE Prediction Pairs)');strcat('All Phenotype Count:',32,num2str(length(yvalues),'%d'))});
                xlabel('Class Pairs');
                ylabel(ylabel_string);
                set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
                print(fig, '-djpeg',strrep(output_plot_file_name_phenotype_name,'_heatmap.jpg','_not_from_panCK_Exclusive_prediction_heatmap.jpg'), '-r400');
                close all;




                close all;
                fig = figure(1);
                table_temp_grouped =table_phenotype_name_count_not_panck(:,[1,18:19]);
                table_temp_grouped.Sum = sum(table_temp_grouped{:,2:end},2);
                row_index_non_zero = (table_temp_grouped.Sum>0);
                table_temp_grouped = table_temp_grouped(row_index_non_zero,:);
                table_temp_grouped = sortrows(table_temp_grouped,"Sum",'descend');

                yvalues = table2array(table_temp_grouped(:,1));
                yvalues = strrep(yvalues,'_Mean_of_Neighbour_Density','');
                yvalues = strrep(yvalues,'_Mean_of_Mean_Neighbour_Distance_','');
                yvalues = strrep(yvalues,'_Mean_of_Nearest_Neighbour_Distance_','');
                yvalues = strrep(yvalues,'_',' ');
                table_temp_grouped = table_temp_grouped(:,2:end-1); %remove first and last column
                cdata =  table2array(table_temp_grouped);
                xvalues = table_header_phenotype_name(18:19);
                xvalues =  clean_class_pair_names(xvalues);

                h=heatmap(xvalues,yvalues,cdata);
                %                 colormap(jet);
                min_cdata = min(cdata(cdata>0));
                max_cdata = max(cdata(cdata>0));
                colormap_use = [0 0 0 ; jet(max_cdata- min_cdata)];
                colormap(colormap_use);
                set(gca,'XData',xvalues,'FontSize',6);
                set(gca,'YData',yvalues,'FontSize',yfontsize+1);
                title({strcat(title_string,32,32,'NOT In panCK Exclusive Neighbourhood  (Across Metastasis/Local Recurrence Pairs)');strcat('All Phenotype Count:',32,num2str(length(yvalues),'%d'))});
                xlabel('Class Pairs');
                ylabel(ylabel_string);
                set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
                print(fig, '-djpeg',strrep(output_plot_file_name_phenotype_name,'_heatmap.jpg','_not_from_panCK_Exclusive_metastasis_recurrence_heatmap.jpg'), '-r400');
                close all;
        end
        clear table_phenotype_name_count
    end


    table_detection_method_count = cell2table(cell(0,length(table_header_detection_name)), 'VariableNames', table_header_detection_name);
    detection_method_name_list = detection_method_name_list(contains(detection_method_name_list,'WSI'));
    clear temp_table row_table_3
    for detection_name_index = 1:length(detection_method_name_list)
        row_table_3{1} =  detection_method_name_list(detection_name_index);
        row_index_p = (string(consolidated_statistics_table.Detection_Name) == string(detection_method_name_list(detection_name_index)));
        consolidated_statistics_table_t = consolidated_statistics_table(row_index_p,:);

        for pair_index = 1:length(pair_list)
            row_table_3{pair_index+1} =  0;
            %             if(or(or(contains(string(detection_method_name_list(detection_name_index)),'Rosin'),...
            %                     contains(string(detection_method_name_list(detection_name_index)),'Moderate')),...
            %                     contains(string(detection_method_name_list(detection_name_index)),'Strong')))
            %                 row_table_3{pair_index+1} =  0;
            %             else
            %                 row_table_3{pair_index+1} =  -10;
            %             end

            row_index = (string(consolidated_statistics_table_t.Pair) == string(pair_list(pair_index)));
            if(sum(row_index(:)== 1))
                temp_table_t = consolidated_statistics_table_t(row_index,:);
                row_table_3{pair_index+1} =  height(temp_table_t);
            end
        end
        row_table_3{length(pair_list)+2} = height(consolidated_statistics_table_t);
        temp_table = cell2table(row_table_3,'VariableNames',table_header_detection_name);
        table_detection_method_count = [table_detection_method_count;temp_table];
        clear temp_table row_table_3
    end

    table_detection_method_count =sortrows(table_detection_method_count,"Count_All",'descend');
    writetable(table_detection_method_count,strcat(in_path,'All_significant_pairwise_detection_method_WSI_data.csv'));
    output_plot_file_name_detection_method =strcat(in_path,'All_significant_pairwise_detection_method_WSI_heatmap.jpg');

    close all;
    fig =figure(1);
    cdata =  table2array(table_detection_method_count(:,2:end-1));
    xvalues = table_header_detection_name(2:end-1);
    xvalues =  clean_class_pair_names(xvalues);

    yvalues = table2array(table_detection_method_count(:,1));
    yvalues = strrep(yvalues,'_',' ');

    h = heatmap(xvalues,yvalues,cdata ,'MissingDataColor',[1.00,1.00,1.00]);
    min_cdata = min(cdata(cdata>0));
    max_cdata = max(cdata(cdata>0));
    colormap_use = [0 0 0 ; jet(max_cdata- min_cdata)];
    colormap(colormap_use);
    set(gca,'XData',xvalues,'FontSize',12);
    set(gca,'YData',yvalues,'FontSize',10);
    h.Title = {'Detection Methods WSI only'; strcat('All Detection Method Count:',32,num2str(length(yvalues),'%d'))};
    h.XLabel = 'Class Pairs';
    h.YLabel = 'Detection Methods';
    set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
    print(fig, '-djpeg',output_plot_file_name_detection_method, '-r400');
    close all;

    fig =figure(1);


    table_temp_grouped =sortrows(table_detection_method_count(:,1:7),"Count_7(3+4)_7(4+3)",'descend'); % Count_7(3+4)_7(4+3)
    table_temp_grouped.Sum = sum(table_temp_grouped{:,2:end},2);
    row_index_non_zero = (table_temp_grouped.Sum>0);
    table_temp_grouped = table_temp_grouped(row_index_non_zero,:);
    table_temp_grouped = sortrows(table_temp_grouped,"Sum",'descend');
    yvalues = table2array(table_temp_grouped(:,1));
    yvalues = strrep(yvalues,'_',' ');
    table_temp_grouped = table_temp_grouped(:,2:end-1); %remove first and last column
    cdata =  table2array(table_temp_grouped);
    xvalues = table_header_detection_name(2:7);
    xvalues =  clean_class_pair_names(xvalues);
    h = heatmap(xvalues,yvalues,cdata ,'MissingDataColor',[1.00,1.00,1.00]);
    min_cdata = min(cdata(cdata>0));
    max_cdata = max(cdata(cdata>0));
    colormap_use = [0 0 0 ; jet(max_cdata- min_cdata)];
    colormap(colormap_use);
    set(gca,'XData',xvalues,'FontSize',12);
    set(gca,'YData',yvalues,'FontSize',10);
    h.Title = {'Detection Methods WSI only  (Across Grading - Gleason Score - Pairs)'; strcat('All Detection Method Count:',32,num2str(length(yvalues),'%d'))};
    h.XLabel = 'Class Pairs';
    h.YLabel = 'Detection Methods';
    set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
    print(fig, '-djpeg',strrep(output_plot_file_name_detection_method,'_heatmap.jpg','_grading_heatmap.jpg'), '-r400');
    close all;

    fig =figure(1);
    table_temp_grouped =sortrows(table_detection_method_count(:,[1,8:17]),"Count_HE_G3_HE_G4",'descend'); % Count_HE_G3_HE_G4
    table_temp_grouped.Sum = sum(table_temp_grouped{:,2:end},2);
    row_index_non_zero = (table_temp_grouped.Sum>0);
    table_temp_grouped = table_temp_grouped(row_index_non_zero,:);
    table_temp_grouped = sortrows(table_temp_grouped,"Sum",'descend');
    yvalues = table2array(table_temp_grouped(:,1));
    yvalues = strrep(yvalues,'_',' ');
    table_temp_grouped = table_temp_grouped(:,2:end-1); %remove first and last column

    cdata =  table2array(table_temp_grouped);
    xvalues = table_header_detection_name(8:17);
    xvalues =  clean_class_pair_names(xvalues);

    h = heatmap(xvalues,yvalues,cdata ,'MissingDataColor',[1.00,1.00,1.00]);
    min_cdata = min(cdata(cdata>0));
    max_cdata = max(cdata(cdata>0));
    colormap_use = [0 0 0 ; jet(max_cdata- min_cdata)];
    colormap(colormap_use);
    set(gca,'XData',xvalues,'FontSize',12);
    set(gca,'YData',yvalues,'FontSize',10);
    h.Title = {'Detection Methods WSI only  (Across HE Prediction Pairs)'; strcat('All Detection Method Count:',32,num2str(length(yvalues),'%d'))};
    h.XLabel = 'Class Pairs';
    h.YLabel = 'Detection Methods';
    set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
    print(fig, '-djpeg',strrep(output_plot_file_name_detection_method,'_heatmap.jpg','_prediction_heatmap.jpg'), '-r400');
    close all;



    close all;

    fig =figure(1);
    table_temp_grouped =table_detection_method_count(:,[1,18:19]);
    table_temp_grouped.Sum = sum(table_temp_grouped{:,2:end},2);
    row_index_non_zero = (table_temp_grouped.Sum>0);
    table_temp_grouped = table_temp_grouped(row_index_non_zero,:);
    table_temp_grouped = sortrows(table_temp_grouped,"Sum",'descend');
    yvalues = table2array(table_temp_grouped(:,1));
    yvalues = strrep(yvalues,'_',' ');
    table_temp_grouped = table_temp_grouped(:,2:end-1); %remove first and last column

    cdata =  table2array(table_temp_grouped);
    xvalues = table_header_detection_name(18:19);
    xvalues =  clean_class_pair_names(xvalues);

    h = heatmap(xvalues,yvalues,cdata ,'MissingDataColor',[1.00,1.00,1.00]);
    min_cdata = min(cdata(cdata>0));
    max_cdata = max(cdata(cdata>0));
    colormap_use = [0 0 0 ; jet(max_cdata- min_cdata)];
    colormap(colormap_use);
    set(gca,'XData',xvalues,'FontSize',12);
    set(gca,'YData',yvalues,'FontSize',10);
    h.Title = {'Detection Methods WSI only  (Across Metastasis/Local Recurrence Pairs)'; strcat('All Detection Method Count:',32,num2str(length(yvalues),'%d'))};
    h.XLabel = 'Class Pairs';
    h.YLabel = 'Detection Methods';
    set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
    print(fig, '-djpeg',strrep(output_plot_file_name_detection_method,'_heatmap.jpg','_metastasis_recurrence_heatmap.jpg'), '-r400');
    close all;

    %Binary heatmap for all pairs and phenotypes

    phenotype_type_list = unique([consolidated_statistics_table.Type]);
    detection_method_name_list = unique([consolidated_statistics_table.Detection_Name]);
    pair_list = unique([consolidated_statistics_table.Pair]);


    clear row_table_3 row_table_1 row_table_2
%     for detection_name_index =  [14,8,20,1:7,9:13,15:19,21:length(detection_method_name_list)] %1:length(detection_method_name_list)
     for detection_name_index =  [7:18,1:6,19:length(detection_method_name_list)] %Rosin and Moments first
%     for detection_name_index =  1:length(detection_method_name_list)
        row_index_p = (string(consolidated_statistics_table.Detection_Name) == string(detection_method_name_list(detection_name_index)));
        consolidated_statistics_table_t1 = consolidated_statistics_table(row_index_p,:);
        file_full_name  = consolidated_statistics_table_t1.CSV(1,1);
        method_name_file = cell2mat(extractBefore(extractAfter(file_full_name,'figure_plots\\'),'\'));
        for type_index = 1:length(phenotype_type_list)

            row_index_t = (string(consolidated_statistics_table_t1.Type) == string(phenotype_type_list(type_index)));
            consolidated_statistics_table_t = consolidated_statistics_table_t1(row_index_t,:);

            phenotype_list_t = unique([consolidated_statistics_table_t.Phenotype_Name]);
            table_phenotype_name_count = cell2table(cell(0,length(table_header_phenotype_name)), 'VariableNames', table_header_phenotype_name);
            table_phenotype_name_p = cell2table(cell(0,length(table_header_phenotype_name_p)), 'VariableNames', table_header_phenotype_name_p);

            clear temp_table row_table_1 row_table_1_p
            for phenotype_index = 1:length(phenotype_list_t)
                row_table_1{1} =  phenotype_list_t(phenotype_index);
                row_table_1_p{1} =  phenotype_list_t(phenotype_index);
                row_index_t1 = (string(consolidated_statistics_table_t.Phenotype_Name) == string(phenotype_list_t(phenotype_index)));
                consolidated_statistics_table_t2 = consolidated_statistics_table_t(row_index_t1,:);
                for pair_index = 1:length(pair_list)
                    row_table_1{pair_index+1} =  0;
                    row_table_1_p{pair_index+1} =  NaN;
                    row_index = (string(consolidated_statistics_table_t2.Pair) == string(pair_list(pair_index)));
                    if(sum(row_index(:)== 1))
                        temp_table_t = consolidated_statistics_table_t2(row_index,:);
                        row_table_1{pair_index+1} =  height(temp_table_t);
                        row_table_1_p{pair_index+1} =  [temp_table_t.P_value];
                    end
                end
                row_table_1{length(pair_list)+2} = height(consolidated_statistics_table_t2);
                row_table_1_p{length(pair_list)+2} = height(consolidated_statistics_table_t2);
                temp_table = cell2table(row_table_1,'VariableNames',table_header_phenotype_name);
                temp_table_p = cell2table(row_table_1_p,'VariableNames',table_header_phenotype_name_p);
                table_phenotype_name_count = [table_phenotype_name_count;temp_table];
                table_phenotype_name_p = [table_phenotype_name_p;temp_table_p];
                clear temp_table row_table_1 row_table_1_p temp_table_p
            end

            table_phenotype_name_count =sortrows(table_phenotype_name_count,"Count_All",'descend');
            table_phenotype_name_p =sortrows(table_phenotype_name_p,"Count_All",'descend');

            close all;
            fig =figure(1);

            cdata =  table2array(table_phenotype_name_count(:,2:end-1));
            xvalues = table_header_phenotype_name(2:end-1);
            xvalues =  clean_class_pair_names(xvalues);
            yvalues = table2array(table_phenotype_name_count(:,1));


            switch string(phenotype_type_list(type_index))
                case "Cell Density (#cells/mm^2)"
                    output_plot_file_name_phenotype_name =strcat(in_path,strcat(method_name_file,'_significant_pairwise_phenotype_name_density_heatmap.jpg'));
                    yvalues = strrep(yvalues,'_density','');
                    title_string = 'Phenotypes: Cell Density (#cells/mm^2)';
                    ylabel_string = 'Cell Density (#cells/mm^2)';
                    yfontsize=8;
                case "Mean of Neighbour Density (#cells/mm^2)"
                    output_plot_file_name_phenotype_name =strcat(in_path,strcat(method_name_file,'_significant_pairwise_phenotype_name_spatial_mean_of_neighbour_density_mm_heatmap.jpg'));
                    yvalues = strrep(yvalues,'_Mean_of_Neighbour_Density','');
                    title_string = 'Phenotypes: Mean of Neighbour Density (#cells/mm^2)';
                    ylabel_string = 'Mean of Neighbour Density (#cells/mm^2)';
                    yfontsize=6;
                case "Mean of Mean Neighbour Distance (Micron)"
                    output_plot_file_name_phenotype_name =strcat(in_path,strcat(method_name_file,'_significant_pairwise_phenotype_name_spatial_mean_of_mean_heatmap.jpg'));
                    yvalues = strrep(yvalues,'_Mean_of_Mean_Neighbour_Distance_','');
                    title_string = 'Phenotypes: Mean of Mean Neighbour Distance (Micron)';
                    ylabel_string = 'Mean of Mean Neighbour Distance (Micron)';
                    yfontsize=6;
                case "Mean of Nearest Neighbour Distance (Micron)"
                    output_plot_file_name_phenotype_name =strcat(in_path,strcat(method_name_file,'_significant_pairwise_phenotype_name_spatial_mean_of_min_heatmap.jpg'));
                    yvalues = strrep(yvalues,'_Mean_of_Nearest_Neighbour_Distance_','');
                    title_string = 'Phenotypes: Mean of Nearest Neighbour Distance (Micron)';
                    ylabel_string = 'Mean of Nearest Neighbour Distance (Micron)';
                    yfontsize=6;

            end
            writetable(table_phenotype_name_count,strrep(output_plot_file_name_phenotype_name,'_heatmap.jpg','_data.csv'));
            yvalues = strrep(yvalues,'_',' ');
            if(max(cdata(cdata>0))>0)
                h=heatmap(xvalues,yvalues,cdata,'CellLabelColor','none');
                colormap([1 1 1; 1 0 0]); %colormap([0 0 0; 1 1 1]);
                set(gca,'XData',xvalues,'FontSize',6);
                set(gca,'YData',yvalues,'FontSize',yfontsize+4);
                axs = struct(gca);

                cb = axs.Colorbar;
                cb.Ticks = [0.25,0.75];
                cb.TickLabels = {'ns','p<0.05'}; cb.FontSize = 10;

                title({title_string;strcat(char(detection_method_name_list(detection_name_index)),',',32,'Count:',32,num2str(length(yvalues),'%d'))});
                xlabel('Class Pairs');
                ylabel(ylabel_string);
                set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.

                print(fig, '-djpeg',output_plot_file_name_phenotype_name, '-r400');
            end


            %prediction


            close all;
            fig =figure(1);
            table_temp_grouped =sortrows(table_phenotype_name_count(:,[1,8:17]),"Count_HE_G3_HE_G4",'descend'); % Count_HE_G3_HE_G4
            table_temp_grouped.Sum = sum(table_temp_grouped{:,2:end},2);
            row_index_non_zero = (table_temp_grouped.Sum>0);
            table_temp_grouped = table_temp_grouped(row_index_non_zero,:);
            table_temp_grouped = sortrows(table_temp_grouped,"Sum",'descend');

            yvalues = table2array(table_temp_grouped(:,1));
            table_temp_grouped = table_temp_grouped(:,2:end-1); %remove first and last column


            switch string(phenotype_type_list(type_index))
                case "Cell Density (#cells/mm^2)"
                    yvalues = strrep(yvalues,'_density','');
                case "Mean of Neighbour Density (#cells/mm^2)"
                    yvalues = strrep(yvalues,'_Mean_of_Neighbour_Density','');
                case "Mean of Mean Neighbour Distance (Micron)"
                    yvalues = strrep(yvalues,'_Mean_of_Mean_Neighbour_Distance_','');
                case "Mean of Nearest Neighbour Distance (Micron)"
                    yvalues = strrep(yvalues,'_Mean_of_Nearest_Neighbour_Distance_','');

            end
            yvalues = strrep(yvalues,'_',' ');
            cdata =  table2array(table_temp_grouped);
            xvalues = table_header_phenotype_name(8:17);
            xvalues =  clean_class_pair_names(xvalues);


            if(max(cdata(cdata>0))>0)
                h=heatmap(xvalues,yvalues,cdata,'CellLabelColor','none');
                colormap([1 1 1; 1 0 0]); %colormap([0 0 0; 1 1 1]);
                set(gca,'XData',xvalues,'FontSize',6);
                set(gca,'YData',yvalues,'FontSize',yfontsize+4);
                axs = struct(gca);
                cb = axs.Colorbar;
                cb.Ticks = [0.25,0.75];
                cb.TickLabels = {'ns','p<0.05'}; cb.FontSize = 10;
                title({strcat(title_string,32,'(Across HE Prediction Pairs)');strcat(char(detection_method_name_list(detection_name_index)),',',32,'Count:',32,num2str(length(yvalues),'%d'))});
                xlabel('Class Pairs');
                ylabel(ylabel_string);
                set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
                print(fig, '-djpeg',strrep(output_plot_file_name_phenotype_name,'_heatmap.jpg','_prediction_heatmap.jpg'), '-r400');
            end


            %grading


            close all;
            fig =figure(1);
            table_temp_grouped =sortrows(table_phenotype_name_count(:,1:7),"Count_7(3+4)_7(4+3)",'descend'); % Count_7(3+4)_7(4+3)
            table_temp_grouped.Sum = sum(table_temp_grouped{:,2:end},2);
            row_index_non_zero = (table_temp_grouped.Sum>0);
            table_temp_grouped = table_temp_grouped(row_index_non_zero,:);
            table_temp_grouped = sortrows(table_temp_grouped,"Sum",'descend');

            yvalues = table2array(table_temp_grouped(:,1));
            table_temp_grouped = table_temp_grouped(:,2:end-1); %remove first and last column

            switch string(phenotype_type_list(type_index))
                case "Cell Density (#cells/mm^2)"
                    yvalues = strrep(yvalues,'_density','');
                case "Mean of Neighbour Density (#cells/mm^2)"
                    yvalues = strrep(yvalues,'_Mean_of_Neighbour_Density','');
                case "Mean of Mean Neighbour Distance (Micron)"
                    yvalues = strrep(yvalues,'_Mean_of_Mean_Neighbour_Distance_','');
                case "Mean of Nearest Neighbour Distance (Micron)"
                    yvalues = strrep(yvalues,'_Mean_of_Nearest_Neighbour_Distance_','');

            end
            yvalues = strrep(yvalues,'_',' ');
            cdata =  table2array(table_temp_grouped);
            xvalues = table_header_phenotype_name(2:7);
            xvalues =  clean_class_pair_names(xvalues);

            if(max(cdata(cdata>0))>0)
                h=heatmap(xvalues,yvalues,cdata,'CellLabelColor','none');
                colormap([1 1 1; 1 0 0]); %colormap([0 0 0; 1 1 1]);
                set(gca,'XData',xvalues,'FontSize',6);
                set(gca,'YData',yvalues,'FontSize',yfontsize+4);
                axs = struct(gca);
                cb = axs.Colorbar;
                cb.Ticks = [0.25,0.75];
                cb.TickLabels = {'ns','p<0.05'}; cb.FontSize = 10;
                title({strcat(title_string,32,'(Across Grading - Gleason Score - Pairs)');strcat(char(detection_method_name_list(detection_name_index)),',',32,'Count:',32,num2str(length(yvalues),'%d'))});
                xlabel('Class Pairs');
                ylabel(ylabel_string);
                set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
                print(fig, '-djpeg',strrep(output_plot_file_name_phenotype_name,'_heatmap.jpg','_grading_heatmap.jpg'), '-r400');
            end



            %Metastasis Local Recurrence


            close all;
            fig =figure(1);
            table_temp_grouped =table_phenotype_name_count(:,[1,18:19]);
            table_temp_grouped.Sum = sum(table_temp_grouped{:,2:end},2);
            row_index_non_zero = (table_temp_grouped.Sum>0);
            table_temp_grouped = table_temp_grouped(row_index_non_zero,:);
            table_temp_grouped = sortrows(table_temp_grouped,"Sum",'descend');

            yvalues = table2array(table_temp_grouped(:,1));
            table_temp_grouped = table_temp_grouped(:,2:end-1); %remove first and last column


            switch string(phenotype_type_list(type_index))
                case "Cell Density (#cells/mm^2)"
                    yvalues = strrep(yvalues,'_density','');
                case "Mean of Neighbour Density (#cells/mm^2)"
                    yvalues = strrep(yvalues,'_Mean_of_Neighbour_Density','');
                case "Mean of Mean Neighbour Distance (Micron)"
                    yvalues = strrep(yvalues,'_Mean_of_Mean_Neighbour_Distance_','');
                case "Mean of Nearest Neighbour Distance (Micron)"
                    yvalues = strrep(yvalues,'_Mean_of_Nearest_Neighbour_Distance_','');

            end
            yvalues = strrep(yvalues,'_',' ');
            cdata =  table2array(table_temp_grouped);
            xvalues = table_header_phenotype_name(18:19);
            xvalues =  clean_class_pair_names(xvalues);


            if(max(cdata(cdata>0))>0)
                h=heatmap(xvalues,yvalues,cdata,'CellLabelColor','none');
                colormap([1 1 1; 1 0 0]); %colormap([0 0 0; 1 1 1]);
                set(gca,'XData',xvalues,'FontSize',6);
                set(gca,'YData',yvalues,'FontSize',yfontsize+4);
                axs = struct(gca);
                cb = axs.Colorbar;
                cb.Ticks = [0.25,0.75];
                cb.TickLabels = {'ns','p<0.05'}; cb.FontSize = 10;
                title({strcat(title_string,32,'(Across Metastasis/Local Recurrence Pairs)');strcat(char(detection_method_name_list(detection_name_index)),',',32,'Count:',32,num2str(length(yvalues),'%d'))});
                xlabel('Class Pairs');
                ylabel(ylabel_string);
                set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
                print(fig, '-djpeg',strrep(output_plot_file_name_phenotype_name,'_heatmap.jpg','_metastasis_recurrence_heatmap.jpg'), '-r400');
            end

            %%%%%%%%

            % % p-value heatmaps

            close all;
            fig =figure(1);

            cdata =  table2array(table_phenotype_name_p(:,2:end-1));

            xvalues = table_header_phenotype_name_p(2:end-1);
            xvalues =  clean_class_pair_names(xvalues);
            yvalues = table2array(table_phenotype_name_p(:,1));


            switch string(phenotype_type_list(type_index))
                case "Cell Density (#cells/mm^2)"
                    output_plot_file_name_phenotype_name =strcat(in_path,strcat(method_name_file,'_significant_pairwise_phenotype_name_density_heatmap.jpg'));
                    yvalues = strrep(yvalues,'_density','');
                    title_string = 'Phenotypes: Cell Density (#cells/mm^2)';
                    ylabel_string = 'Cell Density (#cells/mm^2)';
                    yfontsize=8;
                case "Mean of Neighbour Density (#cells/mm^2)"
                    output_plot_file_name_phenotype_name =strcat(in_path,strcat(method_name_file,'_significant_pairwise_phenotype_name_spatial_mean_of_neighbour_density_mm_heatmap.jpg'));
                    yvalues = strrep(yvalues,'_Mean_of_Neighbour_Density','');
                    title_string = 'Phenotypes: Mean of Neighbour Density (#cells/mm^2)';
                    ylabel_string = 'Mean of Neighbour Density (#cells/mm^2)';
                    yfontsize=6;
                case "Mean of Mean Neighbour Distance (Micron)"
                    output_plot_file_name_phenotype_name =strcat(in_path,strcat(method_name_file,'_significant_pairwise_phenotype_name_spatial_mean_of_mean_heatmap.jpg'));
                    yvalues = strrep(yvalues,'_Mean_of_Mean_Neighbour_Distance_','');
                    title_string = 'Phenotypes: Mean of Mean Neighbour Distance (Micron)';
                    ylabel_string = 'Mean of Mean Neighbour Distance (Micron)';
                    yfontsize=6;
                case "Mean of Nearest Neighbour Distance (Micron)"
                    output_plot_file_name_phenotype_name =strcat(in_path,strcat(method_name_file,'_significant_pairwise_phenotype_name_spatial_mean_of_min_heatmap.jpg'));
                    yvalues = strrep(yvalues,'_Mean_of_Nearest_Neighbour_Distance_','');
                    title_string = 'Phenotypes: Mean of Nearest Neighbour Distance (Micron)';
                    ylabel_string = 'Mean of Nearest Neighbour Distance (Micron)';
                    yfontsize=6;

            end
            writetable(table_phenotype_name_p,strrep(output_plot_file_name_phenotype_name,'_heatmap.jpg','_pvalue_data.csv'));
            yvalues = strrep(yvalues,'_',' ');
            if(max(cdata(cdata>0))>0)

                [cdata_grouped,colorbar_ticks,colorbar_tick_labels, colorbar_map] = categorise_pvalues (cdata);
                h=heatmap(xvalues,yvalues,cdata_grouped,'CellLabelColor','none');
                colormap(colorbar_map);
                set(gca,'XData',xvalues,'FontSize',6);
                set(gca,'YData',yvalues,'FontSize',yfontsize+4);
                axs = struct(gca);
                cb = axs.Colorbar;
                cb.Ticks = colorbar_ticks;
                cb.TickLabels = colorbar_tick_labels;
                cb.FontSize = 10;

                title({strcat('P-value:',32,title_string);strcat(char(detection_method_name_list(detection_name_index)),',',32,'Count:',32,num2str(length(yvalues),'%d'))});
                xlabel('Class Pairs');
                ylabel(ylabel_string);
                set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.

                print(fig, '-djpeg',strrep(output_plot_file_name_phenotype_name,'_heatmap.jpg','_pvalue_heatmap.jpg'), '-r400');
            end


            %prediction


            close all;
            fig =figure(1);
            table_temp_grouped =sortrows(table_phenotype_name_p(:,[1,8:17,end]),"Pvalue_HE_G3_HE_G4",'descend'); % Count_HE_G3_HE_G4
            table_temp_grouped = clean_pvalue_table(table_temp_grouped);
            row_index_non_zero = (table_temp_grouped.Count_All>0);
            table_temp_grouped = table_temp_grouped(row_index_non_zero,:);
            table_temp_grouped = sortrows(table_temp_grouped,"Count_All",'descend');

            %
            %             table_temp_grouped.Sum = sum(table_temp_grouped{:,2:end},2);
            %             row_index_non_zero = ~(isnan(table_temp_grouped.Sum));
            %             table_temp_grouped = table_temp_grouped(row_index_non_zero,:);
            %             table_temp_grouped = sortrows(table_temp_grouped,"Count_All",'descend');

            yvalues = table2array(table_temp_grouped(:,1));
            table_temp_grouped = table_temp_grouped(:,2:end-1); %remove first and last column


            switch string(phenotype_type_list(type_index))
                case "Cell Density (#cells/mm^2)"
                    yvalues = strrep(yvalues,'_density','');
                case "Mean of Neighbour Density (#cells/mm^2)"
                    yvalues = strrep(yvalues,'_Mean_of_Neighbour_Density','');
                case "Mean of Mean Neighbour Distance (Micron)"
                    yvalues = strrep(yvalues,'_Mean_of_Mean_Neighbour_Distance_','');
                case "Mean of Nearest Neighbour Distance (Micron)"
                    yvalues = strrep(yvalues,'_Mean_of_Nearest_Neighbour_Distance_','');

            end
            yvalues = strrep(yvalues,'_',' ');
            cdata =  table2array(table_temp_grouped);
            xvalues = table_header_phenotype_name_p(8:17);
            xvalues =  clean_class_pair_names(xvalues);


            if(max(cdata(cdata>0))>0)
                [cdata_grouped,colorbar_ticks,colorbar_tick_labels, colorbar_map] = categorise_pvalues (cdata);
                h=heatmap(xvalues,yvalues,cdata_grouped,'CellLabelColor','none');
                colormap(colorbar_map);
                set(gca,'XData',xvalues,'FontSize',6);
                set(gca,'YData',yvalues,'FontSize',yfontsize+4);
                axs = struct(gca);
                cb = axs.Colorbar;
                cb.Ticks = colorbar_ticks;
                cb.TickLabels = colorbar_tick_labels;
                cb.FontSize = 10;


                title({strcat('P-value:',32,title_string,32,'(Across HE Prediction Pairs)');strcat(char(detection_method_name_list(detection_name_index)),',',32,'Count:',32,num2str(length(yvalues),'%d'))});
                xlabel('Class Pairs');
                ylabel(ylabel_string);
                set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
                print(fig, '-djpeg',strrep(output_plot_file_name_phenotype_name,'_heatmap.jpg','_prediction_pvalue_heatmap.jpg'), '-r400');
            end


            %grading


            close all;
            fig =figure(1);
            table_temp_grouped =sortrows(table_phenotype_name_p(:,[1:7,end]),"Pvalue_7(3+4)_7(4+3)",'descend'); % Count_7(3+4)_7(4+3)
            table_temp_grouped = clean_pvalue_table(table_temp_grouped);
            row_index_non_zero = (table_temp_grouped.Count_All>0);
            table_temp_grouped = table_temp_grouped(row_index_non_zero,:);
            table_temp_grouped = sortrows(table_temp_grouped,"Count_All",'descend');

            yvalues = table2array(table_temp_grouped(:,1));
            table_temp_grouped = table_temp_grouped(:,2:end-1); %remove first and last column

            switch string(phenotype_type_list(type_index))
                case "Cell Density (#cells/mm^2)"
                    yvalues = strrep(yvalues,'_density','');
                case "Mean of Neighbour Density (#cells/mm^2)"
                    yvalues = strrep(yvalues,'_Mean_of_Neighbour_Density','');
                case "Mean of Mean Neighbour Distance (Micron)"
                    yvalues = strrep(yvalues,'_Mean_of_Mean_Neighbour_Distance_','');
                case "Mean of Nearest Neighbour Distance (Micron)"
                    yvalues = strrep(yvalues,'_Mean_of_Nearest_Neighbour_Distance_','');

            end
            yvalues = strrep(yvalues,'_',' ');
            cdata =  table2array(table_temp_grouped);
            xvalues = table_header_phenotype_name_p(2:7);
            xvalues =  clean_class_pair_names(xvalues);

            if(max(cdata(cdata>0))>0)
                [cdata_grouped,colorbar_ticks,colorbar_tick_labels, colorbar_map] = categorise_pvalues (cdata);
                h=heatmap(xvalues,yvalues,cdata_grouped,'CellLabelColor','none');
                colormap(colorbar_map);
                set(gca,'XData',xvalues,'FontSize',6);
                set(gca,'YData',yvalues,'FontSize',yfontsize+4);
                axs = struct(gca);
                cb = axs.Colorbar;
                cb.Ticks = colorbar_ticks;
                cb.TickLabels = colorbar_tick_labels;
                cb.FontSize = 10;

                title({strcat('P-value:',32,title_string,32,'(Across Grading - Gleason Score - Pairs)');strcat(char(detection_method_name_list(detection_name_index)),',',32,'Count:',32,num2str(length(yvalues),'%d'))});
                xlabel('Class Pairs');
                ylabel(ylabel_string);
                set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
                print(fig, '-djpeg',strrep(output_plot_file_name_phenotype_name,'_heatmap.jpg','_grading_pvalue_heatmap.jpg'), '-r400');
            end




            %Metastasis Recurrence


            close all;
            fig =figure(1);
            table_temp_grouped =table_phenotype_name_p(:,[1,18:19,end]);
            table_temp_grouped = clean_pvalue_table(table_temp_grouped);
            row_index_non_zero = (table_temp_grouped.Count_All>0);
            table_temp_grouped = table_temp_grouped(row_index_non_zero,:);
            table_temp_grouped = sortrows(table_temp_grouped,"Count_All",'descend');

            %
            %             table_temp_grouped.Sum = sum(table_temp_grouped{:,2:end},2);
            %             row_index_non_zero = ~(isnan(table_temp_grouped.Sum));
            %             table_temp_grouped = table_temp_grouped(row_index_non_zero,:);
            %             table_temp_grouped = sortrows(table_temp_grouped,"Count_All",'descend');

            yvalues = table2array(table_temp_grouped(:,1));
            table_temp_grouped = table_temp_grouped(:,2:end-1); %remove first and last column


            switch string(phenotype_type_list(type_index))
                case "Cell Density (#cells/mm^2)"
                    yvalues = strrep(yvalues,'_density','');
                case "Mean of Neighbour Density (#cells/mm^2)"
                    yvalues = strrep(yvalues,'_Mean_of_Neighbour_Density','');
                case "Mean of Mean Neighbour Distance (Micron)"
                    yvalues = strrep(yvalues,'_Mean_of_Mean_Neighbour_Distance_','');
                case "Mean of Nearest Neighbour Distance (Micron)"
                    yvalues = strrep(yvalues,'_Mean_of_Nearest_Neighbour_Distance_','');

            end
            yvalues = strrep(yvalues,'_',' ');
            cdata =  table2array(table_temp_grouped);
            xvalues = table_header_phenotype_name_p(18:19);
            xvalues =  clean_class_pair_names(xvalues);


            if(max(cdata(cdata>0))>0)
                [cdata_grouped,colorbar_ticks,colorbar_tick_labels, colorbar_map] = categorise_pvalues (cdata);
                h=heatmap(xvalues,yvalues,cdata_grouped,'CellLabelColor','none');
                colormap(colorbar_map);
                set(gca,'XData',xvalues,'FontSize',6);
                set(gca,'YData',yvalues,'FontSize',yfontsize+4);
                axs = struct(gca);
                cb = axs.Colorbar;
                cb.Ticks = colorbar_ticks;
                cb.TickLabels = colorbar_tick_labels;
                cb.FontSize = 10;


                title({strcat('P-value:',32,title_string,32,'(Across Metastasis/Local Recurrence Pairs)');strcat(char(detection_method_name_list(detection_name_index)),',',32,'Count:',32,num2str(length(yvalues),'%d'))});
                xlabel('Class Pairs');
                ylabel(ylabel_string);
                set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
                print(fig, '-djpeg',strrep(output_plot_file_name_phenotype_name,'_heatmap.jpg','_metastasis_recurrence_pvalue_heatmap.jpg'), '-r400');
            end





            %%%%%%%%


            close all;

            table_phenotype_name_count =  cell2table(cell(0,length(table_header_phenotype_name)), 'VariableNames', table_header_phenotype_name);
            table_phenotype_name_p = cell2table(cell(0,length(table_header_phenotype_name_p)), 'VariableNames', table_header_phenotype_name_p);
            switch string(phenotype_type_list(type_index))
                case "Cell Density (#cells/mm^2)"
                    phenotype_list_Exclusive = phenotype_list_t(~contains(phenotype_list_t,'Inclusive'));
                    phenotype_list_Inclusive = phenotype_list_t(contains(phenotype_list_t,'Inclusive'));

                    clear temp_table row_table_1
                    for phenotype_index = 1:length(phenotype_list_Exclusive)
                        row_table_1{1} =  phenotype_list_Exclusive(phenotype_index);
                        row_table_1_p{1} =  phenotype_list_Exclusive(phenotype_index);
                        row_index_p = (string(consolidated_statistics_table_t.Phenotype_Name) == string(phenotype_list_Exclusive(phenotype_index)));
                        consolidated_statistics_table_t2 = consolidated_statistics_table_t(row_index_p,:);
                        for pair_index = 1:length(pair_list)
                            row_table_1{pair_index+1} =  0;
                            row_table_1_p{pair_index+1} =  NaN;
                            row_index = (string(consolidated_statistics_table_t2.Pair) == string(pair_list(pair_index)));
                            if(sum(row_index(:)== 1))
                                temp_table_t = consolidated_statistics_table_t2(row_index,:);
                                row_table_1{pair_index+1} =  height(temp_table_t);
                                row_table_1_p{pair_index+1} =  [temp_table_t.P_value];
                            end
                        end
                        row_table_1{length(pair_list)+2} = height(consolidated_statistics_table_t2);
                        row_table_1_p{length(pair_list)+2} = height(consolidated_statistics_table_t2);
                        temp_table = cell2table(row_table_1,'VariableNames',table_header_phenotype_name);
                        temp_table_p = cell2table(row_table_1_p,'VariableNames',table_header_phenotype_name_p);
                        table_phenotype_name_count = [table_phenotype_name_count;temp_table];
                        table_phenotype_name_p = [table_phenotype_name_p;temp_table_p];
                        clear temp_table row_table_1 row_table_1_p temp_table_p
                    end

                    table_phenotype_name_count_exclusive =sortrows(table_phenotype_name_count,"Count_All",'descend');
                    table_phenotype_name_count_exclusive_p =sortrows(table_phenotype_name_p,"Count_All",'descend');

                    table_phenotype_name_count =  cell2table(cell(0,length(table_header_phenotype_name)), 'VariableNames', table_header_phenotype_name);
                    table_phenotype_name_p = cell2table(cell(0,length(table_header_phenotype_name_p)), 'VariableNames', table_header_phenotype_name_p);
                    clear temp_table row_table_1 row_table_1_p
                    for phenotype_index = 1:length(phenotype_list_Inclusive)
                        row_table_1{1} =  phenotype_list_Inclusive(phenotype_index);
                        row_table_1_p{1} =  phenotype_list_Inclusive(phenotype_index);

                        row_index_p = (string(consolidated_statistics_table_t.Phenotype_Name) == string(phenotype_list_Inclusive(phenotype_index)));
                        consolidated_statistics_table_t2 = consolidated_statistics_table_t(row_index_p,:);
                        for pair_index = 1:length(pair_list)
                            row_table_1{pair_index+1} =  0;
                            row_table_1_p{pair_index+1} =  NaN;
                            row_index = (string(consolidated_statistics_table_t2.Pair) == string(pair_list(pair_index)));
                            if(sum(row_index(:)== 1))
                                temp_table_t = consolidated_statistics_table_t2(row_index,:);
                                row_table_1{pair_index+1} =  height(temp_table_t);
                                row_table_1_p{pair_index+1} =  [temp_table_t.P_value];
                            end
                        end
                        row_table_1{length(pair_list)+2} = height(consolidated_statistics_table_t2);
                        row_table_1_p{length(pair_list)+2} = height(consolidated_statistics_table_t2);
                        temp_table = cell2table(row_table_1,'VariableNames',table_header_phenotype_name);
                        temp_table_p = cell2table(row_table_1_p,'VariableNames',table_header_phenotype_name_p);
                        table_phenotype_name_count = [table_phenotype_name_count;temp_table];
                        table_phenotype_name_p = [table_phenotype_name_p;temp_table_p];
                        clear temp_table row_table_1 row_table_1_p temp_table_p
                    end

                    table_phenotype_name_count_inclusive =sortrows(table_phenotype_name_count,"Count_All",'descend');
                    table_phenotype_name_count_inclusive_p =sortrows(table_phenotype_name_p,"Count_All",'descend');
                    clear  table_phenotype_name_count table_phenotype_name_p;



                    table_phenotype_name_count =  cell2table(cell(0,length(table_header_phenotype_name)), 'VariableNames', table_header_phenotype_name);
                    table_phenotype_name_p = cell2table(cell(0,length(table_header_phenotype_name_p)), 'VariableNames', table_header_phenotype_name_p);
                    clear temp_table row_table_1 row_table_1_p
                    for phenotype_index = 1:length(phenotype_list_ultivue)
                        row_table_1{1} =  phenotype_list_ultivue(phenotype_index);
                        row_table_1_p{1} =  phenotype_list_ultivue(phenotype_index);

                        row_index_p = (string(consolidated_statistics_table_t.Phenotype_Name) == string(phenotype_list_ultivue{phenotype_index}));
                        consolidated_statistics_table_t2 = consolidated_statistics_table_t(row_index_p,:);
                        for pair_index = 1:length(pair_list)
                            row_table_1{pair_index+1} =  0;
                            row_table_1_p{pair_index+1} =  NaN;
                            row_index = (string(consolidated_statistics_table_t2.Pair) == string(pair_list(pair_index)));
                            if(sum(row_index(:)== 1))
                                temp_table_t = consolidated_statistics_table_t2(row_index,:);
                                row_table_1{pair_index+1} =  height(temp_table_t);
                                row_table_1_p{pair_index+1} =  [temp_table_t.P_value];
                            end
                        end
                        row_table_1{length(pair_list)+2} = height(consolidated_statistics_table_t2);
                        row_table_1_p{length(pair_list)+2} = height(consolidated_statistics_table_t2);
                        temp_table = cell2table(row_table_1,'VariableNames',table_header_phenotype_name);
                        temp_table_p = cell2table(row_table_1_p,'VariableNames',table_header_phenotype_name_p);
                        table_phenotype_name_count = [table_phenotype_name_count;temp_table];
                        table_phenotype_name_p = [table_phenotype_name_p;temp_table_p];
                        clear temp_table row_table_1 row_table_1_p temp_table_p
                    end

                    row_index_non_zero = (table_phenotype_name_count.Count_All>0);
                    table_phenotype_name_count= table_phenotype_name_count(row_index_non_zero,:);
                    table_phenotype_name_p= table_phenotype_name_p(row_index_non_zero,:);

                    table_phenotype_name_count_ultivue =sortrows(table_phenotype_name_count,"Count_All",'descend');
                    table_phenotype_name_count_ultivue_p =sortrows(table_phenotype_name_p,"Count_All",'descend');
                    clear  table_phenotype_name_count table_phenotype_name_p;

                    %Inclusive Figures

                    cdata =  table2array(table_phenotype_name_count_inclusive(:,2:end-1));
                    xvalues = table_header_phenotype_name(2:end-1);
                    xvalues =  clean_class_pair_names(xvalues);
                    yvalues = table2array(table_phenotype_name_count_inclusive(:,1));
                    yvalues = strrep(yvalues,'_density','');
                    yvalues = strrep(yvalues,'_',' ');

                    close all;
                    fig = figure(1);
                    if(max(cdata(cdata>0))>0)
                        h=heatmap(xvalues,yvalues,cdata,'CellLabelColor','none');
                        colormap([1 1 1; 1 0 0]); %colormap([0 0 0; 1 1 1]);
                        set(gca,'XData',xvalues,'FontSize',6);
                        set(gca,'YData',yvalues,'FontSize',yfontsize+4);
                        axs = struct(gca);
                        cb = axs.Colorbar;
                        cb.Ticks = [0.25,0.75];
                        cb.TickLabels = {'ns','p<0.05'}; cb.FontSize = 10;
                        title({strcat(title_string,32,32,'Inclusive only');strcat(char(detection_method_name_list(detection_name_index)),',',32,'Count:',32,num2str(length(yvalues),'%d'))});
                        xlabel('Class Pairs');
                        ylabel(ylabel_string);
                        set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.

                        print(fig, '-djpeg',strrep(output_plot_file_name_phenotype_name,'_heatmap.jpg','_Inclusive_heatmap.jpg'), '-r400');
                    end
                    close all;
                    fig = figure(1);

                    table_temp_grouped =sortrows(table_phenotype_name_count_inclusive(:,1:7),"Count_7(3+4)_7(4+3)",'descend'); % Count_7(3+4)_7(4+3)
                    table_temp_grouped.Sum = sum(table_temp_grouped{:,2:end},2);
                    row_index_non_zero = (table_temp_grouped.Sum>0);
                    table_temp_grouped = table_temp_grouped(row_index_non_zero,:);
                    table_temp_grouped = sortrows(table_temp_grouped,"Sum",'descend');

                    yvalues = table2array(table_temp_grouped(:,1));
                    table_temp_grouped = table_temp_grouped(:,2:end-1); %remove first and last column

                    switch string(phenotype_type_list(type_index))
                        case "Cell Density (#cells/mm^2)"
                            yvalues = strrep(yvalues,'_density','');
                        case "Mean of Neighbour Density (#cells/mm^2)"
                            yvalues = strrep(yvalues,'_Mean_of_Neighbour_Density','');
                        case "Mean of Mean Neighbour Distance (Micron)"
                            yvalues = strrep(yvalues,'_Mean_of_Mean_Neighbour_Distance_','');
                        case "Mean of Nearest Neighbour Distance (Micron)"
                            yvalues = strrep(yvalues,'_Mean_of_Nearest_Neighbour_Distance_','');

                    end
                    yvalues = strrep(yvalues,'_',' ');
                    cdata =  table2array(table_temp_grouped);
                    xvalues = table_header_phenotype_name(2:7);
                    xvalues =  clean_class_pair_names(xvalues);

                    if(max(cdata(cdata>0))>0)
                        h=heatmap(xvalues,yvalues,cdata,'CellLabelColor','none');
                        colormap([1 1 1; 1 0 0]); %colormap([0 0 0; 1 1 1]);
                        set(gca,'XData',xvalues,'FontSize',6);
                        set(gca,'YData',yvalues,'FontSize',yfontsize+4);
                        axs = struct(gca);
                        cb = axs.Colorbar;
                        cb.Ticks = [0.25,0.75];
                        cb.TickLabels = {'ns','p<0.05'}; cb.FontSize = 10;
                        title({strcat(title_string,32,32,'Inclusive only (Across Grading - Gleason Score - Pairs)');strcat(char(detection_method_name_list(detection_name_index)),',',32,'Count:',32,num2str(length(yvalues),'%d'))});
                        xlabel('Class Pairs');
                        ylabel(ylabel_string);
                        set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
                        print(fig, '-djpeg',strrep(output_plot_file_name_phenotype_name,'_heatmap.jpg','_Inclusive_grading_heatmap.jpg'), '-r400');
                    end
                    close all;
                    fig = figure(1);
                    table_temp_grouped =sortrows(table_phenotype_name_count_inclusive(:,[1,8:17]),"Count_HE_G3_HE_G4",'descend'); % Count_HE_G3_HE_G4
                    table_temp_grouped.Sum = sum(table_temp_grouped{:,2:end},2);
                    row_index_non_zero = (table_temp_grouped.Sum>0);
                    table_temp_grouped = table_temp_grouped(row_index_non_zero,:);
                    table_temp_grouped = sortrows(table_temp_grouped,"Sum",'descend');

                    yvalues = table2array(table_temp_grouped(:,1));
                    table_temp_grouped = table_temp_grouped(:,2:end-1); %remove first and last column
                    switch string(phenotype_type_list(type_index))
                        case "Cell Density (#cells/mm^2)"
                            yvalues = strrep(yvalues,'_density','');
                        case "Mean of Neighbour Density (#cells/mm^2)"
                            yvalues = strrep(yvalues,'_Mean_of_Neighbour_Density','');
                        case "Mean of Mean Neighbour Distance (Micron)"
                            yvalues = strrep(yvalues,'_Mean_of_Mean_Neighbour_Distance_','');
                        case "Mean of Nearest Neighbour Distance (Micron)"
                            yvalues = strrep(yvalues,'_Mean_of_Nearest_Neighbour_Distance_','');

                    end
                    yvalues = strrep(yvalues,'_',' ');
                    cdata =  table2array(table_temp_grouped);
                    xvalues = table_header_phenotype_name(8:17);
                    xvalues =  clean_class_pair_names(xvalues);

                    if(max(cdata(cdata>0))>0)
                        h=heatmap(xvalues,yvalues,cdata,'CellLabelColor','none');
                        colormap([1 1 1; 1 0 0]); %colormap([0 0 0; 1 1 1]);
                        set(gca,'XData',xvalues,'FontSize',6);
                        set(gca,'YData',yvalues,'FontSize',yfontsize+4);
                        axs = struct(gca);
                        cb = axs.Colorbar;
                        cb.Ticks = [0.25,0.75];
                        cb.TickLabels = {'ns','p<0.05'}; cb.FontSize = 10;
                        title({strcat(title_string,32,32,'Inclusive only (Across HE Prediction Pairs)');strcat(char(detection_method_name_list(detection_name_index)),',',32,'Count:',32,num2str(length(yvalues),'%d'))});
                        xlabel('Class Pairs');
                        ylabel(ylabel_string);
                        set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
                        print(fig, '-djpeg',strrep(output_plot_file_name_phenotype_name,'_heatmap.jpg','_Inclusive_prediction_heatmap.jpg'), '-r400');
                    end




                    close all;
                    fig = figure(1);
                    table_temp_grouped =table_phenotype_name_count_inclusive(:,[1,18:19]);
                    table_temp_grouped.Sum = sum(table_temp_grouped{:,2:end},2);
                    row_index_non_zero = (table_temp_grouped.Sum>0);
                    table_temp_grouped = table_temp_grouped(row_index_non_zero,:);
                    table_temp_grouped = sortrows(table_temp_grouped,"Sum",'descend');

                    yvalues = table2array(table_temp_grouped(:,1));
                    table_temp_grouped = table_temp_grouped(:,2:end-1); %remove first and last column
                    switch string(phenotype_type_list(type_index))
                        case "Cell Density (#cells/mm^2)"
                            yvalues = strrep(yvalues,'_density','');
                        case "Mean of Neighbour Density (#cells/mm^2)"
                            yvalues = strrep(yvalues,'_Mean_of_Neighbour_Density','');
                        case "Mean of Mean Neighbour Distance (Micron)"
                            yvalues = strrep(yvalues,'_Mean_of_Mean_Neighbour_Distance_','');
                        case "Mean of Nearest Neighbour Distance (Micron)"
                            yvalues = strrep(yvalues,'_Mean_of_Nearest_Neighbour_Distance_','');

                    end
                    yvalues = strrep(yvalues,'_',' ');
                    cdata =  table2array(table_temp_grouped);
                    xvalues = table_header_phenotype_name(18:19);
                    xvalues =  clean_class_pair_names(xvalues);

                    if(max(cdata(cdata>0))>0)
                        h=heatmap(xvalues,yvalues,cdata,'CellLabelColor','none');
                        colormap([1 1 1; 1 0 0]); %colormap([0 0 0; 1 1 1]);
                        set(gca,'XData',xvalues,'FontSize',6);
                        set(gca,'YData',yvalues,'FontSize',yfontsize+4);
                        axs = struct(gca);
                        cb = axs.Colorbar;
                        cb.Ticks = [0.25,0.75];
                        cb.TickLabels = {'ns','p<0.05'}; cb.FontSize = 10;
                        title({strcat(title_string,32,32,'Inclusive only (Across Metastasis/Local Recurrence Pairs)');strcat(char(detection_method_name_list(detection_name_index)),',',32,'Count:',32,num2str(length(yvalues),'%d'))});
                        xlabel('Class Pairs');
                        ylabel(ylabel_string);
                        set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
                        print(fig, '-djpeg',strrep(output_plot_file_name_phenotype_name,'_heatmap.jpg','_Inclusive_metastasis_recurrence_heatmap.jpg'), '-r400');
                    end



                    % Exclusive Figures

                    close all;
                    fig = figure(1);
                    cdata =  table2array(table_phenotype_name_count_exclusive(:,2:end-1));
                    xvalues = table_header_phenotype_name(2:end-1);
                    yvalues = table2array(table_phenotype_name_count_exclusive(:,1));
                    yvalues = strrep(yvalues,'_density','');
                    yvalues = strrep(yvalues,'_',' ');
                    xvalues =  clean_class_pair_names(xvalues);

                    if(max(cdata(cdata>0))>0)
                        h=heatmap(xvalues,yvalues,cdata,'CellLabelColor','none');
                        colormap([1 1 1; 1 0 0]); %colormap([0 0 0; 1 1 1]);
                        set(gca,'XData',xvalues,'FontSize',6);
                        set(gca,'YData',yvalues,'FontSize',yfontsize+4);
                        axs = struct(gca);
                        cb = axs.Colorbar;
                        cb.Ticks = [0.25,0.75];
                        cb.TickLabels = {'ns','p<0.05'}; cb.FontSize = 10;
                        title({strcat(title_string,32,32,'Exclusive only');strcat(char(detection_method_name_list(detection_name_index)),',',32,'Count:',32,num2str(length(yvalues),'%d'))});
                        xlabel('Class Pairs');
                        ylabel(ylabel_string);
                        set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
                        print(fig, '-djpeg',strrep(output_plot_file_name_phenotype_name,'_heatmap.jpg','_Exclusive_heatmap.jpg'), '-r400');
                    end
                    close all;
                    fig = figure(1);

                    table_temp_grouped =sortrows(table_phenotype_name_count_exclusive(:,1:7),"Count_7(3+4)_7(4+3)",'descend'); % Count_7(3+4)_7(4+3)
                    table_temp_grouped.Sum = sum(table_temp_grouped{:,2:end},2);
                    row_index_non_zero = (table_temp_grouped.Sum>0);
                    table_temp_grouped = table_temp_grouped(row_index_non_zero,:);
                    table_temp_grouped = sortrows(table_temp_grouped,"Sum",'descend');
                    yvalues = table2array(table_temp_grouped(:,1));
                    table_temp_grouped = table_temp_grouped(:,2:end-1); %remove first and last column


                    switch string(phenotype_type_list(type_index))
                        case "Cell Density (#cells/mm^2)"
                            yvalues = strrep(yvalues,'_density','');
                        case "Mean of Neighbour Density (#cells/mm^2)"
                            yvalues = strrep(yvalues,'_Mean_of_Neighbour_Density','');
                        case "Mean of Mean Neighbour Distance (Micron)"
                            yvalues = strrep(yvalues,'_Mean_of_Mean_Neighbour_Distance_','');
                        case "Mean of Nearest Neighbour Distance (Micron)"
                            yvalues = strrep(yvalues,'_Mean_of_Nearest_Neighbour_Distance_','');
                    end
                    yvalues = strrep(yvalues,'_',' ');
                    cdata =  table2array(table_temp_grouped);
                    xvalues = table_header_phenotype_name(2:7);
                    xvalues =  clean_class_pair_names(xvalues);


                    if(max(cdata(cdata>0))>0)
                        h=heatmap(xvalues,yvalues,cdata,'CellLabelColor','none');
                        colormap([1 1 1; 1 0 0]); %colormap([0 0 0; 1 1 1]);
                        set(gca,'XData',xvalues,'FontSize',6);
                        set(gca,'YData',yvalues,'FontSize',yfontsize+4);
                        axs = struct(gca);
                        cb = axs.Colorbar;
                        cb.Ticks = [0.25,0.75];
                        cb.TickLabels = {'ns','p<0.05'}; cb.FontSize = 10;
                        title({strcat(title_string,32,32,'Exclusive only (Across Grading - Gleason Score - Pairs)');strcat(char(detection_method_name_list(detection_name_index)),',',32,'Count:',32,num2str(length(yvalues),'%d'))});
                        xlabel('Class Pairs');
                        ylabel(ylabel_string);
                        set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.

                        print(fig, '-djpeg',strrep(output_plot_file_name_phenotype_name,'_heatmap.jpg','_Exclusive_grading_heatmap.jpg'), '-r400');
                    end
                    close all;
                    fig = figure(1);

                    table_temp_grouped =sortrows(table_phenotype_name_count_exclusive(:,[1,8:17]),"Count_HE_G3_HE_G4",'descend'); % Count_HE_G3_HE_G4
                    table_temp_grouped.Sum = sum(table_temp_grouped{:,2:end},2);
                    row_index_non_zero = (table_temp_grouped.Sum>0);
                    table_temp_grouped = table_temp_grouped(row_index_non_zero,:);
                    table_temp_grouped = sortrows(table_temp_grouped,"Sum",'descend');

                    yvalues = table2array(table_temp_grouped(:,1));
                    table_temp_grouped = table_temp_grouped(:,2:end-1); %remove first and last column
                    switch string(phenotype_type_list(type_index))
                        case "Cell Density (#cells/mm^2)"
                            yvalues = strrep(yvalues,'_density','');
                        case "Mean of Neighbour Density (#cells/mm^2)"
                            yvalues = strrep(yvalues,'_Mean_of_Neighbour_Density','');
                        case "Mean of Mean Neighbour Distance (Micron)"
                            yvalues = strrep(yvalues,'_Mean_of_Mean_Neighbour_Distance_','');
                        case "Mean of Nearest Neighbour Distance (Micron)"
                            yvalues = strrep(yvalues,'_Mean_of_Nearest_Neighbour_Distance_','');

                    end
                    yvalues = strrep(yvalues,'_',' ');
                    cdata =  table2array(table_temp_grouped);
                    xvalues = table_header_phenotype_name(8:17);
                    xvalues =  clean_class_pair_names(xvalues);

                    if(max(cdata(cdata>0))>0)
                        h=heatmap(xvalues,yvalues,cdata,'CellLabelColor','none');
                        colormap([1 1 1; 1 0 0]); %colormap([0 0 0; 1 1 1]);
                        set(gca,'XData',xvalues,'FontSize',6);
                        set(gca,'YData',yvalues,'FontSize',yfontsize+4);
                        axs = struct(gca);
                        cb = axs.Colorbar;
                        cb.Ticks = [0.25,0.75];
                        cb.TickLabels = {'ns','p<0.05'}; cb.FontSize = 10;
                        title({strcat(title_string,32,32,'Exclusive only (Across HE Prediction Pairs)');strcat(char(detection_method_name_list(detection_name_index)),',',32,'Count:',32,num2str(length(yvalues),'%d'))});
                        xlabel('Class Pairs');
                        ylabel(ylabel_string);
                        set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.

                        print(fig, '-djpeg',strrep(output_plot_file_name_phenotype_name,'_heatmap.jpg','_Exclusive_prediction_heatmap.jpg'), '-r400');
                    end
                    close all;


                    close all;
                    fig = figure(1);

                    table_temp_grouped =table_phenotype_name_count_exclusive(:,[1,18:19]);
                    table_temp_grouped.Sum = sum(table_temp_grouped{:,2:end},2);
                    row_index_non_zero = (table_temp_grouped.Sum>0);
                    table_temp_grouped = table_temp_grouped(row_index_non_zero,:);
                    table_temp_grouped = sortrows(table_temp_grouped,"Sum",'descend');

                    yvalues = table2array(table_temp_grouped(:,1));
                    table_temp_grouped = table_temp_grouped(:,2:end-1); %remove first and last column
                    switch string(phenotype_type_list(type_index))
                        case "Cell Density (#cells/mm^2)"
                            yvalues = strrep(yvalues,'_density','');
                        case "Mean of Neighbour Density (#cells/mm^2)"
                            yvalues = strrep(yvalues,'_Mean_of_Neighbour_Density','');
                        case "Mean of Mean Neighbour Distance (Micron)"
                            yvalues = strrep(yvalues,'_Mean_of_Mean_Neighbour_Distance_','');
                        case "Mean of Nearest Neighbour Distance (Micron)"
                            yvalues = strrep(yvalues,'_Mean_of_Nearest_Neighbour_Distance_','');

                    end
                    yvalues = strrep(yvalues,'_',' ');
                    cdata =  table2array(table_temp_grouped);
                    xvalues = table_header_phenotype_name(18:19);
                    xvalues =  clean_class_pair_names(xvalues);

                    if(max(cdata(cdata>0))>0)
                        h=heatmap(xvalues,yvalues,cdata,'CellLabelColor','none');
                        colormap([1 1 1; 1 0 0]); %colormap([0 0 0; 1 1 1]);
                        set(gca,'XData',xvalues,'FontSize',6);
                        set(gca,'YData',yvalues,'FontSize',yfontsize+4);
                        axs = struct(gca);
                        cb = axs.Colorbar;
                        cb.Ticks = [0.25,0.75];
                        cb.TickLabels = {'ns','p<0.05'}; cb.FontSize = 10;
                        title({strcat(title_string,32,32,'Exclusive only (Across Metastasis/Local Recurrence Pairs)');strcat(char(detection_method_name_list(detection_name_index)),',',32,'Count:',32,num2str(length(yvalues),'%d'))});
                        xlabel('Class Pairs');
                        ylabel(ylabel_string);
                        set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.

                        print(fig, '-djpeg',strrep(output_plot_file_name_phenotype_name,'_heatmap.jpg','_Exclusive_metastasis_recurrence_heatmap.jpg'), '-r400');
                    end
                    close all;

                    %Ultivue Figures
                    close all;
                    fig = figure(1);
                    cdata =  table2array(table_phenotype_name_count_ultivue(:,2:end-1));
                    xvalues = table_header_phenotype_name(2:end-1);
                    yvalues = table2array(table_phenotype_name_count_ultivue(:,1));
                    yvalues = strrep(yvalues,'_density','');
                    yvalues = strrep(yvalues,'_',' ');
                    xvalues =  clean_class_pair_names(xvalues);

                    if(max(cdata(cdata>0))>0)
                        h=heatmap(xvalues,yvalues,cdata,'CellLabelColor','none');
                        colormap([1 1 1; 1 0 0]); %colormap([0 0 0; 1 1 1]);
                        set(gca,'XData',xvalues,'FontSize',6);
                        set(gca,'YData',yvalues,'FontSize',yfontsize+4);
                        axs = struct(gca);
                        cb = axs.Colorbar;
                        cb.Ticks = [0.25,0.75];
                        cb.TickLabels = {'ns','p<0.05'}; cb.FontSize = 10;
                        title({strcat(title_string,32,32,'Ultivue only');strcat(char(detection_method_name_list(detection_name_index)),',',32,'Count:',32,num2str(length(yvalues),'%d'))});
                        xlabel('Class Pairs');
                        ylabel(ylabel_string);
                        set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
                        print(fig, '-djpeg',strrep(output_plot_file_name_phenotype_name,'_heatmap.jpg','_Ultivue_heatmap.jpg'), '-r400');
                    end
                    close all;
                    fig = figure(1);

                    table_temp_grouped =sortrows(table_phenotype_name_count_ultivue(:,1:7),"Count_7(3+4)_7(4+3)",'descend'); % Count_7(3+4)_7(4+3)
                    table_temp_grouped.Sum = sum(table_temp_grouped{:,2:end},2);
                    row_index_non_zero = (table_temp_grouped.Sum>0);
                    table_temp_grouped = table_temp_grouped(row_index_non_zero,:);
                    table_temp_grouped = sortrows(table_temp_grouped,"Sum",'descend');
                    yvalues = table2array(table_temp_grouped(:,1));
                    table_temp_grouped = table_temp_grouped(:,2:end-1); %remove first and last column


                    switch string(phenotype_type_list(type_index))
                        case "Cell Density (#cells/mm^2)"
                            yvalues = strrep(yvalues,'_density','');
                        case "Mean of Neighbour Density (#cells/mm^2)"
                            yvalues = strrep(yvalues,'_Mean_of_Neighbour_Density','');
                        case "Mean of Mean Neighbour Distance (Micron)"
                            yvalues = strrep(yvalues,'_Mean_of_Mean_Neighbour_Distance_','');
                        case "Mean of Nearest Neighbour Distance (Micron)"
                            yvalues = strrep(yvalues,'_Mean_of_Nearest_Neighbour_Distance_','');
                    end
                    yvalues = strrep(yvalues,'_',' ');
                    cdata =  table2array(table_temp_grouped);
                    xvalues = table_header_phenotype_name(2:7);
                    xvalues =  clean_class_pair_names(xvalues);


                    if(max(cdata(cdata>0))>0)
                        h=heatmap(xvalues,yvalues,cdata,'CellLabelColor','none');
                        colormap([1 1 1; 1 0 0]); %colormap([0 0 0; 1 1 1]);
                        set(gca,'XData',xvalues,'FontSize',6);
                        set(gca,'YData',yvalues,'FontSize',yfontsize+4);
                        axs = struct(gca);
                        cb = axs.Colorbar;
                        cb.Ticks = [0.25,0.75];
                        cb.TickLabels = {'ns','p<0.05'}; cb.FontSize = 10;
                        title({strcat(title_string,32,32,'Ultivue only (Across Grading - Gleason Score - Pairs)');strcat(char(detection_method_name_list(detection_name_index)),',',32,'Count:',32,num2str(length(yvalues),'%d'))});
                        xlabel('Class Pairs');
                        ylabel(ylabel_string);
                        set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.

                        print(fig, '-djpeg',strrep(output_plot_file_name_phenotype_name,'_heatmap.jpg','_Ultivue_grading_heatmap.jpg'), '-r400');
                    end
                    close all;
                    fig = figure(1);

                    table_temp_grouped =sortrows(table_phenotype_name_count_ultivue(:,[1,8:17]),"Count_HE_G3_HE_G4",'descend'); % Count_HE_G3_HE_G4
                    table_temp_grouped.Sum = sum(table_temp_grouped{:,2:end},2);
                    row_index_non_zero = (table_temp_grouped.Sum>0);
                    table_temp_grouped = table_temp_grouped(row_index_non_zero,:);
                    table_temp_grouped = sortrows(table_temp_grouped,"Sum",'descend');

                    yvalues = table2array(table_temp_grouped(:,1));
                    table_temp_grouped = table_temp_grouped(:,2:end-1); %remove first and last column
                    switch string(phenotype_type_list(type_index))
                        case "Cell Density (#cells/mm^2)"
                            yvalues = strrep(yvalues,'_density','');
                        case "Mean of Neighbour Density (#cells/mm^2)"
                            yvalues = strrep(yvalues,'_Mean_of_Neighbour_Density','');
                        case "Mean of Mean Neighbour Distance (Micron)"
                            yvalues = strrep(yvalues,'_Mean_of_Mean_Neighbour_Distance_','');
                        case "Mean of Nearest Neighbour Distance (Micron)"
                            yvalues = strrep(yvalues,'_Mean_of_Nearest_Neighbour_Distance_','');

                    end
                    yvalues = strrep(yvalues,'_',' ');
                    cdata =  table2array(table_temp_grouped);
                    xvalues = table_header_phenotype_name(8:17);
                    xvalues =  clean_class_pair_names(xvalues);

                    if(max(cdata(cdata>0))>0)
                        h=heatmap(xvalues,yvalues,cdata,'CellLabelColor','none');
                        colormap([1 1 1; 1 0 0]); %colormap([0 0 0; 1 1 1]);
                        set(gca,'XData',xvalues,'FontSize',6);
                        set(gca,'YData',yvalues,'FontSize',yfontsize+4);
                        axs = struct(gca);
                        cb = axs.Colorbar;
                        cb.Ticks = [0.25,0.75];
                        cb.TickLabels = {'ns','p<0.05'}; cb.FontSize = 10;
                        title({strcat(title_string,32,32,'Ultivue only (Across HE Prediction Pairs)');strcat(char(detection_method_name_list(detection_name_index)),',',32,'Count:',32,num2str(length(yvalues),'%d'))});
                        xlabel('Class Pairs');
                        ylabel(ylabel_string);
                        set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.

                        print(fig, '-djpeg',strrep(output_plot_file_name_phenotype_name,'_heatmap.jpg','_Ultivue_prediction_heatmap.jpg'), '-r400');
                    end
                    close all;


                    close all;
                    fig = figure(1);

                    table_temp_grouped =table_phenotype_name_count_ultivue(:,[1,18:19]);
                    table_temp_grouped.Sum = sum(table_temp_grouped{:,2:end},2);
                    row_index_non_zero = (table_temp_grouped.Sum>0);
                    table_temp_grouped = table_temp_grouped(row_index_non_zero,:);
                    table_temp_grouped = sortrows(table_temp_grouped,"Sum",'descend');

                    yvalues = table2array(table_temp_grouped(:,1));
                    table_temp_grouped = table_temp_grouped(:,2:end-1); %remove first and last column
                    switch string(phenotype_type_list(type_index))
                        case "Cell Density (#cells/mm^2)"
                            yvalues = strrep(yvalues,'_density','');
                        case "Mean of Neighbour Density (#cells/mm^2)"
                            yvalues = strrep(yvalues,'_Mean_of_Neighbour_Density','');
                        case "Mean of Mean Neighbour Distance (Micron)"
                            yvalues = strrep(yvalues,'_Mean_of_Mean_Neighbour_Distance_','');
                        case "Mean of Nearest Neighbour Distance (Micron)"
                            yvalues = strrep(yvalues,'_Mean_of_Nearest_Neighbour_Distance_','');

                    end
                    yvalues = strrep(yvalues,'_',' ');
                    cdata =  table2array(table_temp_grouped);
                    xvalues = table_header_phenotype_name(18:19);
                    xvalues =  clean_class_pair_names(xvalues);

                    if(max(cdata(cdata>0))>0)
                        h=heatmap(xvalues,yvalues,cdata,'CellLabelColor','none');
                        colormap([1 1 1; 1 0 0]); %colormap([0 0 0; 1 1 1]);
                        set(gca,'XData',xvalues,'FontSize',6);
                        set(gca,'YData',yvalues,'FontSize',yfontsize+4);
                        axs = struct(gca);
                        cb = axs.Colorbar;
                        cb.Ticks = [0.25,0.75];
                        cb.TickLabels = {'ns','p<0.05'}; cb.FontSize = 10;
                        title({strcat(title_string,32,32,'Ultivue only (Across Metastasis/Local Recurrence Pairs)');strcat(char(detection_method_name_list(detection_name_index)),',',32,'Count:',32,num2str(length(yvalues),'%d'))});
                        xlabel('Class Pairs');
                        ylabel(ylabel_string);
                        set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.

                        print(fig, '-djpeg',strrep(output_plot_file_name_phenotype_name,'_heatmap.jpg','_Ultivue_metastasis_recurrence_heatmap.jpg'), '-r400');
                    end
                    close all;


                    %Inclusive Figures p values
                    cdata =  table2array(table_phenotype_name_count_inclusive_p(:,2:end-1));
                    xvalues = table_header_phenotype_name(2:end-1);
                    xvalues =  clean_class_pair_names(xvalues);
                    yvalues = table2array(table_phenotype_name_count_inclusive_p(:,1));
                    yvalues = strrep(yvalues,'_density','');
                    yvalues = strrep(yvalues,'_',' ');

                    close all;
                    fig = figure(1);
                    if(max(cdata(cdata>0))>0)
                        [cdata_grouped,colorbar_ticks,colorbar_tick_labels, colorbar_map] = categorise_pvalues (cdata);
                        h=heatmap(xvalues,yvalues,cdata_grouped,'CellLabelColor','none');
                        colormap(colorbar_map);
                        set(gca,'XData',xvalues,'FontSize',6);
                        set(gca,'YData',yvalues,'FontSize',yfontsize+4);
                        axs = struct(gca);
                        cb = axs.Colorbar;
                        cb.Ticks = colorbar_ticks;
                        cb.TickLabels = colorbar_tick_labels;
                        cb.FontSize = 10;
                        title({strcat('P-value:',32,title_string,32,32,'Inclusive only');strcat(char(detection_method_name_list(detection_name_index)),',',32,'Count:',32,num2str(length(yvalues),'%d'))});
                        xlabel('Class Pairs');
                        ylabel(ylabel_string);
                        set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.

                        print(fig, '-djpeg',strrep(output_plot_file_name_phenotype_name,'_heatmap.jpg','_Inclusive_pvalue_heatmap.jpg'), '-r400');
                    end
                    close all;
                    fig = figure(1);

                    table_temp_grouped =sortrows(table_phenotype_name_count_inclusive_p(:,[1:7,end]),"Pvalue_7(3+4)_7(4+3)",'descend'); % Pvalue_7(3+4)_7(4+3)
                    table_temp_grouped = clean_pvalue_table(table_temp_grouped);
                    row_index_non_zero = (table_temp_grouped.Count_All>0);
                    table_temp_grouped = table_temp_grouped(row_index_non_zero,:);
                    table_temp_grouped = sortrows(table_temp_grouped,"Count_All",'descend');

                    yvalues = table2array(table_temp_grouped(:,1));
                    table_temp_grouped = table_temp_grouped(:,2:end-1); %remove first and last column

                    switch string(phenotype_type_list(type_index))
                        case "Cell Density (#cells/mm^2)"
                            yvalues = strrep(yvalues,'_density','');
                        case "Mean of Neighbour Density (#cells/mm^2)"
                            yvalues = strrep(yvalues,'_Mean_of_Neighbour_Density','');
                        case "Mean of Mean Neighbour Distance (Micron)"
                            yvalues = strrep(yvalues,'_Mean_of_Mean_Neighbour_Distance_','');
                        case "Mean of Nearest Neighbour Distance (Micron)"
                            yvalues = strrep(yvalues,'_Mean_of_Nearest_Neighbour_Distance_','');

                    end
                    yvalues = strrep(yvalues,'_',' ');
                    cdata =  table2array(table_temp_grouped);
                    xvalues = table_header_phenotype_name(2:7);
                    xvalues =  clean_class_pair_names(xvalues);

                    if(max(cdata(cdata>0))>0)
                        [cdata_grouped,colorbar_ticks,colorbar_tick_labels, colorbar_map] = categorise_pvalues (cdata);
                        h=heatmap(xvalues,yvalues,cdata_grouped,'CellLabelColor','none');
                        colormap(colorbar_map);
                        set(gca,'XData',xvalues,'FontSize',6);
                        set(gca,'YData',yvalues,'FontSize',yfontsize+4);
                        axs = struct(gca);
                        cb = axs.Colorbar;
                        cb.Ticks = colorbar_ticks;
                        cb.TickLabels = colorbar_tick_labels;
                        cb.FontSize = 10;
                        title({strcat('P-value:',32,title_string,32,32,'Inclusive only (Across Grading - Gleason Score - Pairs)');strcat(char(detection_method_name_list(detection_name_index)),',',32,'Count:',32,num2str(length(yvalues),'%d'))});
                        xlabel('Class Pairs');
                        ylabel(ylabel_string);
                        set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
                        print(fig, '-djpeg',strrep(output_plot_file_name_phenotype_name,'_heatmap.jpg','_Inclusive_grading_pvalue_heatmap.jpg'), '-r400');
                    end
                    close all;
                    fig = figure(1);
                    table_temp_grouped =sortrows(table_phenotype_name_count_inclusive_p(:,[1,8:17]),"Pvalue_HE_G3_HE_G4",'descend'); % Pvalue_HE_G3_HE_G4
                    table_temp_grouped = clean_pvalue_table(table_temp_grouped);
                    row_index_non_zero = (table_temp_grouped.Count_All>0);
                    table_temp_grouped = table_temp_grouped(row_index_non_zero,:);
                    table_temp_grouped = sortrows(table_temp_grouped,"Count_All",'descend');

                    yvalues = table2array(table_temp_grouped(:,1));
                    table_temp_grouped = table_temp_grouped(:,2:end-1); %remove first and last column
                    switch string(phenotype_type_list(type_index))
                        case "Cell Density (#cells/mm^2)"
                            yvalues = strrep(yvalues,'_density','');
                        case "Mean of Neighbour Density (#cells/mm^2)"
                            yvalues = strrep(yvalues,'_Mean_of_Neighbour_Density','');
                        case "Mean of Mean Neighbour Distance (Micron)"
                            yvalues = strrep(yvalues,'_Mean_of_Mean_Neighbour_Distance_','');
                        case "Mean of Nearest Neighbour Distance (Micron)"
                            yvalues = strrep(yvalues,'_Mean_of_Nearest_Neighbour_Distance_','');

                    end
                    yvalues = strrep(yvalues,'_',' ');
                    cdata =  table2array(table_temp_grouped);
                    xvalues = table_header_phenotype_name(8:17);
                    xvalues =  clean_class_pair_names(xvalues);

                    if(max(cdata(cdata>0))>0)
                        [cdata_grouped,colorbar_ticks,colorbar_tick_labels, colorbar_map] = categorise_pvalues (cdata);
                        h=heatmap(xvalues,yvalues,cdata_grouped,'CellLabelColor','none');
                        colormap(colorbar_map);
                        set(gca,'XData',xvalues,'FontSize',6);
                        set(gca,'YData',yvalues,'FontSize',yfontsize+4);
                        axs = struct(gca);
                        cb = axs.Colorbar;
                        cb.Ticks = colorbar_ticks;
                        cb.TickLabels = colorbar_tick_labels;
                        cb.FontSize = 10;
                        title({strcat('P-value:',32,title_string,32,32,'Inclusive only (Across HE Prediction Pairs)');strcat(char(detection_method_name_list(detection_name_index)),',',32,'Count:',32,num2str(length(yvalues),'%d'))});
                        xlabel('Class Pairs');
                        ylabel(ylabel_string);
                        set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
                        print(fig, '-djpeg',strrep(output_plot_file_name_phenotype_name,'_heatmap.jpg','_Inclusive_prediction_pvalue_heatmap.jpg'), '-r400');
                    end


                    close all;
                    fig = figure(1);
                    table_temp_grouped =table_phenotype_name_count_inclusive_p(:,[1,18:19]);
                    table_temp_grouped = clean_pvalue_table(table_temp_grouped);
                    row_index_non_zero = (table_temp_grouped.Count_All>0);
                    table_temp_grouped = table_temp_grouped(row_index_non_zero,:);
                    table_temp_grouped = sortrows(table_temp_grouped,"Count_All",'descend');

                    yvalues = table2array(table_temp_grouped(:,1));
                    table_temp_grouped = table_temp_grouped(:,2:end-1); %remove first and last column
                    switch string(phenotype_type_list(type_index))
                        case "Cell Density (#cells/mm^2)"
                            yvalues = strrep(yvalues,'_density','');
                        case "Mean of Neighbour Density (#cells/mm^2)"
                            yvalues = strrep(yvalues,'_Mean_of_Neighbour_Density','');
                        case "Mean of Mean Neighbour Distance (Micron)"
                            yvalues = strrep(yvalues,'_Mean_of_Mean_Neighbour_Distance_','');
                        case "Mean of Nearest Neighbour Distance (Micron)"
                            yvalues = strrep(yvalues,'_Mean_of_Nearest_Neighbour_Distance_','');

                    end
                    yvalues = strrep(yvalues,'_',' ');
                    cdata =  table2array(table_temp_grouped);
                    xvalues = table_header_phenotype_name(18:19);
                    xvalues =  clean_class_pair_names(xvalues);

                    if(max(cdata(cdata>0))>0)
                        [cdata_grouped,colorbar_ticks,colorbar_tick_labels, colorbar_map] = categorise_pvalues (cdata);
                        h=heatmap(xvalues,yvalues,cdata_grouped,'CellLabelColor','none');
                        colormap(colorbar_map);
                        set(gca,'XData',xvalues,'FontSize',6);
                        set(gca,'YData',yvalues,'FontSize',yfontsize+4);
                        axs = struct(gca);
                        cb = axs.Colorbar;
                        cb.Ticks = colorbar_ticks;
                        cb.TickLabels = colorbar_tick_labels;
                        cb.FontSize = 10;
                        title({strcat('P-value:',32,title_string,32,32,'Inclusive only (Across Metastasis/Local Recurrence Pairs)');strcat(char(detection_method_name_list(detection_name_index)),',',32,'Count:',32,num2str(length(yvalues),'%d'))});
                        xlabel('Class Pairs');
                        ylabel(ylabel_string);
                        set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
                        print(fig, '-djpeg',strrep(output_plot_file_name_phenotype_name,'_heatmap.jpg','_Inclusive_metastasis_recurrence_pvalue_heatmap.jpg'), '-r400');
                    end



                    % Exclusive Figures

                    close all;
                    fig = figure(1);
                    cdata =  table2array(table_phenotype_name_count_exclusive_p(:,2:end-1));
                    xvalues = table_header_phenotype_name(2:end-1);
                    yvalues = table2array(table_phenotype_name_count_exclusive_p(:,1));
                    yvalues = strrep(yvalues,'_density','');
                    yvalues = strrep(yvalues,'_',' ');
                    xvalues =  clean_class_pair_names(xvalues);

                    if(max(cdata(cdata>0))>0)
                        [cdata_grouped,colorbar_ticks,colorbar_tick_labels, colorbar_map] = categorise_pvalues (cdata);
                        h=heatmap(xvalues,yvalues,cdata_grouped,'CellLabelColor','none');
                        colormap(colorbar_map);
                        set(gca,'XData',xvalues,'FontSize',6);
                        set(gca,'YData',yvalues,'FontSize',yfontsize+4);
                        axs = struct(gca);
                        cb = axs.Colorbar;
                        cb.Ticks = colorbar_ticks;
                        cb.TickLabels = colorbar_tick_labels;
                        cb.FontSize = 10;

                        title({strcat('P-value:',32,title_string,32,32,'Exclusive only');strcat(char(detection_method_name_list(detection_name_index)),',',32,'Count:',32,num2str(length(yvalues),'%d'))});
                        xlabel('Class Pairs');
                        ylabel(ylabel_string);
                        set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
                        print(fig, '-djpeg',strrep(output_plot_file_name_phenotype_name,'_heatmap.jpg','_Exclusive_pvalue_heatmap.jpg'), '-r400');
                    end
                    close all;
                    fig = figure(1);

                    table_temp_grouped =sortrows(table_phenotype_name_count_exclusive_p(:,[1:7,end]),"Pvalue_7(3+4)_7(4+3)",'descend'); % Pvalue_7(3+4)_7(4+3)
                    table_temp_grouped = clean_pvalue_table(table_temp_grouped);
                    row_index_non_zero = (table_temp_grouped.Count_All>0);
                    table_temp_grouped = table_temp_grouped(row_index_non_zero,:);
                    table_temp_grouped = sortrows(table_temp_grouped,"Count_All",'descend');
                    yvalues = table2array(table_temp_grouped(:,1));
                    table_temp_grouped = table_temp_grouped(:,2:end-1); %remove first and last column


                    switch string(phenotype_type_list(type_index))
                        case "Cell Density (#cells/mm^2)"
                            yvalues = strrep(yvalues,'_density','');
                        case "Mean of Neighbour Density (#cells/mm^2)"
                            yvalues = strrep(yvalues,'_Mean_of_Neighbour_Density','');
                        case "Mean of Mean Neighbour Distance (Micron)"
                            yvalues = strrep(yvalues,'_Mean_of_Mean_Neighbour_Distance_','');
                        case "Mean of Nearest Neighbour Distance (Micron)"
                            yvalues = strrep(yvalues,'_Mean_of_Nearest_Neighbour_Distance_','');
                    end
                    yvalues = strrep(yvalues,'_',' ');
                    cdata =  table2array(table_temp_grouped);
                    xvalues = table_header_phenotype_name(2:7);
                    xvalues =  clean_class_pair_names(xvalues);


                    if(max(cdata(cdata>0))>0)

                        [cdata_grouped,colorbar_ticks,colorbar_tick_labels, colorbar_map] = categorise_pvalues (cdata);
                        h=heatmap(xvalues,yvalues,cdata_grouped,'CellLabelColor','none');
                        colormap(colorbar_map);
                        set(gca,'XData',xvalues,'FontSize',6);
                        set(gca,'YData',yvalues,'FontSize',yfontsize+4);
                        axs = struct(gca);
                        cb = axs.Colorbar;
                        cb.Ticks = colorbar_ticks;
                        cb.TickLabels = colorbar_tick_labels;
                        cb.FontSize = 10;
                        title({strcat('P-value:',32,title_string,32,32,'Exclusive only (Across Grading - Gleason Score - Pairs)');strcat(char(detection_method_name_list(detection_name_index)),',',32,'Count:',32,num2str(length(yvalues),'%d'))});
                        xlabel('Class Pairs');
                        ylabel(ylabel_string);
                        set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.

                        print(fig, '-djpeg',strrep(output_plot_file_name_phenotype_name,'_heatmap.jpg','_Exclusive_grading_pvalue_heatmap.jpg'), '-r400');
                    end
                    close all;
                    fig = figure(1);

                    table_temp_grouped =sortrows(table_phenotype_name_count_exclusive_p(:,[1,8:17]),"Pvalue_HE_G3_HE_G4",'descend'); % Pvalue_HE_G3_HE_G4
                    table_temp_grouped = clean_pvalue_table(table_temp_grouped);
                    row_index_non_zero = (table_temp_grouped.Count_All>0);
                    table_temp_grouped = table_temp_grouped(row_index_non_zero,:);
                    table_temp_grouped = sortrows(table_temp_grouped,"Count_All",'descend');

                    yvalues = table2array(table_temp_grouped(:,1));
                    table_temp_grouped = table_temp_grouped(:,2:end-1); %remove first and last column
                    switch string(phenotype_type_list(type_index))
                        case "Cell Density (#cells/mm^2)"
                            yvalues = strrep(yvalues,'_density','');
                        case "Mean of Neighbour Density (#cells/mm^2)"
                            yvalues = strrep(yvalues,'_Mean_of_Neighbour_Density','');
                        case "Mean of Mean Neighbour Distance (Micron)"
                            yvalues = strrep(yvalues,'_Mean_of_Mean_Neighbour_Distance_','');
                        case "Mean of Nearest Neighbour Distance (Micron)"
                            yvalues = strrep(yvalues,'_Mean_of_Nearest_Neighbour_Distance_','');

                    end
                    yvalues = strrep(yvalues,'_',' ');
                    cdata =  table2array(table_temp_grouped);
                    xvalues = table_header_phenotype_name(8:17);
                    xvalues =  clean_class_pair_names(xvalues);

                    if(max(cdata(cdata>0))>0)
                        [cdata_grouped,colorbar_ticks,colorbar_tick_labels, colorbar_map] = categorise_pvalues (cdata);
                        h=heatmap(xvalues,yvalues,cdata_grouped,'CellLabelColor','none');
                        colormap(colorbar_map);
                        set(gca,'XData',xvalues,'FontSize',6);
                        set(gca,'YData',yvalues,'FontSize',yfontsize+4);
                        axs = struct(gca);
                        cb = axs.Colorbar;
                        cb.Ticks = colorbar_ticks;
                        cb.TickLabels = colorbar_tick_labels;
                        cb.FontSize = 10;
                        title({strcat('P-value:',32,title_string,32,32,'Exclusive only (Across HE Prediction Pairs)');strcat(char(detection_method_name_list(detection_name_index)),',',32,'Count:',32,num2str(length(yvalues),'%d'))});
                        xlabel('Class Pairs');
                        ylabel(ylabel_string);
                        set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.

                        print(fig, '-djpeg',strrep(output_plot_file_name_phenotype_name,'_heatmap.jpg','_Exclusive_prediction_pvalue_heatmap.jpg'), '-r400');
                    end
                    close all;


                    close all;
                    fig = figure(1);

                    table_temp_grouped =table_phenotype_name_count_exclusive_p(:,[1,18:19]);
                    table_temp_grouped = clean_pvalue_table(table_temp_grouped);
                    row_index_non_zero = (table_temp_grouped.Count_All>0);
                    table_temp_grouped = table_temp_grouped(row_index_non_zero,:);
                    table_temp_grouped = sortrows(table_temp_grouped,"Count_All",'descend');

                    yvalues = table2array(table_temp_grouped(:,1));
                    table_temp_grouped = table_temp_grouped(:,2:end-1); %remove first and last column
                    switch string(phenotype_type_list(type_index))
                        case "Cell Density (#cells/mm^2)"
                            yvalues = strrep(yvalues,'_density','');
                        case "Mean of Neighbour Density (#cells/mm^2)"
                            yvalues = strrep(yvalues,'_Mean_of_Neighbour_Density','');
                        case "Mean of Mean Neighbour Distance (Micron)"
                            yvalues = strrep(yvalues,'_Mean_of_Mean_Neighbour_Distance_','');
                        case "Mean of Nearest Neighbour Distance (Micron)"
                            yvalues = strrep(yvalues,'_Mean_of_Nearest_Neighbour_Distance_','');

                    end
                    yvalues = strrep(yvalues,'_',' ');
                    cdata =  table2array(table_temp_grouped);
                    xvalues = table_header_phenotype_name(18:19);
                    xvalues =  clean_class_pair_names(xvalues);

                    if(max(cdata(cdata>0))>0)
                        [cdata_grouped,colorbar_ticks,colorbar_tick_labels, colorbar_map] = categorise_pvalues (cdata);
                        h=heatmap(xvalues,yvalues,cdata_grouped,'CellLabelColor','none');
                        colormap(colorbar_map);
                        set(gca,'XData',xvalues,'FontSize',6);
                        set(gca,'YData',yvalues,'FontSize',yfontsize+4);
                        axs = struct(gca);
                        cb = axs.Colorbar;
                        cb.Ticks = colorbar_ticks;
                        cb.TickLabels = colorbar_tick_labels;
                        cb.FontSize = 10;
                        title({strcat('P-value:',32,title_string,32,32,'Exclusive only (Across Metastasis/Local Recurrence Pairs)');strcat(char(detection_method_name_list(detection_name_index)),',',32,'Count:',32,num2str(length(yvalues),'%d'))});
                        xlabel('Class Pairs');
                        ylabel(ylabel_string);
                        set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.

                        print(fig, '-djpeg',strrep(output_plot_file_name_phenotype_name,'_heatmap.jpg','_Exclusive_metastasis_recurrence_pvalue_heatmap.jpg'), '-r400');
                    end
                    close all;


                    %Ultivue Figures
                    close all;
                    fig = figure(1);
                    cdata =  table2array(table_phenotype_name_count_ultivue_p(:,2:end-1));
                    xvalues = table_header_phenotype_name(2:end-1);
                    yvalues = table2array(table_phenotype_name_count_ultivue_p(:,1));
                    yvalues = strrep(yvalues,'_density','');
                    yvalues = strrep(yvalues,'_',' ');
                    xvalues =  clean_class_pair_names(xvalues);

                    if(max(cdata(cdata>0))>0)
                        [cdata_grouped,colorbar_ticks,colorbar_tick_labels, colorbar_map] = categorise_pvalues (cdata);
                        h=heatmap(xvalues,yvalues,cdata_grouped,'CellLabelColor','none');
                        colormap(colorbar_map);
                        set(gca,'XData',xvalues,'FontSize',6);
                        set(gca,'YData',yvalues,'FontSize',yfontsize+4);
                        axs = struct(gca);
                        cb = axs.Colorbar;
                        cb.Ticks = colorbar_ticks;
                        cb.TickLabels = colorbar_tick_labels;
                        cb.FontSize = 10;
                        title({strcat('P-value:',32,title_string,32,32,'Ultivue only');strcat(char(detection_method_name_list(detection_name_index)),',',32,'Count:',32,num2str(length(yvalues),'%d'))});
                        xlabel('Class Pairs');
                        ylabel(ylabel_string);
                        set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
                        print(fig, '-djpeg',strrep(output_plot_file_name_phenotype_name,'_heatmap.jpg','_Ultivue_pvalue_heatmap.jpg'), '-r400');
                    end
                    close all;
                    fig = figure(1);

                    table_temp_grouped =sortrows(table_phenotype_name_count_ultivue_p(:,[1:7,end]),"Pvalue_7(3+4)_7(4+3)",'descend'); % Pvalue_7(3+4)_7(4+3)
                    table_temp_grouped = clean_pvalue_table(table_temp_grouped);
                    row_index_non_zero = (table_temp_grouped.Count_All>0);
                    table_temp_grouped = table_temp_grouped(row_index_non_zero,:);
                    table_temp_grouped = sortrows(table_temp_grouped,"Count_All",'descend');
                    yvalues = table2array(table_temp_grouped(:,1));
                    table_temp_grouped = table_temp_grouped(:,2:end-1); %remove first and last column


                    switch string(phenotype_type_list(type_index))
                        case "Cell Density (#cells/mm^2)"
                            yvalues = strrep(yvalues,'_density','');
                        case "Mean of Neighbour Density (#cells/mm^2)"
                            yvalues = strrep(yvalues,'_Mean_of_Neighbour_Density','');
                        case "Mean of Mean Neighbour Distance (Micron)"
                            yvalues = strrep(yvalues,'_Mean_of_Mean_Neighbour_Distance_','');
                        case "Mean of Nearest Neighbour Distance (Micron)"
                            yvalues = strrep(yvalues,'_Mean_of_Nearest_Neighbour_Distance_','');
                    end
                    yvalues = strrep(yvalues,'_',' ');
                    cdata =  table2array(table_temp_grouped);
                    xvalues = table_header_phenotype_name(2:7);
                    xvalues =  clean_class_pair_names(xvalues);


                    if(max(cdata(cdata>0))>0)
                        [cdata_grouped,colorbar_ticks,colorbar_tick_labels, colorbar_map] = categorise_pvalues (cdata);
                        h=heatmap(xvalues,yvalues,cdata_grouped,'CellLabelColor','none');
                        colormap(colorbar_map);
                        set(gca,'XData',xvalues,'FontSize',6);
                        set(gca,'YData',yvalues,'FontSize',yfontsize+4);
                        axs = struct(gca);
                        cb = axs.Colorbar;
                        cb.Ticks = colorbar_ticks;
                        cb.TickLabels = colorbar_tick_labels;
                        cb.FontSize = 10;
                        title({strcat('P-value:',32,title_string,32,32,'Ultivue only (Across Grading - Gleason Score - Pairs)');strcat(char(detection_method_name_list(detection_name_index)),',',32,'Count:',32,num2str(length(yvalues),'%d'))});
                        xlabel('Class Pairs');
                        ylabel(ylabel_string);
                        set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.

                        print(fig, '-djpeg',strrep(output_plot_file_name_phenotype_name,'_heatmap.jpg','_Ultivue_grading_pvalue_heatmap.jpg'), '-r400');
                    end
                    close all;
                    fig = figure(1);

                    table_temp_grouped =sortrows(table_phenotype_name_count_ultivue_p(:,[1,8:17]),"Pvalue_HE_G3_HE_G4",'descend'); % Pvalue_HE_G3_HE_G4
                    table_temp_grouped = clean_pvalue_table(table_temp_grouped);
                    row_index_non_zero = (table_temp_grouped.Count_All>0);
                    table_temp_grouped = table_temp_grouped(row_index_non_zero,:);
                    table_temp_grouped = sortrows(table_temp_grouped,"Count_All",'descend');

                    yvalues = table2array(table_temp_grouped(:,1));
                    table_temp_grouped = table_temp_grouped(:,2:end-1); %remove first and last column
                    switch string(phenotype_type_list(type_index))
                        case "Cell Density (#cells/mm^2)"
                            yvalues = strrep(yvalues,'_density','');
                        case "Mean of Neighbour Density (#cells/mm^2)"
                            yvalues = strrep(yvalues,'_Mean_of_Neighbour_Density','');
                        case "Mean of Mean Neighbour Distance (Micron)"
                            yvalues = strrep(yvalues,'_Mean_of_Mean_Neighbour_Distance_','');
                        case "Mean of Nearest Neighbour Distance (Micron)"
                            yvalues = strrep(yvalues,'_Mean_of_Nearest_Neighbour_Distance_','');

                    end
                    yvalues = strrep(yvalues,'_',' ');
                    cdata =  table2array(table_temp_grouped);
                    xvalues = table_header_phenotype_name(8:17);
                    xvalues =  clean_class_pair_names(xvalues);

                    if(max(cdata(cdata>0))>0)
                        [cdata_grouped,colorbar_ticks,colorbar_tick_labels, colorbar_map] = categorise_pvalues (cdata);
                        h=heatmap(xvalues,yvalues,cdata_grouped,'CellLabelColor','none');
                        colormap(colorbar_map);
                        set(gca,'XData',xvalues,'FontSize',6);
                        set(gca,'YData',yvalues,'FontSize',yfontsize+4);
                        axs = struct(gca);
                        cb = axs.Colorbar;
                        cb.Ticks = colorbar_ticks;
                        cb.TickLabels = colorbar_tick_labels;
                        cb.FontSize = 10;
                        title({strcat('P-value:',32,title_string,32,32,'Ultivue only (Across HE Prediction Pairs)');strcat(char(detection_method_name_list(detection_name_index)),',',32,'Count:',32,num2str(length(yvalues),'%d'))});
                        xlabel('Class Pairs');
                        ylabel(ylabel_string);
                        set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.

                        print(fig, '-djpeg',strrep(output_plot_file_name_phenotype_name,'_heatmap.jpg','_Ultivue_prediction_pvalue_heatmap.jpg'), '-r400');
                    end
                    close all;


                    close all;
                    fig = figure(1);

                    table_temp_grouped =table_phenotype_name_count_ultivue_p(:,[1,18:19]);
                    table_temp_grouped = clean_pvalue_table(table_temp_grouped);
                    row_index_non_zero = (table_temp_grouped.Count_All>0);
                    table_temp_grouped = table_temp_grouped(row_index_non_zero,:);
                    table_temp_grouped = sortrows(table_temp_grouped,"Count_All",'descend');

                    yvalues = table2array(table_temp_grouped(:,1));
                    table_temp_grouped = table_temp_grouped(:,2:end-1); %remove first and last column
                    switch string(phenotype_type_list(type_index))
                        case "Cell Density (#cells/mm^2)"
                            yvalues = strrep(yvalues,'_density','');
                        case "Mean of Neighbour Density (#cells/mm^2)"
                            yvalues = strrep(yvalues,'_Mean_of_Neighbour_Density','');
                        case "Mean of Mean Neighbour Distance (Micron)"
                            yvalues = strrep(yvalues,'_Mean_of_Mean_Neighbour_Distance_','');
                        case "Mean of Nearest Neighbour Distance (Micron)"
                            yvalues = strrep(yvalues,'_Mean_of_Nearest_Neighbour_Distance_','');

                    end
                    yvalues = strrep(yvalues,'_',' ');
                    cdata =  table2array(table_temp_grouped);
                    xvalues = table_header_phenotype_name(18:19);
                    xvalues =  clean_class_pair_names(xvalues);

                    if(max(cdata(cdata>0))>0)
                        [cdata_grouped,colorbar_ticks,colorbar_tick_labels, colorbar_map] = categorise_pvalues (cdata);
                        h=heatmap(xvalues,yvalues,cdata_grouped,'CellLabelColor','none');
                        colormap(colorbar_map);
                        set(gca,'XData',xvalues,'FontSize',6);
                        set(gca,'YData',yvalues,'FontSize',yfontsize+4);
                        axs = struct(gca);
                        cb = axs.Colorbar;
                        cb.Ticks = colorbar_ticks;
                        cb.TickLabels = colorbar_tick_labels;
                        cb.FontSize = 10;
                        title({strcat('P-value:',32,title_string,32,32,'Ultivue only (Across Metastasis/Local Recurrence Pairs)');strcat(char(detection_method_name_list(detection_name_index)),',',32,'Count:',32,num2str(length(yvalues),'%d'))});
                        xlabel('Class Pairs');
                        ylabel(ylabel_string);
                        set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.

                        print(fig, '-djpeg',strrep(output_plot_file_name_phenotype_name,'_heatmap.jpg','_Ultivue_metastasis_recurrence_pvalue_heatmap.jpg'), '-r400');
                    end
                    close all;



                case {"Mean of Neighbour Density (#cells/mm^2)","Mean of Mean Neighbour Distance (Micron)","Mean of Nearest Neighbour Distance (Micron)"}
                    phenotype_list_panck = phenotype_list_t(contains(phenotype_list_t,'from_panCK_Exclusive'));
                    phenotype_list_not_panck = phenotype_list_t(~contains(phenotype_list_t,'from_panCK_Exclusive'));
                    clear temp_table row_table_1 row_table_1_p
                    table_phenotype_name_count =  cell2table(cell(0,length(table_header_phenotype_name)), 'VariableNames', table_header_phenotype_name);
                    table_phenotype_name_p =  cell2table(cell(0,length(table_header_phenotype_name_p)), 'VariableNames', table_header_phenotype_name_p);
                    for phenotype_index = 1:length(phenotype_list_panck)
                        row_table_1{1} =  phenotype_list_panck(phenotype_index);
                        row_table_1_p{1} =  phenotype_list_panck(phenotype_index);

                        row_index_p = (string(consolidated_statistics_table_t.Phenotype_Name) == string(phenotype_list_panck(phenotype_index)));
                        consolidated_statistics_table_t2 = consolidated_statistics_table_t(row_index_p,:);
                        for pair_index = 1:length(pair_list)
                            row_table_1{pair_index+1} =  0;
                            row_table_1_p{pair_index+1} =  NaN;
                            row_index = (string(consolidated_statistics_table_t2.Pair) == string(pair_list(pair_index)));
                            if(sum(row_index(:)== 1))
                                temp_table_t = consolidated_statistics_table_t2(row_index,:);
                                row_table_1{pair_index+1} =  height(temp_table_t);
                                row_table_1_p{pair_index+1} = [temp_table_t.P_value];
                            end
                        end
                        row_table_1{length(pair_list)+2} = height(consolidated_statistics_table_t2);
                        row_table_1_p{length(pair_list)+2} = height(consolidated_statistics_table_t2);
                        temp_table = cell2table(row_table_1,'VariableNames',table_header_phenotype_name);
                        temp_table_p = cell2table(row_table_1_p,'VariableNames',table_header_phenotype_name_p);
                        table_phenotype_name_count = [table_phenotype_name_count;temp_table];
                        table_phenotype_name_p = [table_phenotype_name_p;temp_table_p];
                        clear temp_table row_table_1
                    end
                    table_phenotype_name_count_panck =sortrows(table_phenotype_name_count,"Count_All",'descend');
                    table_phenotype_name_p_panck =sortrows(table_phenotype_name_p,"Count_All",'descend');

                    table_phenotype_name_count =  cell2table(cell(0,length(table_header_phenotype_name)), 'VariableNames', table_header_phenotype_name);
                    table_phenotype_name_p =  cell2table(cell(0,length(table_header_phenotype_name_p)), 'VariableNames', table_header_phenotype_name_p);
                    clear temp_table row_table_1
                    for phenotype_index = 1:length(phenotype_list_not_panck)
                        row_table_1{1} =  phenotype_list_not_panck(phenotype_index);
                        row_table_1_p{1} =  phenotype_list_not_panck(phenotype_index);
                        row_index_p = (string(consolidated_statistics_table_t.Phenotype_Name) == string(phenotype_list_not_panck(phenotype_index)));
                        consolidated_statistics_table_t2 = consolidated_statistics_table_t(row_index_p,:);
                        for pair_index = 1:length(pair_list)
                            row_table_1{pair_index+1} =  0;
                            row_table_1_p{pair_index+1} =  NaN;
                            row_index = (string(consolidated_statistics_table_t2.Pair) == string(pair_list(pair_index)));
                            if(sum(row_index(:)== 1))
                                temp_table_t = consolidated_statistics_table_t2(row_index,:);
                                row_table_1{pair_index+1} =  height(temp_table_t);
                                row_table_1_p{pair_index+1} = [temp_table_t.P_value];
                            end
                        end
                        row_table_1{length(pair_list)+2} = height(consolidated_statistics_table_t2);
                        row_table_1_p{length(pair_list)+2} = height(consolidated_statistics_table_t2);
                        temp_table = cell2table(row_table_1,'VariableNames',table_header_phenotype_name);
                        temp_table_p = cell2table(row_table_1_p,'VariableNames',table_header_phenotype_name_p);
                        table_phenotype_name_count = [table_phenotype_name_count;temp_table];
                        table_phenotype_name_p = [table_phenotype_name_p;temp_table_p];
                        clear temp_table row_table_1
                    end

                    table_phenotype_name_count_not_panck =sortrows(table_phenotype_name_count,"Count_All",'descend');
                    table_phenotype_name_p_not_panck =sortrows(table_phenotype_name_p,"Count_All",'descend');

                    clear table_phenotype_name_count table_phenotype_name_p ;

                    %In PanCK figures
                    close all;
                    fig = figure(1);
                    cdata =  table2array(table_phenotype_name_count_panck(:,2:end-1));
                    xvalues = table_header_phenotype_name(2:end-1);
                    xvalues =  clean_class_pair_names(xvalues);
                    yvalues = table2array(table_phenotype_name_count_panck(:,1));
                    yvalues = strrep(yvalues,'_Mean_of_Neighbour_Density','');
                    yvalues = strrep(yvalues,'_Mean_of_Mean_Neighbour_Distance_','');
                    yvalues = strrep(yvalues,'_Mean_of_Nearest_Neighbour_Distance_','');
                    yvalues = strrep(yvalues,'_',' ');

                    if(max(cdata(cdata>0))>0)
                        h=heatmap(xvalues,yvalues,cdata,'CellLabelColor','none');
                        colormap([1 1 1; 1 0 0]); %colormap([0 0 0; 1 1 1]);
                        set(gca,'XData',xvalues,'FontSize',6);
                        set(gca,'YData',yvalues,'FontSize',yfontsize+2);
                        axs = struct(gca);
                        cb = axs.Colorbar;
                        cb.Ticks = [0.25,0.75];
                        cb.TickLabels = {'ns','p<0.05'}; cb.FontSize = 10;
                        title({strcat(title_string,32,32,'In panCK Exclusive Neighbourhood');strcat(char(detection_method_name_list(detection_name_index)),',',32,'Count:',32,num2str(length(yvalues),'%d'))});
                        xlabel('Class Pairs');
                        ylabel(ylabel_string);
                        set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
                        print(fig, '-djpeg',strrep(output_plot_file_name_phenotype_name,'_heatmap.jpg','_from_panCK_Exclusive_heatmap.jpg'), '-r400');
                    end

                    %Grading
                    close all;
                    fig = figure(1);
                    table_temp_grouped =sortrows(table_phenotype_name_count_panck(:,1:7),"Count_7(3+4)_7(4+3)",'descend'); % Count_7(3+4)_7(4+3)
                    table_temp_grouped.Sum = sum(table_temp_grouped{:,2:end},2);
                    row_index_non_zero = (table_temp_grouped.Sum>0);
                    table_temp_grouped = table_temp_grouped(row_index_non_zero,:);
                    table_temp_grouped = sortrows(table_temp_grouped,"Sum",'descend');

                    yvalues = table2array(table_temp_grouped(:,1));
                    table_temp_grouped = table_temp_grouped(:,2:end-1); %remove first and last column
                    switch string(phenotype_type_list(type_index))
                        case "Cell Density (#cells/mm^2)"
                            yvalues = strrep(yvalues,'_density','');
                        case "Mean of Neighbour Density (#cells/mm^2)"
                            yvalues = strrep(yvalues,'_Mean_of_Neighbour_Density','');
                        case "Mean of Mean Neighbour Distance (Micron)"
                            yvalues = strrep(yvalues,'_Mean_of_Mean_Neighbour_Distance_','');
                        case "Mean of Nearest Neighbour Distance (Micron)"
                            yvalues = strrep(yvalues,'_Mean_of_Nearest_Neighbour_Distance_','');
                    end
                    yvalues = strrep(yvalues,'_',' ');

                    cdata =  table2array(table_temp_grouped);
                    xvalues = table_header_phenotype_name(2:7);
                    xvalues =  clean_class_pair_names(xvalues);

                    if(max(cdata(cdata>0))>0)
                        h=heatmap(xvalues,yvalues,cdata,'CellLabelColor','none');
                        colormap([1 1 1; 1 0 0]); %colormap([0 0 0; 1 1 1]);
                        set(gca,'XData',xvalues,'FontSize',6);
                        set(gca,'YData',yvalues,'FontSize',yfontsize+2);
                        axs = struct(gca);
                        cb = axs.Colorbar;
                        cb.Ticks = [0.25,0.75];
                        cb.TickLabels = {'ns','p<0.05'}; cb.FontSize = 10;
                        title({strcat(title_string,32,32,'In panCK Exclusive Neighbourhood (Across Grading - Gleason Score - Pairs)');strcat(char(detection_method_name_list(detection_name_index)),',',32,'Count:',32,num2str(length(yvalues),'%d'))});
                        xlabel('Class Pairs');
                        ylabel(ylabel_string);
                        set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
                        print(fig, '-djpeg',strrep(output_plot_file_name_phenotype_name,'_heatmap.jpg','_from_panCK_Exclusive_grading_heatmap.jpg'), '-r400');
                    end

                    %Prediction

                    close all;
                    fig = figure(1);
                    table_temp_grouped =sortrows(table_phenotype_name_count_panck(:,[1,8:17]),"Count_HE_G3_HE_G4",'descend'); % Count_HE_G3_HE_G4
                    table_temp_grouped.Sum = sum(table_temp_grouped{:,2:end},2);
                    row_index_non_zero = (table_temp_grouped.Sum>0);
                    table_temp_grouped = table_temp_grouped(row_index_non_zero,:);
                    table_temp_grouped = sortrows(table_temp_grouped,"Sum",'descend');

                    yvalues = table2array(table_temp_grouped(:,1));
                    table_temp_grouped = table_temp_grouped(:,2:end-1); %remove first and last column


                    switch string(phenotype_type_list(type_index))
                        case "Cell Density (#cells/mm^2)"
                            yvalues = strrep(yvalues,'_density','');
                        case "Mean of Neighbour Density (#cells/mm^2)"
                            yvalues = strrep(yvalues,'_Mean_of_Neighbour_Density','');
                        case "Mean of Mean Neighbour Distance (Micron)"
                            yvalues = strrep(yvalues,'_Mean_of_Mean_Neighbour_Distance_','');
                        case "Mean of Nearest Neighbour Distance (Micron)"
                            yvalues = strrep(yvalues,'_Mean_of_Nearest_Neighbour_Distance_','');

                    end
                    yvalues = strrep(yvalues,'_',' ');
                    cdata =  table2array(table_temp_grouped);
                    xvalues = table_header_phenotype_name(8:17);
                    xvalues =  clean_class_pair_names(xvalues);
                    if(max(cdata(cdata>0))>0)
                        h=heatmap(xvalues,yvalues,cdata,'CellLabelColor','none');
                        colormap([1 1 1; 1 0 0]); %colormap([0 0 0; 1 1 1]);
                        set(gca,'XData',xvalues,'FontSize',6);
                        set(gca,'YData',yvalues,'FontSize',yfontsize+2);
                        axs = struct(gca);
                        cb = axs.Colorbar;
                        cb.Ticks = [0.25,0.75];
                        cb.TickLabels = {'ns','p<0.05'}; cb.FontSize = 10;
                        title({strcat(title_string,32,32,'In panCK Exclusive Neighbourhood (Across HE Prediction Pairs)');strcat(char(detection_method_name_list(detection_name_index)),',',32,'Count:',32,num2str(length(yvalues),'%d'))});
                        xlabel('Class Pairs');
                        ylabel(ylabel_string);
                        set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
                        print(fig, '-djpeg',strrep(output_plot_file_name_phenotype_name,'_heatmap.jpg','_from_panCK_Exclusive_prediction_heatmap.jpg'), '-r400');
                    end




                    %Metas

                    close all;
                    fig = figure(1);
                    table_temp_grouped =table_phenotype_name_count_panck(:,[1,18:19]);
                    table_temp_grouped.Sum = sum(table_temp_grouped{:,2:end},2);
                    row_index_non_zero = (table_temp_grouped.Sum>0);
                    table_temp_grouped = table_temp_grouped(row_index_non_zero,:);
                    table_temp_grouped = sortrows(table_temp_grouped,"Sum",'descend');

                    yvalues = table2array(table_temp_grouped(:,1));
                    table_temp_grouped = table_temp_grouped(:,2:end-1); %remove first and last column


                    switch string(phenotype_type_list(type_index))
                        case "Cell Density (#cells/mm^2)"
                            yvalues = strrep(yvalues,'_density','');
                        case "Mean of Neighbour Density (#cells/mm^2)"
                            yvalues = strrep(yvalues,'_Mean_of_Neighbour_Density','');
                        case "Mean of Mean Neighbour Distance (Micron)"
                            yvalues = strrep(yvalues,'_Mean_of_Mean_Neighbour_Distance_','');
                        case "Mean of Nearest Neighbour Distance (Micron)"
                            yvalues = strrep(yvalues,'_Mean_of_Nearest_Neighbour_Distance_','');

                    end
                    yvalues = strrep(yvalues,'_',' ');
                    cdata =  table2array(table_temp_grouped);
                    xvalues = table_header_phenotype_name(18:19);
                    xvalues =  clean_class_pair_names(xvalues);
                    if(max(cdata(cdata>0))>0)
                        h=heatmap(xvalues,yvalues,cdata,'CellLabelColor','none');
                        colormap([1 1 1; 1 0 0]); %colormap([0 0 0; 1 1 1]);
                        set(gca,'XData',xvalues,'FontSize',6);
                        set(gca,'YData',yvalues,'FontSize',yfontsize+2);
                        axs = struct(gca);
                        cb = axs.Colorbar;
                        cb.Ticks = [0.25,0.75];
                        cb.TickLabels = {'ns','p<0.05'}; cb.FontSize = 10;
                        title({strcat(title_string,32,32,'In panCK Exclusive Neighbourhood (Across Metastasis/Local Recurrence Pairs)');strcat(char(detection_method_name_list(detection_name_index)),',',32,'Count:',32,num2str(length(yvalues),'%d'))});
                        xlabel('Class Pairs');
                        ylabel(ylabel_string);
                        set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
                        print(fig, '-djpeg',strrep(output_plot_file_name_phenotype_name,'_heatmap.jpg','_from_panCK_Exclusive_metastasis_recurrence_heatmap.jpg'), '-r400');
                    end



                    %NOT In PanCK figures
                    close all;
                    fig = figure(1);
                    cdata =  table2array(table_phenotype_name_count_not_panck(:,2:end-1));
                    xvalues = table_header_phenotype_name(2:end-1);
                    xvalues =  clean_class_pair_names(xvalues);
                    yvalues = table2array(table_phenotype_name_count_not_panck(:,1));
                    yvalues = strrep(yvalues,'_Mean_of_Neighbour_Density','');
                    yvalues = strrep(yvalues,'_Mean_of_Mean_Neighbour_Distance_','');
                    yvalues = strrep(yvalues,'_Mean_of_Nearest_Neighbour_Distance_','');
                    yvalues = strrep(yvalues,'_',' ');

                    if(max(cdata(cdata>0))>0)
                        h=heatmap(xvalues,yvalues,cdata,'CellLabelColor','none');
                        colormap([1 1 1; 1 0 0]); %colormap([0 0 0; 1 1 1]);
                        set(gca,'XData',xvalues,'FontSize',6);
                        set(gca,'YData',yvalues,'FontSize',yfontsize+1);
                        axs = struct(gca);
                        cb = axs.Colorbar;
                        cb.Ticks = [0.25,0.75];
                        cb.TickLabels = {'ns','p<0.05'}; cb.FontSize = 10;
                        title({strcat(title_string,32,32,'NOT In panCK Exclusive Neighbourhood');strcat(char(detection_method_name_list(detection_name_index)),',',32,'Count:',32,num2str(length(yvalues),'%d'))});
                        xlabel('Class Pairs');
                        ylabel(ylabel_string);
                        set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
                        print(fig, '-djpeg',strrep(output_plot_file_name_phenotype_name,'_heatmap.jpg','_not_from_panCK_Exclusive_heatmap.jpg'), '-r400');
                    end
                    %Grading
                    close all;

                    fig = figure(1);
                    table_temp_grouped =sortrows(table_phenotype_name_count_not_panck(:,1:7),"Count_7(3+4)_7(4+3)",'descend'); % Count_7(3+4)_7(4+3)
                    table_temp_grouped.Sum = sum(table_temp_grouped{:,2:end},2);
                    row_index_non_zero = (table_temp_grouped.Sum>0);
                    table_temp_grouped = table_temp_grouped(row_index_non_zero,:);
                    table_temp_grouped = sortrows(table_temp_grouped,"Sum",'descend');

                    yvalues = table2array(table_temp_grouped(:,1));
                    table_temp_grouped = table_temp_grouped(:,2:end-1); %remove first and last column

                    switch string(phenotype_type_list(type_index))
                        case "Cell Density (#cells/mm^2)"
                            yvalues = strrep(yvalues,'_density','');
                        case "Mean of Neighbour Density (#cells/mm^2)"
                            yvalues = strrep(yvalues,'_Mean_of_Neighbour_Density','');
                        case "Mean of Mean Neighbour Distance (Micron)"
                            yvalues = strrep(yvalues,'_Mean_of_Mean_Neighbour_Distance_','');
                        case "Mean of Nearest Neighbour Distance (Micron)"
                            yvalues = strrep(yvalues,'_Mean_of_Nearest_Neighbour_Distance_','');

                    end
                    yvalues = strrep(yvalues,'_',' ');
                    cdata =  table2array(table_temp_grouped);
                    xvalues = table_header_phenotype_name(2:7);
                    xvalues =  clean_class_pair_names(xvalues);

                    if(max(cdata(cdata>0))>0)
                        h=heatmap(xvalues,yvalues,cdata,'CellLabelColor','none');
                        colormap([1 1 1; 1 0 0]); %colormap([0 0 0; 1 1 1]);
                        set(gca,'XData',xvalues,'FontSize',6);
                        set(gca,'YData',yvalues,'FontSize',yfontsize+1);
                        axs = struct(gca);
                        cb = axs.Colorbar;
                        cb.Ticks = [0.25,0.75];
                        cb.TickLabels = {'ns','p<0.05'}; cb.FontSize = 10;
                        title({strcat(title_string,32,32,'NOT In panCK Exclusive Neighbourhood (Across Grading - Gleason Score - Pairs)');strcat(char(detection_method_name_list(detection_name_index)),',',32,'Count:',32,num2str(length(yvalues),'%d'))});
                        xlabel('Class Pairs');
                        ylabel(ylabel_string);
                        set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
                        print(fig, '-djpeg',strrep(output_plot_file_name_phenotype_name,'_heatmap.jpg','_not_from_panCK_Exclusive_grading_heatmap.jpg'), '-r400');
                    end
                    close all;
                    %Prediction

                    close all;
                    fig = figure(1);
                    table_temp_grouped =sortrows(table_phenotype_name_count_not_panck(:,[1,8:17]),"Count_HE_G3_HE_G4",'descend'); % Count_HE_G3_HE_G4
                    table_temp_grouped.Sum = sum(table_temp_grouped{:,2:end},2);
                    row_index_non_zero = (table_temp_grouped.Sum>0);
                    table_temp_grouped = table_temp_grouped(row_index_non_zero,:);
                    table_temp_grouped = sortrows(table_temp_grouped,"Sum",'descend');

                    yvalues = table2array(table_temp_grouped(:,1));
                    table_temp_grouped = table_temp_grouped(:,2:end-1); %remove first and last column
                    switch string(phenotype_type_list(type_index))
                        case "Cell Density (#cells/mm^2)"
                            yvalues = strrep(yvalues,'_density','');
                        case "Mean of Neighbour Density (#cells/mm^2)"
                            yvalues = strrep(yvalues,'_Mean_of_Neighbour_Density','');
                        case "Mean of Mean Neighbour Distance (Micron)"
                            yvalues = strrep(yvalues,'_Mean_of_Mean_Neighbour_Distance_','');
                        case "Mean of Nearest Neighbour Distance (Micron)"
                            yvalues = strrep(yvalues,'_Mean_of_Nearest_Neighbour_Distance_','');
                    end
                    yvalues = strrep(yvalues,'_',' ');
                    cdata =  table2array(table_temp_grouped);
                    xvalues = table_header_phenotype_name(8:17);
                    xvalues =  clean_class_pair_names(xvalues);

                    if(max(cdata(cdata>0))>0)
                        h=heatmap(xvalues,yvalues,cdata,'CellLabelColor','none');
                        colormap([1 1 1; 1 0 0]); %colormap([0 0 0; 1 1 1]);
                        set(gca,'XData',xvalues,'FontSize',6);
                        set(gca,'YData',yvalues,'FontSize',yfontsize+1);
                        axs = struct(gca);
                        cb = axs.Colorbar;
                        cb.Ticks = [0.25,0.75];
                        cb.TickLabels = {'ns','p<0.05'}; cb.FontSize = 10;
                        title({strcat(title_string,32,32,'NOT In panCK Exclusive Neighbourhood (Across HE Prediction Pairs)');strcat(char(detection_method_name_list(detection_name_index)),',',32,'Count:',32,num2str(length(yvalues),'%d'))});
                        xlabel('Class Pairs');
                        ylabel(ylabel_string);
                        set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
                        print(fig, '-djpeg',strrep(output_plot_file_name_phenotype_name,'_heatmap.jpg','_not_from_panCK_Exclusive_prediction_heatmap.jpg'), '-r400');
                    end
                    close all;

                    %Prediction

                    close all;
                    fig = figure(1);
                    table_temp_grouped =table_phenotype_name_count_not_panck(:,[1,18:19]);
                    table_temp_grouped.Sum = sum(table_temp_grouped{:,2:end},2);
                    row_index_non_zero = (table_temp_grouped.Sum>0);
                    table_temp_grouped = table_temp_grouped(row_index_non_zero,:);
                    table_temp_grouped = sortrows(table_temp_grouped,"Sum",'descend');

                    yvalues = table2array(table_temp_grouped(:,1));
                    table_temp_grouped = table_temp_grouped(:,2:end-1); %remove first and last column
                    switch string(phenotype_type_list(type_index))
                        case "Cell Density (#cells/mm^2)"
                            yvalues = strrep(yvalues,'_density','');
                        case "Mean of Neighbour Density (#cells/mm^2)"
                            yvalues = strrep(yvalues,'_Mean_of_Neighbour_Density','');
                        case "Mean of Mean Neighbour Distance (Micron)"
                            yvalues = strrep(yvalues,'_Mean_of_Mean_Neighbour_Distance_','');
                        case "Mean of Nearest Neighbour Distance (Micron)"
                            yvalues = strrep(yvalues,'_Mean_of_Nearest_Neighbour_Distance_','');
                    end
                    yvalues = strrep(yvalues,'_',' ');
                    cdata =  table2array(table_temp_grouped);
                    xvalues = table_header_phenotype_name(18:19);
                    xvalues =  clean_class_pair_names(xvalues);

                    if(max(cdata(cdata>0))>0)
                        h=heatmap(xvalues,yvalues,cdata,'CellLabelColor','none');
                        colormap([1 1 1; 1 0 0]); %colormap([0 0 0; 1 1 1]);
                        set(gca,'XData',xvalues,'FontSize',6);
                        set(gca,'YData',yvalues,'FontSize',yfontsize+1);
                        axs = struct(gca);
                        cb = axs.Colorbar;
                        cb.Ticks = [0.25,0.75];
                        cb.TickLabels = {'ns','p<0.05'}; cb.FontSize = 10;
                        title({strcat(title_string,32,32,'NOT In panCK Exclusive Neighbourhood (Across Metastasis/Local Recurrence Pairs)');strcat(char(detection_method_name_list(detection_name_index)),',',32,'Count:',32,num2str(length(yvalues),'%d'))});
                        xlabel('Class Pairs');
                        ylabel(ylabel_string);
                        set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
                        print(fig, '-djpeg',strrep(output_plot_file_name_phenotype_name,'_heatmap.jpg','_not_from_panCK_Exclusive_metastasis_recurrence_heatmap.jpg'), '-r400');
                    end
                    close all;


                    %In PanCK figures
                    close all;
                    fig = figure(1);
                    cdata =  table2array(table_phenotype_name_p_panck(:,2:end-1));
                    xvalues = table_header_phenotype_name(2:end-1);
                    xvalues =  clean_class_pair_names(xvalues);
                    yvalues = table2array(table_phenotype_name_p_panck(:,1));
                    yvalues = strrep(yvalues,'_Mean_of_Neighbour_Density','');
                    yvalues = strrep(yvalues,'_Mean_of_Mean_Neighbour_Distance_','');
                    yvalues = strrep(yvalues,'_Mean_of_Nearest_Neighbour_Distance_','');
                    yvalues = strrep(yvalues,'_',' ');

                    if(max(cdata(cdata>0))>0)
                        [cdata_grouped,colorbar_ticks,colorbar_tick_labels, colorbar_map] = categorise_pvalues (cdata);
                        h=heatmap(xvalues,yvalues,cdata_grouped,'CellLabelColor','none');
                        colormap(colorbar_map);
                        set(gca,'XData',xvalues,'FontSize',6);
                        set(gca,'YData',yvalues,'FontSize',yfontsize+4);
                        axs = struct(gca);
                        cb = axs.Colorbar;
                        cb.Ticks = colorbar_ticks;
                        cb.TickLabels = colorbar_tick_labels;
                        cb.FontSize = 10;
                        title({strcat('P-value:',32,title_string,32,32,'In panCK Exclusive Neighbourhood');strcat(char(detection_method_name_list(detection_name_index)),',',32,'Count:',32,num2str(length(yvalues),'%d'))});
                        xlabel('Class Pairs');
                        ylabel(ylabel_string);
                        set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
                        print(fig, '-djpeg',strrep(output_plot_file_name_phenotype_name,'_heatmap.jpg','_from_panCK_Exclusive_pvalue_heatmap.jpg'), '-r400');
                    end

                    %Grading
                    close all;
                    fig = figure(1);
                    table_temp_grouped =sortrows(table_phenotype_name_p_panck(:,[1:7,end]),"Pvalue_7(3+4)_7(4+3)",'descend'); % Pvalue_7(3+4)_7(4+3)
                    table_temp_grouped = clean_pvalue_table(table_temp_grouped);
                    row_index_non_zero = (table_temp_grouped.Count_All>0);
                    table_temp_grouped = table_temp_grouped(row_index_non_zero,:);
                    table_temp_grouped = sortrows(table_temp_grouped,"Count_All",'descend');

                    yvalues = table2array(table_temp_grouped(:,1));
                    table_temp_grouped = table_temp_grouped(:,2:end-1); %remove first and last column
                    switch string(phenotype_type_list(type_index))
                        case "Cell Density (#cells/mm^2)"
                            yvalues = strrep(yvalues,'_density','');
                        case "Mean of Neighbour Density (#cells/mm^2)"
                            yvalues = strrep(yvalues,'_Mean_of_Neighbour_Density','');
                        case "Mean of Mean Neighbour Distance (Micron)"
                            yvalues = strrep(yvalues,'_Mean_of_Mean_Neighbour_Distance_','');
                        case "Mean of Nearest Neighbour Distance (Micron)"
                            yvalues = strrep(yvalues,'_Mean_of_Nearest_Neighbour_Distance_','');
                    end
                    yvalues = strrep(yvalues,'_',' ');

                    cdata =  table2array(table_temp_grouped);
                    xvalues = table_header_phenotype_name(2:7);
                    xvalues =  clean_class_pair_names(xvalues);

                    if(max(cdata(cdata>0))>0)
                        [cdata_grouped,colorbar_ticks,colorbar_tick_labels, colorbar_map] = categorise_pvalues (cdata);
                        h=heatmap(xvalues,yvalues,cdata_grouped,'CellLabelColor','none');
                        colormap(colorbar_map);
                        set(gca,'XData',xvalues,'FontSize',6);
                        set(gca,'YData',yvalues,'FontSize',yfontsize+4);
                        axs = struct(gca);
                        cb = axs.Colorbar;
                        cb.Ticks = colorbar_ticks;
                        cb.TickLabels = colorbar_tick_labels;
                        cb.FontSize = 10;
                        title({strcat('P-value:',32,title_string,32,32,'In panCK Exclusive Neighbourhood (Across Grading - Gleason Score - Pairs)');strcat(char(detection_method_name_list(detection_name_index)),',',32,'Count:',32,num2str(length(yvalues),'%d'))});
                        xlabel('Class Pairs');
                        ylabel(ylabel_string);
                        set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
                        print(fig, '-djpeg',strrep(output_plot_file_name_phenotype_name,'_heatmap.jpg','_from_panCK_Exclusive_grading_pvalue_heatmap.jpg'), '-r400');
                    end


                    %Prediction
                    close all;
                    fig = figure(1);
                    table_temp_grouped =sortrows(table_phenotype_name_p_panck(:,[1,8:17,end]),"Pvalue_HE_G3_HE_G4",'descend'); % Pvalue_HE_G3_HE_G4
                    table_temp_grouped = clean_pvalue_table(table_temp_grouped);
                    row_index_non_zero = (table_temp_grouped.Count_All>0);
                    table_temp_grouped = table_temp_grouped(row_index_non_zero,:);
                    table_temp_grouped = sortrows(table_temp_grouped,"Count_All",'descend');

                    yvalues = table2array(table_temp_grouped(:,1));
                    table_temp_grouped = table_temp_grouped(:,2:end-1); %remove first and last column


                    switch string(phenotype_type_list(type_index))
                        case "Cell Density (#cells/mm^2)"
                            yvalues = strrep(yvalues,'_density','');
                        case "Mean of Neighbour Density (#cells/mm^2)"
                            yvalues = strrep(yvalues,'_Mean_of_Neighbour_Density','');
                        case "Mean of Mean Neighbour Distance (Micron)"
                            yvalues = strrep(yvalues,'_Mean_of_Mean_Neighbour_Distance_','');
                        case "Mean of Nearest Neighbour Distance (Micron)"
                            yvalues = strrep(yvalues,'_Mean_of_Nearest_Neighbour_Distance_','');

                    end
                    yvalues = strrep(yvalues,'_',' ');
                    cdata =  table2array(table_temp_grouped);
                    xvalues = table_header_phenotype_name(8:17);
                    xvalues =  clean_class_pair_names(xvalues);
                    if(max(cdata(cdata>0))>0)
                        [cdata_grouped,colorbar_ticks,colorbar_tick_labels, colorbar_map] = categorise_pvalues (cdata);
                        h=heatmap(xvalues,yvalues,cdata_grouped,'CellLabelColor','none');
                        colormap(colorbar_map);
                        set(gca,'XData',xvalues,'FontSize',6);
                        set(gca,'YData',yvalues,'FontSize',yfontsize+4);
                        axs = struct(gca);
                        cb = axs.Colorbar;
                        cb.Ticks = colorbar_ticks;
                        cb.TickLabels = colorbar_tick_labels;
                        cb.FontSize = 10;
                        title({strcat('P-value:',32,title_string,32,32,'In panCK Exclusive Neighbourhood (Across HE Prediction Pairs)');strcat(char(detection_method_name_list(detection_name_index)),',',32,'Count:',32,num2str(length(yvalues),'%d'))});
                        xlabel('Class Pairs');
                        ylabel(ylabel_string);
                        set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
                        print(fig, '-djpeg',strrep(output_plot_file_name_phenotype_name,'_heatmap.jpg','_from_panCK_Exclusive_prediction_pvalue_heatmap.jpg'), '-r400');
                    end

                    %Metastasis and Local recurrence
                    close all;
                    fig = figure(1);
                    table_temp_grouped =table_phenotype_name_p_panck(:,[1,18:19,end]);
                    table_temp_grouped = clean_pvalue_table(table_temp_grouped);
                    row_index_non_zero = (table_temp_grouped.Count_All>0);
                    table_temp_grouped = table_temp_grouped(row_index_non_zero,:);
                    table_temp_grouped = sortrows(table_temp_grouped,"Count_All",'descend');

                    yvalues = table2array(table_temp_grouped(:,1));
                    table_temp_grouped = table_temp_grouped(:,2:end-1); %remove first and last column


                    switch string(phenotype_type_list(type_index))
                        case "Cell Density (#cells/mm^2)"
                            yvalues = strrep(yvalues,'_density','');
                        case "Mean of Neighbour Density (#cells/mm^2)"
                            yvalues = strrep(yvalues,'_Mean_of_Neighbour_Density','');
                        case "Mean of Mean Neighbour Distance (Micron)"
                            yvalues = strrep(yvalues,'_Mean_of_Mean_Neighbour_Distance_','');
                        case "Mean of Nearest Neighbour Distance (Micron)"
                            yvalues = strrep(yvalues,'_Mean_of_Nearest_Neighbour_Distance_','');

                    end
                    yvalues = strrep(yvalues,'_',' ');
                    cdata =  table2array(table_temp_grouped);
                    xvalues = table_header_phenotype_name(18:19);
                    xvalues =  clean_class_pair_names(xvalues);
                    if(max(cdata(cdata>0))>0)
                        [cdata_grouped,colorbar_ticks,colorbar_tick_labels, colorbar_map] = categorise_pvalues (cdata);
                        h=heatmap(xvalues,yvalues,cdata_grouped,'CellLabelColor','none');
                        colormap(colorbar_map);
                        set(gca,'XData',xvalues,'FontSize',6);
                        set(gca,'YData',yvalues,'FontSize',yfontsize+4);
                        axs = struct(gca);
                        cb = axs.Colorbar;
                        cb.Ticks = colorbar_ticks;
                        cb.TickLabels = colorbar_tick_labels;
                        cb.FontSize = 10;
                        title({strcat('P-value:',32,title_string,32,32,'In panCK Exclusive Neighbourhood (Across Metastasis/Local Recurrence Pairs)');strcat(char(detection_method_name_list(detection_name_index)),',',32,'Count:',32,num2str(length(yvalues),'%d'))});
                        xlabel('Class Pairs');
                        ylabel(ylabel_string);
                        set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
                        print(fig, '-djpeg',strrep(output_plot_file_name_phenotype_name,'_heatmap.jpg','_from_panCK_Exclusive_metastasis_recurrence_pvalue_heatmap.jpg'), '-r400');
                    end




                    %NOT In PanCK figures
                    close all;
                    fig = figure(1);
                    cdata =  table2array(table_phenotype_name_p_not_panck(:,2:end-1));
                    xvalues = table_header_phenotype_name(2:end-1);
                    xvalues =  clean_class_pair_names(xvalues);
                    yvalues = table2array(table_phenotype_name_p_not_panck(:,1));
                    yvalues = strrep(yvalues,'_Mean_of_Neighbour_Density','');
                    yvalues = strrep(yvalues,'_Mean_of_Mean_Neighbour_Distance_','');
                    yvalues = strrep(yvalues,'_Mean_of_Nearest_Neighbour_Distance_','');
                    yvalues = strrep(yvalues,'_',' ');

                    if(max(cdata(cdata>0))>0)
                        [cdata_grouped,colorbar_ticks,colorbar_tick_labels, colorbar_map] = categorise_pvalues (cdata);
                        h=heatmap(xvalues,yvalues,cdata_grouped,'CellLabelColor','none');
                        colormap(colorbar_map);
                        set(gca,'XData',xvalues,'FontSize',6);
                        set(gca,'YData',yvalues,'FontSize',yfontsize+4);
                        axs = struct(gca);
                        cb = axs.Colorbar;
                        cb.Ticks = colorbar_ticks;
                        cb.TickLabels = colorbar_tick_labels;
                        cb.FontSize = 10;
                        title({strcat('P-value:',32,title_string,32,32,'NOT In panCK Exclusive Neighbourhood');strcat(char(detection_method_name_list(detection_name_index)),',',32,'Count:',32,num2str(length(yvalues),'%d'))});
                        xlabel('Class Pairs');
                        ylabel(ylabel_string);
                        set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
                        print(fig, '-djpeg',strrep(output_plot_file_name_phenotype_name,'_heatmap.jpg','_not_from_panCK_Exclusive_pvalue_heatmap.jpg'), '-r400');
                    end

                    %Grading
                    close all;


                    fig = figure(1);
                    table_temp_grouped =sortrows(table_phenotype_name_p_not_panck(:,[1:7,end]),"Pvalue_7(3+4)_7(4+3)",'descend'); % Pvalue_7(3+4)_7(4+3)
                    table_temp_grouped = clean_pvalue_table(table_temp_grouped);
                    row_index_non_zero = (table_temp_grouped.Count_All>0);
                    table_temp_grouped = table_temp_grouped(row_index_non_zero,:);
                    table_temp_grouped = sortrows(table_temp_grouped,"Count_All",'descend');

                    yvalues = table2array(table_temp_grouped(:,1));
                    table_temp_grouped = table_temp_grouped(:,2:end-1); %remove first and last column

                    switch string(phenotype_type_list(type_index))
                        case "Cell Density (#cells/mm^2)"
                            yvalues = strrep(yvalues,'_density','');
                        case "Mean of Neighbour Density (#cells/mm^2)"
                            yvalues = strrep(yvalues,'_Mean_of_Neighbour_Density','');
                        case "Mean of Mean Neighbour Distance (Micron)"
                            yvalues = strrep(yvalues,'_Mean_of_Mean_Neighbour_Distance_','');
                        case "Mean of Nearest Neighbour Distance (Micron)"
                            yvalues = strrep(yvalues,'_Mean_of_Nearest_Neighbour_Distance_','');

                    end
                    yvalues = strrep(yvalues,'_',' ');
                    cdata =  table2array(table_temp_grouped);
                    xvalues = table_header_phenotype_name(2:7);
                    xvalues =  clean_class_pair_names(xvalues);

                    if(max(cdata(cdata>0))>0)
                        [cdata_grouped,colorbar_ticks,colorbar_tick_labels, colorbar_map] = categorise_pvalues (cdata);
                        h=heatmap(xvalues,yvalues,cdata_grouped,'CellLabelColor','none');
                        colormap(colorbar_map);
                        set(gca,'XData',xvalues,'FontSize',6);
                        set(gca,'YData',yvalues,'FontSize',yfontsize+4);
                        axs = struct(gca);
                        cb = axs.Colorbar;
                        cb.Ticks = colorbar_ticks;
                        cb.TickLabels = colorbar_tick_labels;
                        cb.FontSize = 10;
                        title({strcat('P-value:',32,title_string,32,32,'NOT In panCK Exclusive Neighbourhood (Across Grading - Gleason Score - Pairs)');strcat(char(detection_method_name_list(detection_name_index)),',',32,'Count:',32,num2str(length(yvalues),'%d'))});
                        xlabel('Class Pairs');
                        ylabel(ylabel_string);
                        set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
                        print(fig, '-djpeg',strrep(output_plot_file_name_phenotype_name,'_heatmap.jpg','_not_from_panCK_Exclusive_grading_pvalue_heatmap.jpg'), '-r400');
                    end
                    close all;
                    %Prediction

                    fig = figure(1);
                    table_temp_grouped =sortrows(table_phenotype_name_p_not_panck(:,[1,8:17,end]),"Pvalue_HE_G3_HE_G4",'descend'); % Pvalue_HE_G3_HE_G4
                    table_temp_grouped = clean_pvalue_table(table_temp_grouped);
                    row_index_non_zero = (table_temp_grouped.Count_All>0);
                    table_temp_grouped = table_temp_grouped(row_index_non_zero,:);
                    table_temp_grouped = sortrows(table_temp_grouped,"Count_All",'descend');

                    yvalues = table2array(table_temp_grouped(:,1));
                    table_temp_grouped = table_temp_grouped(:,2:end-1); %remove first and last column
                    switch string(phenotype_type_list(type_index))
                        case "Cell Density (#cells/mm^2)"
                            yvalues = strrep(yvalues,'_density','');
                        case "Mean of Neighbour Density (#cells/mm^2)"
                            yvalues = strrep(yvalues,'_Mean_of_Neighbour_Density','');
                        case "Mean of Mean Neighbour Distance (Micron)"
                            yvalues = strrep(yvalues,'_Mean_of_Mean_Neighbour_Distance_','');
                        case "Mean of Nearest Neighbour Distance (Micron)"
                            yvalues = strrep(yvalues,'_Mean_of_Nearest_Neighbour_Distance_','');
                    end
                    yvalues = strrep(yvalues,'_',' ');
                    cdata =  table2array(table_temp_grouped);
                    xvalues = table_header_phenotype_name(8:17);
                    xvalues =  clean_class_pair_names(xvalues);

                    if(max(cdata(cdata>0))>0)
                        [cdata_grouped,colorbar_ticks,colorbar_tick_labels, colorbar_map] = categorise_pvalues (cdata);
                        h=heatmap(xvalues,yvalues,cdata_grouped,'CellLabelColor','none');
                        colormap(colorbar_map);
                        set(gca,'XData',xvalues,'FontSize',6);
                        set(gca,'YData',yvalues,'FontSize',yfontsize+4);
                        axs = struct(gca);
                        cb = axs.Colorbar;
                        cb.Ticks = colorbar_ticks;
                        cb.TickLabels = colorbar_tick_labels;
                        cb.FontSize = 10;
                        title({strcat('P-value:',32,title_string,32,32,'NOT In panCK Exclusive Neighbourhood (Across HE Prediction Pairs)');strcat(char(detection_method_name_list(detection_name_index)),',',32,'Count:',32,num2str(length(yvalues),'%d'))});
                        xlabel('Class Pairs');
                        ylabel(ylabel_string);
                        set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
                        print(fig, '-djpeg',strrep(output_plot_file_name_phenotype_name,'_heatmap.jpg','_not_from_panCK_Exclusive_prediction_pvalue_heatmap.jpg'), '-r400');
                    end
                    close all;

                    %Prediction

                    fig = figure(1);
                    table_temp_grouped =table_phenotype_name_p_not_panck(:,[1,18:19,end]);
                    table_temp_grouped = clean_pvalue_table(table_temp_grouped);
                    row_index_non_zero = (table_temp_grouped.Count_All>0);
                    table_temp_grouped = table_temp_grouped(row_index_non_zero,:);
                    table_temp_grouped = sortrows(table_temp_grouped,"Count_All",'descend');

                    yvalues = table2array(table_temp_grouped(:,1));
                    table_temp_grouped = table_temp_grouped(:,2:end-1); %remove first and last column
                    switch string(phenotype_type_list(type_index))
                        case "Cell Density (#cells/mm^2)"
                            yvalues = strrep(yvalues,'_density','');
                        case "Mean of Neighbour Density (#cells/mm^2)"
                            yvalues = strrep(yvalues,'_Mean_of_Neighbour_Density','');
                        case "Mean of Mean Neighbour Distance (Micron)"
                            yvalues = strrep(yvalues,'_Mean_of_Mean_Neighbour_Distance_','');
                        case "Mean of Nearest Neighbour Distance (Micron)"
                            yvalues = strrep(yvalues,'_Mean_of_Nearest_Neighbour_Distance_','');
                    end
                    yvalues = strrep(yvalues,'_',' ');
                    cdata =  table2array(table_temp_grouped);
                    xvalues = table_header_phenotype_name(18:19);
                    xvalues =  clean_class_pair_names(xvalues);

                    if(max(cdata(cdata>0))>0)
                        [cdata_grouped,colorbar_ticks,colorbar_tick_labels, colorbar_map] = categorise_pvalues (cdata);
                        h=heatmap(xvalues,yvalues,cdata_grouped,'CellLabelColor','none');
                        colormap(colorbar_map);
                        set(gca,'XData',xvalues,'FontSize',6);
                        set(gca,'YData',yvalues,'FontSize',yfontsize+4);
                        axs = struct(gca);
                        cb = axs.Colorbar;
                        cb.Ticks = colorbar_ticks;
                        cb.TickLabels = colorbar_tick_labels;
                        cb.FontSize = 10;
                        title({strcat('P-value:',32,title_string,32,32,'NOT In panCK Exclusive Neighbourhood (Across Metastasis/Local Recurrence Pairs)');strcat(char(detection_method_name_list(detection_name_index)),',',32,'Count:',32,num2str(length(yvalues),'%d'))});
                        xlabel('Class Pairs');
                        ylabel(ylabel_string);
                        set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
                        print(fig, '-djpeg',strrep(output_plot_file_name_phenotype_name,'_heatmap.jpg','_not_from_panCK_Exclusive_metastasis_recurrence_pvalue_heatmap.jpg'), '-r400');
                    end
                    close all;

                    %All plots done
            end
            clear table_phenotype_name_count
        end
    end
end