%Function to plot the input phenotype table
%INPUT:
% Tissue_phenotype_table
% unit
% class_name
% phenotype_name
% output_folder_path
% detection_method_name

%OUTPUT
%All analysis plots are saved in output_folder_path according to class name
%pairs
% All rights reserved, Malay Singh, A*STAR, BII, CVPD, 2021

function plot_patient_trends(Tissue_phenotype_table,unit,class_name,phenotype_name,output_folder_path,detection_method_name)
    
    name_list=Tissue_phenotype_table.Properties.VariableNames;
    x_tic_list = name_list(2:end);
    class_name_t = class_name;
    legend_char_use =table2array(Tissue_phenotype_table(:,1))';
    legend_char_use = strrep(legend_char_use,'_','-');
    x_tic_list = strrep(x_tic_list,'_',' ');
    x_index = 1:5;
    
    class_name = strrep(class_name,' ','_');
    class_name = strrep(class_name,'+','_plus_');
    class_name = strrep(class_name,')','');
    class_name = strrep(class_name,'(','_');
    class_name = strrep(class_name,'__','_');
    
    
    kit_name_use  =  extractBefore(phenotype_name,'_');
    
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
    output_file = strcat(output_folder_path,filesep,class_name,'_',t_name ,'.jpg');
    writetable(Tissue_phenotype_table,strrep(output_file,'.jpg','.csv'));
    
    full_phenotype_name = get_full_phenotype_name( t_name,kit_name_use);
    full_phenotype_name = strrep(full_phenotype_name,'Exclusive:_','Exclusive_');
    
    full_phenotype_name = strrep(full_phenotype_name,'mean_of_min','');
    full_phenotype_name = strrep(full_phenotype_name,'mean_of_mean','');
    full_phenotype_name = strrep(full_phenotype_name,'mean_of_neighbour_density_mm','');
    full_phenotype_name = strrep(full_phenotype_name,'_',' ');
    
    
    close all;
    
    fig_patient_trend = figure(1);
    
    for row_id =1:height(Tissue_phenotype_table)
        y_vals = table2array(Tissue_phenotype_table(row_id,[2:end]));
        plot(x_index,y_vals,'MarkerSize',2); hold on;
    end
    xticks(1:length(x_tic_list));
    xlim([0.5,length(x_tic_list)+0.5]);
    set(gca,'XTickLabel',x_tic_list,'FontSize',9);
    ylabel(unit);
    xlabel('Tissue Types');
    title({strcat(detection_method_name,':',32,class_name_t,32,'Group'); strcat(char(full_phenotype_name),':-',32,unit)});
    grid on;
    
    hleg =legend(legend_char_use,'Location','eastoutside','FontSize',10,'NumColumns',1);
    title(hleg, {strcat(class_name_t, ':',32,'Patients')});
    set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
    print(fig_patient_trend, '-djpeg',output_file, '-r400');
    
    %
    %
    % %     close all;
    %     fig_patient_trend_andrew = figure(2);
    %     X = table2array(Tissue_phenotype_table(:,[2:end]));
    %     andrewsplot(X);
    %     xticks(0:1/length(x_tic_list):1);
    % %     xlim([0.5,length(x_tic_list)+0.5]);
    %     set(gca,'XTickLabel',x_tic_list,'FontSize',9);
    %     ylabel(unit);
    %     xlabel('Tissue Types');
    %     title({strcat(detection_method_name,':',32,class_name_t,32,'Group'); strcat(char(full_phenotype_name),':-',32,unit)});
    %     grid on;
    %
    %     hleg =legend(legend_char_use,'Location','eastoutside','FontSize',10,'NumColumns',1);
    %     title(hleg, {strcat(class_name_t, ':',32,'Patients')});
    %     set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
    % %     output_file2 =strrep(output_file,'.jpg','_andrew.jpg');
    %      print(fig_patient_trend_andrew, '-djpeg',strrep(output_file,'.jpg','_andrew.jpg'), '-r400');
    
    
    
    %     output_mat_file =strrep(output_file,'.jpg','.mat');
    % %     save(output_mat_file,'Tissue_phenotype_table','unit', 'legend_char_use','x_tic_list','full_phenotype_name','detection_method_name','kit_name_use', ...
    % %         'class_name_t','class_name','-v7.3');
    %     save(output_mat_file,'Tissue_phenotype_table','unit', 'legend_char_use','x_tic_list','full_phenotype_name','detection_method_name','kit_name_use', ...
    %         'class_name_t','class_name');
    close all;
end
