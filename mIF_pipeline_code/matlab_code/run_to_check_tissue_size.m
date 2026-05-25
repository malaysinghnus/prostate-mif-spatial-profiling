%Script to analyse qupath features for Grading 3+4 and 4+3.
%The analysis for the qupath features is done using ttest and bar chart.
% Steps:
%1) Read the CSV files
%2) compute grading wise bar chart
%3) compute p value using ttest2()
%3) plot bar chart with p value. Save the phenotype with corresponding p value
% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

clear all;clc;close all


tStart = tic;


input_path_list = ["E:\codes\Multiplex_Ultivue\grading_wise_analysis\20191118\discussion_folder\"];
for path_index = 1:length(input_path_list)
    tStart_iter = tic;
    input_folder = input_path_list(path_index);
    fprintf('Qupath feature %s\n',input_folder);
    
    filename_grading_tissue_size = strcat(input_folder,'PD1_Tact_PDL1_tissue_size.csv');
    
    phenotype_table_grading_3_4 = readtable(filename_grading_tissue_size,'PreserveVariableNames',true);
    
    %     phenotype_table_grading_3_4=sortrows(phenotype_table_grading_3_4,char(phenotype_table_grading_3_4.Properties.VariableNames(3)),'ascend');
    
    fig_area = figure();
    
    y_min = 1000;
    y_max = 0;
    
    for i=3:6
        
        column_name = char(phenotype_table_grading_3_4.Properties.VariableNames(i));
        fprintf('Column is  %s \n', column_name);
        
        tissue_vector = table2array(rmmissing(phenotype_table_grading_3_4(:,i)));
        
        legend_list{i-2} = extractBefore(strrep(column_name,'_',' '),' ');
        %
        
        y_min = min([tissue_vector;y_min]);
        y_max = max([tissue_vector;y_max]);
        
        %
        plot(1:length(tissue_vector),tissue_vector,'LineWidth',2,'MarkerSize',1); hold on;
        %
        
        
        
    end
    grid on;    
    x_min = 0;
    x_max = length(tissue_vector);    
    axes_lim=[double(x_min) double(x_max) double(y_min) double(y_max)];
    axis(axes_lim);    
    legend(legend_list,'Location','southwest');
    title('Tissue Area');
    ylabel('Tissue Area');
    xlabel('Patients');
    %saveas(fig_area, strcat(input_folder,'plots\Barplot_grading_3_4_vs_4_3_phenotype_',column_name,'.fig'));
    print(fig_area, '-djpeg',strcat(input_folder,'Scattet_plot_area.jpg'), '-r400' );
    close all;
    
    
    tEnd = toc(tStart_iter);
    fprintf('Qupath feature analysis done for this set %d hours %d minutes and %2.2f seconds for slides.\n', floor(tEnd/3600),floor(rem(tEnd,3600)/60), rem(tEnd,60));
    
end
tEnd = toc(tStart);
fprintf('All Qupath feature analysis done for all images %d hours %d minutes and %2.2f seconds for slides.\n', floor(tEnd/3600),floor(rem(tEnd,3600)/60), rem(tEnd,60));
