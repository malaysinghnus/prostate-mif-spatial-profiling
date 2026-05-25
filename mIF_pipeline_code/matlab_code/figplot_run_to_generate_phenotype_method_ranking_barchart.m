%Derived from run_to_generate_phenotype_method_ranking_barchart

%Script to generate patient cohort profile
%INPUT
%OUTPUT
% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

% clear;close all; clc;

tStart = tic;

input_file_name = 'C:\manuscript_figure_package\data\phenotype_detection_method_ranking.csv';
plot_file_name = 'C:\manuscript_figure_package\plots\phenotype_detection_method_ranking.jpg';
if(isfile(input_file_name))
    
    patient_profile = readtable(input_file_name,'PreserveVariableNames',true);
    
    
    patient_profile.Rank_Sum = sum(patient_profile{:,2:7},2);
    patient_profile.Rank_Mean = mean(patient_profile{:,2:7},2);
    patient_profile.Rank_Median = median(patient_profile{:,2:7},2);
    patient_profile = sortrows(patient_profile,'Rank_Sum');
    
    
    model_series = table2array (patient_profile(1:end,[6,2,3:5,7]));
    l_list = table2array (patient_profile(1:end,1));
    
    x_tick_list = table2array (patient_profile(1:end,1));
    
    yaxisname ='Rank';
    xaxisname ='Phenotype Detection Method';
    
    clear group_list_char
    
    
    group_list_char{1} = 'Rank by Tile Artefacts in Whole Slide Images (WSI)';
    group_list_char{2} = 'Rank by Correlation Coeficient R';
    group_list_char{3} = 'Rank by Significant Phenotype Count via H&E Prediction and Grading Pairs using Ultivue Phenotypes';
    group_list_char{4} = 'Rank by Significant Phenotype Count via H&E Prediction and Grading Pairs using All Phenotypes';
    group_list_char{5} = 'Rank by Significant Phenotype Count via Grading Pairs using Ultivue Phenotypes';
    group_list_char{6} = 'Rank by Significant Phenotype Count via All Pairs and All Phenotypes';
    %     group_list_char{6} = 'Average Rank';
    
    
    fig_bar_chart=figure(1);
    colormap_use = jet(5);
    ba = bar(model_series, 'stacked','FaceColor','flat');
    for bar_i = 1:5
        ba(bar_i).CData = colormap_use(bar_i,:);
    end
    xticks(1:length(x_tick_list));
    set(gca,'XTickLabel',x_tick_list,'FontSize',13);
    
    grid on;
    ylabel(yaxisname,'FontSize',18);
    xlabel(xaxisname,'FontSize',18);
    title('Phenotype Detection Method Ranking'  ,'FontSize',24);
    
    hold on;
    
  

%     ylim([0 y_max*1.05]);
    xlim([0.3 length(x_tick_list)+0.7]);

%     legend(group_list_char,'Location','southoutside','NumColumns',2,'FontSize',12);
    legend(group_list_char,'Location','best','FontSize',24);
    
    set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
    %     ylim([0 y_max*1.05]);
%     print(fig_bar_chart, '-djpeg',plot_file_name_stacked, '-r400');
    exportgraphics(fig_bar_chart, plot_file_name);
    close all;
    
end
tend = toc(tStart);
fprintf('Time taken : %s\n',convert_tic_to_time(tend));
