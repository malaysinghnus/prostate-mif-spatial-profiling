%Script to generate patient cohort profile
%INPUT
%OUTPUT
% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

clear;close all; clc;

tStart = tic;

output_file_name = 'F:\OneDrive\tem\figure_plots\phenotype_detection_method_ranking.csv';
plot_file_name_stacked = 'F:\OneDrive\tem\figure_plots\phenotype_detection_method_ranking.jpg';
if(isfile(output_file_name))
    
    patient_profile = readtable(output_file_name,'PreserveVariableNames',true);
    
    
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
    
    
    group_list_char{1} = 'Rank by Tile Artefacts in WSI';
    group_list_char{2} = 'Rank by Correlation Coeficient R';
    group_list_char{3} = 'Rank by Significant Phenotype Count via HE Prediction and Grading Pairs using Ultivue Phenotypes';
    group_list_char{4} = 'Rank by Significant Phenotype Count via HE Prediction and Grading Pairs using All Phenotypes';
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
    set(gca,'XTickLabel',x_tick_list,'FontSize',12);
    grid on;
    ylabel(yaxisname,'FontSize',14);
    xlabel(xaxisname,'FontSize',14);
    title('Phenotype Detection Method Ranking'  ,'FontSize',16);
    
    hold on;
    
    %     y_max = 0;
    %     for j = 1:height(patient_profile)-1
    %         y_max = max(y_max,table2array(patient_profile(j,2))*1.15);
    %
    %         if(table2array(patient_profile(j,2))>9)
    %             text(j,table2array(patient_profile(j,2))*1.1,sprintf('N=%d,Age:%s',table2array(patient_profile(j,2)),char(table2array(patient_profile(j,9)))),'VerticalAlignment','middle','HorizontalAlignment','center','FontSize',12);
    %         else
    %             text(j,table2array(patient_profile(j,2))*2,sprintf('N=%d,Age:%s',table2array(patient_profile(j,2)),char(table2array(patient_profile(j,9)))),'VerticalAlignment','middle','HorizontalAlignment','center','FontSize',12);
    %         end
    %     end
    %
    legend(group_list_char,'Location','southoutside','NumColumns',2,'FontSize',12);
    
    set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
    %     ylim([0 y_max*1.05]);
    print(fig_bar_chart, '-djpeg',plot_file_name_stacked, '-r400');
    close all;
    
end
tend = toc(tStart);
fprintf('Time taken : %s\n',convert_tic_to_time(tend));
