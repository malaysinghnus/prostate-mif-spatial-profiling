%Derived from run_to_generate_patient_profile
%Script to generate patient cohort profile
%INPUT
%OUTPUT
% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020


tStart = tic;


output_file_name = 'C:\manuscript_figure_package\data\patient_profile.csv';
plot_file_name = 'C:\manuscript_figure_package\plots\patient_profile_grouped.jpg';
plot_file_name_stacked = 'C:\manuscript_figure_package\plots\patient_profile.jpg';

patient_profile = readtable(output_file_name,'PreserveVariableNames',true);


model_series = table2array (patient_profile(1:end-1,[8,5:7]));
l_list = table2array (patient_profile(1:end,1));

x_tick_list = table2array (patient_profile(1:end-1,1));

yaxisname ='Patient Count';
xaxisname ='Grading (Gleason Score)';
group_list_char{1} = 'Unkown or No (Metastasis and Local Recurrence)';
group_list_char{2} = 'Metastasis Only';
group_list_char{3} = 'Local Recurrence Only';
group_list_char{4} = 'Both Metastasis and Local Recurrence';

% fig_bar_chart=figure(1);
% 
% bar(model_series, 'grouped');
% 
% xticks(1:length(x_tick_list));
% set(gca,'XTickLabel',x_tick_list, 'FontSize',16);
% grid on;
% ylabel(yaxisname, 'FontSize',20);
% xlabel(xaxisname, 'FontSize',20);
% title({sprintf('Patient Cohort (N=%d)', table2array(patient_profile(end,2)));sprintf('Metastasis Only Count = %d, Local Recurrence Only Count = %d, Both Metastasis and Local Recurrence Count = %d',table2array(patient_profile(end,5)),table2array(patient_profile(end,6)),table2array(patient_profile(end,7)))},'FontSize',16);
% 
% hold on;
% 
% for index = 1:height(patient_profile)
%     plot(NaN,NaN,'wo'); hold on;
%     group_list_char{index+4} =  strcat(char(l_list(index)),' Age:- Range:',char(table2array(patient_profile(index,9))),',',32, 'Mean:',num2str(table2array(patient_profile(index,10)),'%1.2f') ,',',32,'Median:', num2str(table2array(patient_profile(index,11)),'%1.2f'));
% end
% 
% 
% 
% legend(group_list_char, 'FontSize',16);
% 
% set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
% print(fig_bar_chart, '-djpeg',plot_file_name, '-r400');

close all;

clear group_list_char

model_series = table2array (patient_profile(1:end-1,[8,5:7]));
l_list = table2array (patient_profile(1:end,1));

x_tick_list = table2array (patient_profile(1:end-1,1));

yaxisname ='Patient Count';
xaxisname ='Grading (Gleason Score)';
group_list_char{1} = 'Unkown or No (Metastasis and Local Recurrence)';
group_list_char{2} = 'Metastasis Only';
group_list_char{3} = 'Local Recurrence Only';
group_list_char{4} = 'Both Metastasis and Local Recurrence';

fig_bar_chart=figure(2);

bar(model_series, 'stacked');

xticks(1:length(x_tick_list));
set(gca,'XTickLabel',x_tick_list, 'FontSize',24);
grid on;
ylabel(yaxisname, 'FontSize',28);
xlabel(xaxisname, 'FontSize',28);
title({sprintf('Patient Cohort (N=%d)', table2array(patient_profile(end,2)));sprintf('Metastasis Only Count = %d, Local Recurrence Only Count = %d, Both Metastasis and Local Recurrence Count = %d',table2array(patient_profile(end,5)),table2array(patient_profile(end,6)),table2array(patient_profile(end,7)))},'FontSize',24);

hold on;
y_max = 0;
for j = 1:height(patient_profile)-1
    y_max = max(y_max,table2array(patient_profile(j,2))*1.15);

    if(table2array(patient_profile(j,2))>9)
        text(j,table2array(patient_profile(j,2))*1.11,sprintf('N=%d,Age:%s',table2array(patient_profile(j,2)),char(table2array(patient_profile(j,9)))),'VerticalAlignment','middle','HorizontalAlignment','center', 'FontSize',24);
    else
        text(j,table2array(patient_profile(j,2))*2,sprintf('N=%d,Age:%s',table2array(patient_profile(j,2)),char(table2array(patient_profile(j,9)))),'VerticalAlignment','middle','HorizontalAlignment','center', 'FontSize',24);
    end
end
ylim([0 y_max*1.05]);
xlim([0.3 length(x_tick_list)+0.7]);
legend(group_list_char, 'Location','best', 'FontSize',36);


set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.

% print(fig_bar_chart, '-djpeg',plot_file_name_stacked, '-r400');
exportgraphics(fig_bar_chart, plot_file_name_stacked);
close all;


tend = toc(tStart);
fprintf('Time taken : %s\n',convert_tic_to_time(tend));
