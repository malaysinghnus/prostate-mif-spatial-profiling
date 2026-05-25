%Script to generate patient cohort profile
%INPUT
%OUTPUT
% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

clear;close all; clc;

tStart = tic;
% %Finding grading and batch id for scatter plot
% filename_slide ='G:\Malay_Analysis_Prostate\_docs\Slide_ID_with_date_batch_recurrence_metastasis_1_3.csv';  %Permanent link batch 1 to 3
% if(~isfile(filename_slide))
%     filename_slide ='D:\codes\Multiplex_Ultivue\_docs\Slide_ID_with_date_batch_recurrence_metastasis_1_3.csv'; %Permanent link batch 1 to 3
% end

% filename_slide='Z:\Malay_workspace\codes\Multiplex_Ultivue\grading_wise_analysis\20210310_Manual_GMM\PD1_phenotype_table_enhanced_20200820_parsed.csv';
filename_slide='Z:\Malay_workspace\codes\Multiplex_Ultivue\grading_wise_analysis\20210310_Manual_GMM\All_kits_phenotype_table_20200820_parsed.csv';
% All_kits_phenotype_table_20200820_parsed

output_file_name = 'F:\OneDrive\tem\figure_plots\patient_profile.csv';
plot_file_name = 'F:\OneDrive\tem\figure_plots\patient_profile_grouped.jpg';
plot_file_name_stacked = 'F:\OneDrive\tem\figure_plots\patient_profile.jpg';
if(~isfile(output_file_name))
    
    phenotype_table_slide = readtable(filename_slide,'PreserveVariableNames',true);
    
    phenotype_table_slide = phenotype_table_slide(:,[1:4,6:11]);
    
    grading_list = unique([phenotype_table_slide.Grading]);
    table_header_names = ["Grading","Count","Metastasis_Y_Count","Local_recurrence_Y_Count","Metastasis_Y_only_Count","Local_recurrence_Y_only_Count","Metastasis_and_Local_recurrence_Y_Count","No_Metastasis_and_Local_recurrence_Count","Age_Range","Mean_Age","Median_Age"];
    patient_profile = cell2table(cell(0,length(table_header_names)), 'VariableNames', table_header_names);
    
    
    for grading_index = 1:length(grading_list)
        row_table_1{1} =  string(grading_list(grading_index));
        
        row_index = (string(phenotype_table_slide.Grading) == string(grading_list(grading_index)));
        
        if(sum(row_index(:)== 1))
            temp_table = phenotype_table_slide(row_index,:);
            
            row_table_1{2}  = height(temp_table);
            meta_array = cell2mat([temp_table.Metastasis]);
            recurrence_array = cell2mat([temp_table.Local_recurrence]);
            %         temp_table.patient_age_year =  split(between(temp_table.dob,temp_table.date_of_diagnosis,'year'),{'year'});
            
            meta_index = meta_array=='Y';
            recurrence_index = recurrence_array=='Y';
            row_table_1{3}  = sum(meta_index);
            row_table_1{4}  = sum(recurrence_index);
            
            row_table_1{5}  = sum(and(meta_index,~recurrence_index));
            row_table_1{6}  = sum(and(~meta_index,recurrence_index));
            row_table_1{7}  = sum(and(meta_index,recurrence_index));
            row_table_1{8} =  sum(~or(meta_index,recurrence_index));
            min_age = min(temp_table.patient_age_year);
            max_age =  max(temp_table.patient_age_year);
            
            row_table_1{9}  = strcat('[',num2str(min_age,'%d'),',',num2str(max_age,'%d'),']');
            row_table_1{10}  = mean(temp_table.patient_age_year);
            row_table_1{11}  = median(temp_table.patient_age_year);
            close all;
            
        end
        
        temp_table = cell2table(row_table_1,'VariableNames',table_header_names);
        patient_profile = [patient_profile;temp_table];
        clear temp_table row_table_1
    end
    
    
    row_table_1{1} =  'All';
    
    
    temp_table = phenotype_table_slide;
    
    row_table_1{2}  = height(temp_table);
    meta_array = cell2mat([temp_table.Metastasis]);
    recurrence_array = cell2mat([temp_table.Local_recurrence]);
    meta_index = meta_array=='Y';
    recurrence_index = recurrence_array=='Y';
    row_table_1{3}  = sum(meta_index);
    row_table_1{4}  = sum(recurrence_index);
    
    row_table_1{5}  = sum(and(meta_index,~recurrence_index));
    row_table_1{6}  = sum(and(~meta_index,recurrence_index));
    row_table_1{7}  = sum(and(meta_index,recurrence_index));
    row_table_1{8} =  sum(~or(meta_index,recurrence_index));
    min_age = min(temp_table.patient_age_year);
    max_age =  max(temp_table.patient_age_year);
    
    row_table_1{9}  = strcat('[',num2str(min_age,'%d'),',',num2str(max_age,'%d'),']');
    row_table_1{10}  = mean(temp_table.patient_age_year);
    row_table_1{11}  = median(temp_table.patient_age_year);
    %     row_table_1{3}  = sum(meta_array=='Y');
    %     row_table_1{4}  = sum(recurrence_array=='Y');
    %     min_age = min(temp_table.patient_age_year);
    %     max_age =  max(temp_table.patient_age_year);
    %     row_table_1{5}  = strcat('[',num2str(min_age,'%d'),',',num2str(max_age,'%d'),']');
    %     row_table_1{6}  = mean(temp_table.patient_age_year);
    %     row_table_1{7}  = median(temp_table.patient_age_year);
    %
    
    temp_table = cell2table(row_table_1,'VariableNames',table_header_names);
    patient_profile = [patient_profile;temp_table];
    clear temp_table row_table_1
    
    
    writetable(patient_profile, output_file_name);
    close all;
else
    
    patient_profile = readtable(output_file_name,'PreserveVariableNames',true);
end

model_series = table2array (patient_profile(1:end-1,[8,5:7]));
l_list = table2array (patient_profile(1:end,1));

x_tick_list = table2array (patient_profile(1:end-1,1));

yaxisname ='Patient Count';
xaxisname ='Grading (Gleason Score)';
group_list_char{1} = 'Unkown or No (Metastasis and Local Recurrence)';
group_list_char{2} = 'Metastasis Only';
group_list_char{3} = 'Local Recurrence Only';
group_list_char{4} = 'Both Metastasis and Local Recurrence';

fig_bar_chart=figure(1);

bar(model_series, 'grouped');

xticks(1:length(x_tick_list));
set(gca,'XTickLabel',x_tick_list,'FontSize',12);
grid on;
ylabel(yaxisname,'FontSize',14);
xlabel(xaxisname,'FontSize',14);
title({sprintf('Patient Cohort (N=%d)', table2array(patient_profile(end,2)));sprintf('Metastasis Only Count = %d, Local Recurrence Only Count = %d, Both Metastasis and Local Recurrence Count = %d',table2array(patient_profile(end,5)),table2array(patient_profile(end,6)),table2array(patient_profile(end,7)))},'FontSize',16);

hold on;

for index = 1:height(patient_profile)
    plot(NaN,NaN,'wo'); hold on;
    group_list_char{index+4} =  strcat(char(l_list(index)),' Age:- Range:',char(table2array(patient_profile(index,9))),',',32, 'Mean:',num2str(table2array(patient_profile(index,10)),'%1.2f') ,',',32,'Median:', num2str(table2array(patient_profile(index,11)),'%1.2f'));
end



legend(group_list_char,'FontSize',12);

set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
print(fig_bar_chart, '-djpeg',plot_file_name, '-r400');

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
set(gca,'XTickLabel',x_tick_list,'FontSize',12);
grid on;
ylabel(yaxisname,'FontSize',14);
xlabel(xaxisname,'FontSize',14);
title({sprintf('Patient Cohort (N=%d)', table2array(patient_profile(end,2)));sprintf('Metastasis Only Count = %d, Local Recurrence Only Count = %d, Both Metastasis and Local Recurrence Count = %d',table2array(patient_profile(end,5)),table2array(patient_profile(end,6)),table2array(patient_profile(end,7)))},'FontSize',16);

hold on;
%
% for index = 1:height(patient_profile)
%     plot(NaN,NaN,'wo'); hold on;
%     group_list_char{index+3} =  strcat(char(l_list(index)),' Age:- Range:',char(table2array(patient_profile(index,5))),',',32, 'Mean:',num2str(table2array(patient_profile(index,6)),'%1.2f') ,',',32,'Median:', num2str(table2array(patient_profile(index,7)),'%1.2f'));
% end
y_max = 0;
for j = 1:height(patient_profile)-1
    y_max = max(y_max,table2array(patient_profile(j,2))*1.15);
    
    if(table2array(patient_profile(j,2))>9)
        text(j,table2array(patient_profile(j,2))*1.1,sprintf('N=%d,Age:%s',table2array(patient_profile(j,2)),char(table2array(patient_profile(j,9)))),'VerticalAlignment','middle','HorizontalAlignment','center','FontSize',12);
    else
        text(j,table2array(patient_profile(j,2))*2,sprintf('N=%d,Age:%s',table2array(patient_profile(j,2)),char(table2array(patient_profile(j,9)))),'VerticalAlignment','middle','HorizontalAlignment','center','FontSize',12);
    end
end

legend(group_list_char,'FontSize',12);

set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
ylim([0 y_max*1.05]);
print(fig_bar_chart, '-djpeg',plot_file_name_stacked, '-r400');
close all;


tend = toc(tStart);
fprintf('Time taken : %s\n',convert_tic_to_time(tend));
