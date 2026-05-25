%Script to analyse qupath features for all across annotations.
%The analysis for the qupath features is done using ttest and bar chart.
% Steps:
%1) Read the CSV files
%2) compute grading wise bar chart
%3) compute p value using parse_csv_and_t_test()
%4) plot bar chart with p value. Save the phenotype with corresponding p value
%5) compute patient wise phenotype across kits in bar plot
%6) compute all the correlation between various phenotypes within and
%across kits using analyse_correlation_on_all_phenotypes()
% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020
% clear all;clc;close all


tStart = tic;
filename_slide ='D:\codes\Multiplex_Ultivue\_docs\Slide_ID_with_date.csv'; %Permanent link batch 1 and 2
% filename_slide ='D:\codes\Multiplex_Ultivue\_docs\Slide_ID_with_date_batch_1_3.csv'; %Permanent link batch 1 to 3
% filename_slide ='D:\codes\Multiplex_Ultivue\_docs\Slide_ID_with_date_batch_3.csv'; %Permanent link batch 3



DateStrings = {'2020-01-01'};
current_time = datetime(DateStrings,'InputFormat','yyyy-MM-dd');




% input_path_list = ["D:\codes\Multiplex_Ultivue\grading_wise_analysis\20200521\"]; %Initial Phenotype definition 20191231
% input_path_list = ["D:\codes\Multiplex_Ultivue\grading_wise_analysis\20200709\"]; %Updated Phenotype definition 20200602
input_path_list = ["D:\codes\Multiplex_Ultivue\grading_wise_analysis\20200804\"]; %Updated Phenotype definition 20200602 with updated significance




annotation_list =["Gleason grade 3","Gleason grade 4 (poorly formed glands)","Gleason grade 4 (cribriform glands)", ...
    "Gleason grade 5 (Solid sheets)", "Gleason grade 5 (comedonecrosis)","Gleason grade 5 (Cords cell)",...
    "Normal", "Adenosis","Nerves", "Vascular structures","Inflammatory cells (acute)","Inflammatory cells (chronic)",...
    "Inflammatory cells (mixed)",  "Extraprostatic adipose tissue","High grade prostatic intraepithelial neoplasia (HG-PIN)",...
    "Desmoplastic stroma", "Perineural invasion","Lymphovascular invasion",  "Extraprostatic extension"];

t=1;
for path_index = 1:length(input_path_list)
    
    for annotation_index = 1:length(annotation_list)
        annotation_name = char(strrep(annotation_list(annotation_index),' ','_'));
        
        
        
        tStart_iter = tic;
        input_folder = input_path_list(path_index);
        
        fprintf('Qupath feature %s\nAnnotation %s\n\n',input_folder,annotation_name);
        
        
        
%         filename_PD1 = strcat(input_folder,'PD1_',annotation_name,'_phenotype_table_enhanced_20191231.csv');
%         filename_PDL1 = strcat(input_folder,'PDL1_',annotation_name,'_phenotype_table_enhanced_20191231.csv');
%         filename_Tact = strcat(input_folder,'Tact_',annotation_name,'_phenotype_table_enhanced_20191231.csv');


        filename_PD1 = strcat(input_folder,'PD1_',annotation_name,'_phenotype_table_enhanced_20200602.csv');
        filename_PDL1 = strcat(input_folder,'PDL1_',annotation_name,'_phenotype_table_enhanced_20200602.csv');
        filename_Tact = strcat(input_folder,'Tact_',annotation_name,'_phenotype_table_enhanced_20200602.csv');
        
        
        phenotype_table_PD1 = readtable(filename_PD1,'PreserveVariableNames',true);
        phenotype_table_PDL1 = readtable(filename_PDL1,'PreserveVariableNames',true);
        phenotype_table_Tact = readtable(filename_Tact,'PreserveVariableNames',true);
        phenotype_table_slide = readtable(filename_slide,'PreserveVariableNames',true);
        
        
        if(height(phenotype_table_PD1)==0||height(phenotype_table_PDL1)==0||height(phenotype_table_Tact)==0)
            fprintf('Skipping this annotation because of no data\n');
        else
            
            phenotype_table_PD1.Slide_ID= extractBefore(phenotype_table_PD1.biopsy_resection_number,'_S');
            phenotype_table_PDL1.Slide_ID= extractBefore(phenotype_table_PDL1.biopsy_resection_number,'_S');
            phenotype_table_Tact.Slide_ID= extractBefore(phenotype_table_Tact.biopsy_resection_number,'_S');
            
            
            
            phenotype_table_PDL1=movevars(phenotype_table_PDL1,'Slide_ID','After','biopsy_resection_number');
            phenotype_table_PD1=movevars(phenotype_table_PD1,'Slide_ID','After','biopsy_resection_number');
            phenotype_table_Tact=movevars(phenotype_table_Tact,'Slide_ID','After','biopsy_resection_number');
            
            
            
            phenotype_table_all = outerjoin(phenotype_table_PDL1,phenotype_table_PD1, 'Keys',{'Slide_ID'},'MergeKeys',true);
            phenotype_table_all = outerjoin(phenotype_table_all,phenotype_table_Tact, 'Keys',{'Slide_ID'},'MergeKeys',true);
            phenotype_table_all = outerjoin(phenotype_table_all,phenotype_table_slide, 'Keys',{'Slide_ID'},'MergeKeys',true);
            
            phenotype_table_all.block_age_month =   split(between(phenotype_table_all.date_of_diagnosis,current_time,'month'),{'month'});
            phenotype_table_all.block_age_year =    split(between(phenotype_table_all.date_of_diagnosis,current_time,'year'),{'year'});
            phenotype_table_all.patient_age_year =  split(between(phenotype_table_all.dob,phenotype_table_all.date_of_diagnosis,'year'),{'year'});
            
%             phenotype_table_all =rmmissing(phenotype_table_all);
            
            phenotype_table_all =sortrows(phenotype_table_all,'Grading','ascend');
            
            phenotype_table_all=movevars(phenotype_table_all,{'Grading';'date_of_diagnosis';'dob';'batch';'block_age_month';'block_age_year';'patient_age_year'},'After','Slide_ID');
            
            fprintf('Annotation:%s\n Table:%d %d\n',annotation_name, height(phenotype_table_all),width(phenotype_table_all));
            
            name_list_all=phenotype_table_all.Properties.VariableNames;
            index_list = 1:length(name_list_all);
            
            column_index_list_scatter=    index_list(and(~contains(name_list_all,'Negative'),contains(name_list_all,'density')));
            parse_csv_and_scatter_plot_across_classes(input_folder,phenotype_table_all,column_index_list_scatter,'All_kits_merged',annotation_name);

            phenotype_table_all.Properties.VariableNames([3]) = { 'Gleason_Score'};
            if(height(phenotype_table_all)>0) %In tables with any records
                annotation_vector = repmat(string(annotation_name), size(phenotype_table_all,1), 1);                  % Create ‘Vector’ Of Annotation Name
                phenotype_table_all = [ table(annotation_vector, 'VariableNames', {'Grading'})  phenotype_table_all];                
                phenotype_table_all=movevars(phenotype_table_all,{'Grading';'Gleason_Score';'date_of_diagnosis';'dob';'batch';'block_age_month';'block_age_year';'patient_age_year'},'After','Slide_ID');
                Annotation_phenotype_table{t}=phenotype_table_all;
                t = t+1;
            end
        end
    end
end

name_list_all=phenotype_table_all.Properties.VariableNames;
index_list = 1:length(name_list_all);

Merged_phenotype_table = cell2table(cell(0,width(phenotype_table_all)), 'VariableNames', name_list_all);
for t=1:length(Annotation_phenotype_table)
    Merged_phenotype_table=[Merged_phenotype_table;Annotation_phenotype_table{t}];
end

% Merged_phenotype_table.Grading = char(Merged_phenotype_table.Grading);
Merged_phenotype_table =sortrows(Merged_phenotype_table,'Gleason_Score','ascend');


%All parsing done
close all;
% 
% 
filename_all = strcat(input_folder,'All_kits_phenotype_table.csv');
writetable(Merged_phenotype_table, filename_all);

% % In case we want to resume analysis from CSV
% path_index=1;
% input_folder = input_path_list(path_index);
% filename_all = strcat(input_folder,'All_kits_phenotype_table.csv');
% Merged_phenotype_table = readtable(filename_all,'PreserveVariableNames',true);
% name_list_all=Merged_phenotype_table.Properties.VariableNames;
% index_list = 1:length(name_list_all);



folder_scatter_plot  = strcat(input_folder,'correlation_plots/');

if(~isfolder(folder_scatter_plot))
    mkdir(folder_scatter_plot);
end

% Correlation analysis
fprintf('Correlation analysis...\n');
analyse_correlation_on_all_phenotypes(folder_scatter_plot,Merged_phenotype_table);

%Heatmap using date informations
parse_csv_and_analyse_tissue_block_age(folder_scatter_plot,Merged_phenotype_table)

%Bar plots and t-tests
fprintf('Bar plots and t tests...\n');
%Bar plots
column_index_list_bar=    index_list(and(~contains(name_list_all,'Negative'), or( contains(name_list_all,'mean_vector_mean'),or( contains(name_list_all,'count'),or( contains(name_list_all,'tissue'),contains(name_list_all,'density'))))));
parse_csv_and_bar_plot_across_classes(input_folder,Merged_phenotype_table,column_index_list_bar,'All_kits_merged');

fprintf('T tests...\n');
%All kits t-test
column_index_list_all=    index_list(and(~contains(name_list_all,'Negative'),    contains(name_list_all,'density')));
parse_csv_and_t_test(input_folder,Merged_phenotype_table,column_index_list_all,'All_kits_merged');

%         All kits t-test: mean of mean cell intensity
column_index_list_all=    index_list(and(~contains(name_list_all,'_DAPI_mean'),and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'_mean'))))); %Only  +ves and mean phenotypes
parse_csv_and_t_test(input_folder,Merged_phenotype_table,column_index_list_all,'All_kits_merged_mean');

%         All kits t-test: median of mean cell intensity
column_index_list_all=    index_list(and(~contains(name_list_all,'_DAPI_median'),and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'_median'))))); %Only  +ves and median phenotypes
parse_csv_and_t_test(input_folder,Merged_phenotype_table,column_index_list_all,'All_kits_merged_median');


%         All kits t-test: median of mean cell intensity
column_index_list_all=    index_list(and(~contains(name_list_all,'_DAPI_mode'),and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'_mode'))))); %Only  +ves and mode phenotypes
parse_csv_and_t_test(input_folder,Merged_phenotype_table,column_index_list_all,'All_kits_merged_mode');





tEnd = toc(tStart);
fprintf('All Qupath feature analysis done for all images %d hours %d minutes and %2.2f seconds for slides.\n', floor(tEnd/3600),floor(rem(tEnd,3600)/60), rem(tEnd,60));
