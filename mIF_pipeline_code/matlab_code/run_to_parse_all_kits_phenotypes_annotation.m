%Script to analyse qupath features for all Gradings 6 to 9 using Annotated
%regions
%The analysis for the qupath features is done using ttest and bar chart.
% Steps:
%1) Read the CSV files
%2) compute grading wise bar chart
%3) compute p value using ttest2()
%3) plot bar chart with p value. Save the phenotype with corresponding p value


% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

%  clear all;clc; close all


tStart = tic;
filename_slide ='D:\codes\Multiplex_Ultivue\_docs\Slide_ID_with_date.csv'; %Permanent link batch 1 and 2
% filename_slide ='D:\codes\Multiplex_Ultivue\_docs\Slide_ID_with_date_batch_1_3.csv'; %Permanent link batch 1 to 3
% filename_slide ='D:\codes\Multiplex_Ultivue\_docs\Slide_ID_with_date_batch_3.csv'; %Permanent link batch 3

% input_path_list = ["D:\codes\Multiplex_Ultivue\grading_wise_analysis\20200519\"]; %Initial Phenotype definition 20191231
% input_path_list = ["D:\codes\Multiplex_Ultivue\grading_wise_analysis\20200708\"]; %Updated Phenotype definition 20200602
input_path_list = ["D:\codes\Multiplex_Ultivue\grading_wise_analysis\20200803\"]; %Updated Phenotype definition 20200602 with updated significance


annotation_list =["Gleason grade 3","Gleason grade 4 (poorly formed glands)","Gleason grade 4 (cribriform glands)", ...
    "Gleason grade 5 (Solid sheets)", "Gleason grade 5 (comedonecrosis)","Gleason grade 5 (Cords cell)",...
    "Normal", "Adenosis","Nerves", "Vascular structures","Inflammatory cells (acute)","Inflammatory cells (chronic)",...
    "Inflammatory cells (mixed)",  "Extraprostatic adipose tissue","High grade prostatic intraepithelial neoplasia (HG-PIN)",...
    "Desmoplastic stroma", "Perineural invasion","Lymphovascular invasion",  "Extraprostatic extension"];

for annotation_index = 1:length(annotation_list)
    annotation_name = char(strrep(annotation_list(annotation_index),' ','_'));
    
    
    
    for path_index = 1:length(input_path_list)
        tStart_iter = tic;
        input_folder = input_path_list(path_index);
        
        fprintf('Qupath feature %s\nAnnotation %s->...\n',input_folder,annotation_name);
        
        path_annotation= strcat(input_folder,filesep,annotation_name,filesep);
        
         
%         filename_PD1 = strcat(input_folder,'PD1_',annotation_name,'_phenotype_table_enhanced_20191231.csv');
%         filename_PDL1 = strcat(input_folder,'PDL1_',annotation_name,'_phenotype_table_enhanced_20191231.csv');
%         filename_Tact = strcat(input_folder,'Tact_',annotation_name,'_phenotype_table_enhanced_20191231.csv');


        filename_PD1 = strcat(input_folder,'PD1_',annotation_name,'_phenotype_table_enhanced_20200602.csv');
        filename_PDL1 = strcat(input_folder,'PDL1_',annotation_name,'_phenotype_table_enhanced_20200602.csv');
        filename_Tact = strcat(input_folder,'Tact_',annotation_name,'_phenotype_table_enhanced_20200602.csv');
        
        
        
        phenotype_table_PD1 = readtable(filename_PD1,'PreserveVariableNames',true);
        phenotype_table_PDL1 = readtable(filename_PDL1,'PreserveVariableNames',true);
        phenotype_table_Tact = readtable(filename_Tact,'PreserveVariableNames',true);
        
        
        %Add grading in this table.
        phenotype_table_slide = readtable(filename_slide,'PreserveVariableNames',true);
        
        if(height(phenotype_table_PD1)==0||height(phenotype_table_PDL1)==0||height(phenotype_table_Tact)==0)
            fprintf('Skipping this annotation because of no data\n');
        else
            if(~isfolder(path_annotation))
                mkdir(path_annotation);
            end
            
            phenotype_table_PD1.Slide_ID= extractBefore(phenotype_table_PD1.biopsy_resection_number,'_S');
            phenotype_table_PDL1.Slide_ID= extractBefore(phenotype_table_PDL1.biopsy_resection_number,'_S');
            phenotype_table_Tact.Slide_ID= extractBefore(phenotype_table_Tact.biopsy_resection_number,'_S');
            
            phenotype_table_PD1 = outerjoin(phenotype_table_PD1,phenotype_table_slide, 'Keys',{'Slide_ID'},'MergeKeys',true);
            phenotype_table_PDL1 = outerjoin(phenotype_table_PDL1,phenotype_table_slide, 'Keys',{'Slide_ID';},'MergeKeys',true);
            phenotype_table_Tact = outerjoin(phenotype_table_Tact,phenotype_table_slide, 'Keys',{'Slide_ID'},'MergeKeys',true);
            
%             
%             phenotype_table_PD1=rmmissing(phenotype_table_PD1);
%             phenotype_table_PDL1=rmmissing(phenotype_table_PDL1);
%             phenotype_table_Tact=rmmissing(phenotype_table_Tact);
%             
            
            
            phenotype_table_PD1=sortrows(phenotype_table_PD1,'Grading','ascend');
            phenotype_table_PDL1=sortrows(phenotype_table_PDL1,'Grading','ascend');
            phenotype_table_Tact=sortrows(phenotype_table_Tact,'Grading','ascend');
            
            %
            %     phenotype_table_PDL1 = movevars(phenotype_table_PDL1,'Slide_ID','After','biopsy_resection_number');
            %     phenotype_table_PD1= movevars(phenotype_table_PD1,'Slide_ID','After','biopsy_resection_number');
            %     phenotype_table_Tact = movevars(phenotype_table_Tact,'Slide_ID','After','biopsy_resection_number');
            
            phenotype_table_PDL1=movevars(phenotype_table_PDL1,{'Slide_ID';'Grading';'date_of_diagnosis';'dob';'batch'},'After','biopsy_resection_number');
            phenotype_table_PD1=movevars(phenotype_table_PD1,{'Slide_ID';'Grading';'date_of_diagnosis';'dob';'batch'},'After','biopsy_resection_number');
            phenotype_table_Tact=movevars(phenotype_table_Tact,{'Slide_ID';'Grading';'date_of_diagnosis';'dob';'batch'},'After','biopsy_resection_number');
            
            
            filename_PD1_with_slide_meta_data= strcat(input_folder,'PD1_',annotation_name,'_phenotype_table_enhanced_with_meta_data_20200602.csv');
            writetable(phenotype_table_PD1, filename_PD1_with_slide_meta_data);
            
            filename_PDL1_with_slide_meta_data= strcat(input_folder,'PDL1_',annotation_name,'_phenotype_table_enhanced_with_meta_data_20200602.csv');
            writetable(phenotype_table_PD1, filename_PDL1_with_slide_meta_data);
            
            
            filename_Tact_with_slide_meta_data= strcat(input_folder,'Tact_',annotation_name,'_phenotype_table_enhanced_with_meta_data_20200602.csv');
            writetable(phenotype_table_Tact, filename_Tact_with_slide_meta_data);
            
            name_list_Tact=phenotype_table_Tact.Properties.VariableNames;
            name_list_PD1=phenotype_table_PD1.Properties.VariableNames;
            name_list_PDL1=phenotype_table_PDL1.Properties.VariableNames;
            
            
            index_list_Tact= 1:length(name_list_Tact);
            index_list_PD1= 1:length(name_list_PD1);
            index_list_PDL1= 1:length(name_list_PDL1);
            
            
            
            filtered_id_list_PD1_CD3= [1,2,3,index_list_PD1(or(or( contains(name_list_PD1,'CD3'),contains(name_list_PD1,'nuclei_count')),     contains(name_list_PD1,'tissue')))]';
            phenotype_table_PD1_CD3 = phenotype_table_PD1(:,filtered_id_list_PD1_CD3);
            
            filtered_id_list_Tact_CD3= [1,2,3,index_list_Tact(or(or(contains(name_list_Tact,'CD3'),contains(name_list_Tact,'nuclei_count')), contains(name_list_Tact,'tissue')))]';
            phenotype_table_Tact_CD3 = phenotype_table_Tact(:,filtered_id_list_Tact_CD3);
            
            filtered_id_list_PDL1_panCK= [1,2,3,index_list_PDL1(or(or(contains(name_list_PDL1,'pan'),contains(name_list_PDL1,'nuclei_count')),contains(name_list_PDL1,'tissue')))]';
            phenotype_table_PDL1_panCK = phenotype_table_PDL1(:,filtered_id_list_PDL1_panCK);
            
            filtered_id_list_PD1_panCK= [1,2,3,index_list_PD1(or(or(contains(name_list_PD1,'pan'),contains(name_list_PD1,'nuclei_count')),contains(name_list_PD1,'tissue')))]';
            phenotype_table_PD1_panCK = phenotype_table_PD1(:,filtered_id_list_PD1_panCK);
            
            
            filtered_id_list_Tact_panCK= [1,2,3,index_list_Tact(or(or(contains(name_list_Tact,'pan'),contains(name_list_Tact,'nuclei_count')),contains(name_list_Tact,'tissue')))]';
            phenotype_table_Tact_panCK = phenotype_table_Tact(:,filtered_id_list_Tact_panCK);
            
            
            filename_PD1_panCK = strcat(path_annotation,'Filtered_panCK_PD1_phenotype_table_',annotation_name,'.csv');
            writetable(phenotype_table_PD1_panCK, filename_PD1_panCK);
            
            filename_PDL1_panCK = strcat(path_annotation,'Filtered_panCK_PDL1_phenotype_table_',annotation_name,'.csv');
            writetable(phenotype_table_PDL1_panCK, filename_PDL1_panCK);
            
            filename_Tact_panCK = strcat(path_annotation,'Filtered_panCK_Tact_phenotype_table_',annotation_name,'.csv');
            writetable(phenotype_table_Tact_panCK, filename_Tact_panCK);
            
            
            filename_PD1_CD3= strcat(path_annotation,'Filtered_CD3_PD1_phenotype_table_',annotation_name,'.csv');
            writetable(phenotype_table_PD1_CD3, filename_PD1_CD3);
            
            filename_Tact_CD3= strcat(path_annotation,'Filtered_CD3_Tact_phenotype_table_',annotation_name,'.csv');
            writetable(phenotype_table_Tact_CD3, filename_Tact_CD3);
            
            
            
            
            
            phenotype_table_CD3 = outerjoin(phenotype_table_Tact_CD3,phenotype_table_PD1_CD3, 'Keys',{'Slide_ID';'Grading'},'MergeKeys',true);
            
            phenotype_table_CD3= table(phenotype_table_CD3.Slide_ID,phenotype_table_CD3.Grading,...
                phenotype_table_CD3.PD1_CD3_mean_vector_mean, phenotype_table_CD3.Tact_CD3_mean_vector_mean,  ...
                phenotype_table_CD3.PD1_nuclei_count, phenotype_table_CD3.Tact_nuclei_count,  ...
                phenotype_table_CD3.PD1_CD3_Inclusive_count,  phenotype_table_CD3.Tact_CD3_Inclusive_count,...
                phenotype_table_CD3.PD1_CD3_Inclusive_density, phenotype_table_CD3.Tact_CD3_Inclusive_density,  ...
                phenotype_table_CD3.PD1_CD3_Inclusive_percentage, phenotype_table_CD3.Tact_CD3_Inclusive_percentage, ...
                phenotype_table_CD3.PD1_CD3_Exclusive_count,  phenotype_table_CD3.Tact_CD3_Exclusive_count,...
                phenotype_table_CD3.PD1_CD3_Exclusive_density, phenotype_table_CD3.Tact_CD3_Exclusive_density,  ...
                phenotype_table_CD3.PD1_CD3_Exclusive_percentage, phenotype_table_CD3.Tact_CD3_Exclusive_percentage, ...
                phenotype_table_CD3.PD1_total_tissue_area_in_pixel,  phenotype_table_CD3.Tact_total_tissue_area_in_pixel,...
                phenotype_table_CD3.PD1_total_tissue_area_in_mm,  phenotype_table_CD3.Tact_total_tissue_area_in_mm,...
                phenotype_table_CD3.biopsy_resection_number_phenotype_table_PD1_CD3,  phenotype_table_CD3.biopsy_resection_number_phenotype_table_Tact_CD3,...
                'VariableNames',{'Slide_ID','Grading',...
                'PD1_CD3_mean_vector_mean',  'Tact_CD3_mean_vector_mean',  ...
                'PD1_nuclei_count',  'Tact_nuclei_count', ...
                'PD1_CD3_Inclusive_count', 'Tact_CD3_Inclusive_count',...
                'PD1_CD3_Inclusive_density',  'Tact_CD3_Inclusive_density',...
                'PD1_CD3_Inclusive_percentage', 'Tact_CD3_Inclusive_percentage', ...
                'PD1_CD3_Exclusive_count', 'Tact_CD3_Exclusive_count',...
                'PD1_CD3_Exclusive_density',  'Tact_CD3_Exclusive_density',...
                'PD1_CD3_Exclusive_percentage', 'Tact_CD3_Exclusive_percentage', ...
                'PD1_total_tissue_area_in_pixel', 'Tact_total_tissue_area_in_pixel',...
                'PD1_total_tissue_area_in_mm', 'Tact_total_tissue_area_in_mm',...
                'biopsy_resection_number_PD1_CD3', 'biopsy_resection_number_Tact_CD3',...
                });
   
%             
%             phenotype_table_CD3= table(phenotype_table_CD3.Slide_ID,phenotype_table_CD3.Grading,...
%                 phenotype_table_CD3.PD1_CD3_mean_vector_mean, phenotype_table_CD3.Tact_CD3_mean_vector_mean,  ...
%                 phenotype_table_CD3.PD1_nuclei_count, phenotype_table_CD3.Tact_nuclei_count,  ...
%                 phenotype_table_CD3.PD1_CD3_count,  phenotype_table_CD3.Tact_CD3_count,...
%                 phenotype_table_CD3.PD1_CD3_density, phenotype_table_CD3.Tact_CD3_density,  ...
%                 phenotype_table_CD3.PD1_CD3_percentage, phenotype_table_CD3.Tact_CD3_percentage, ...
%                 phenotype_table_CD3.PD1_total_tissue_area_in_pixel,  phenotype_table_CD3.Tact_total_tissue_area_in_pixel,...
%                 phenotype_table_CD3.PD1_total_tissue_area_in_mm,  phenotype_table_CD3.Tact_total_tissue_area_in_mm,...
%                 phenotype_table_CD3.biopsy_resection_number_phenotype_table_PD1_CD3,  phenotype_table_CD3.biopsy_resection_number_phenotype_table_Tact_CD3,...
%                 'VariableNames',{'Slide_ID','Grading',...
%                 'PD1_CD3_mean_vector_mean',  'Tact_CD3_mean_vector_mean',  ...
%                 'PD1_nuclei_count',  'Tact_nuclei_count', ...
%                 'PD1_CD3_count', 'Tact_CD3_count',...
%                 'PD1_CD3_density',  'Tact_CD3_density',...
%                 'PD1_CD3_percentage', 'Tact_CD3_percentage', ...
%                 'PD1_total_tissue_area_in_pixel', 'Tact_total_tissue_area_in_pixel',...
%                 'PD1_total_tissue_area_in_mm', 'Tact_total_tissue_area_in_mm',...
%                 'biopsy_resection_number_PD1_CD3', 'biopsy_resection_number_Tact_CD3',...
%                 });
%             
            %
            %  %  phenotype_table_CD3 = movevars(phenotype_table_CD3,{'Slide_ID','Grading'},'Before','biopsy_resection_number_phenotype_table_Tact_CD3');
            %
%             phenotype_table_CD3 =rmmissing(phenotype_table_CD3);
            
            phenotype_table_CD3 =sortrows(phenotype_table_CD3,'Grading','ascend');
            
            
            
            
            
            phenotype_table_panCK = outerjoin(phenotype_table_PDL1_panCK,phenotype_table_PD1_panCK, 'Keys',{'Slide_ID';'Grading'},'MergeKeys',true);
            phenotype_table_panCK = outerjoin(phenotype_table_panCK,phenotype_table_Tact_panCK, 'Keys',{'Slide_ID';'Grading'},'MergeKeys',true);
            
%             phenotype_table_panCK= table(phenotype_table_panCK.Slide_ID,phenotype_table_panCK.Grading,...
%                 phenotype_table_panCK.PDL1_panCK_SOX10_mean_vector_mean, phenotype_table_panCK.PD1_panCK_SOX10_mean_vector_mean, phenotype_table_panCK.Tact_panCK_SOX10_mean_vector_mean,...
%                 phenotype_table_panCK.PDL1_nuclei_count, phenotype_table_panCK.PD1_nuclei_count, phenotype_table_panCK.Tact_nuclei_count,...
%                 phenotype_table_panCK.PDL1_panCK_SOX10_count,  phenotype_table_panCK.PD1_panCK_SOX10_count,  phenotype_table_panCK.Tact_panCK_SOX10_count,...
%                 phenotype_table_panCK.PDL1_panCK_SOX10_density,  phenotype_table_panCK.PD1_panCK_SOX10_density,  phenotype_table_panCK.Tact_panCK_SOX10_density,...
%                 phenotype_table_panCK.PDL1_panCK_SOX10_percentage,phenotype_table_panCK.PD1_panCK_SOX10_percentage,  phenotype_table_panCK.Tact_panCK_SOX10_percentage,...
%                 phenotype_table_panCK.PDL1_total_tissue_area_in_pixel,  phenotype_table_panCK.PD1_total_tissue_area_in_pixel,  phenotype_table_panCK.Tact_total_tissue_area_in_pixel,...
%                 phenotype_table_panCK.PDL1_total_tissue_area_in_mm,  phenotype_table_panCK.PD1_total_tissue_area_in_mm,  phenotype_table_panCK.Tact_total_tissue_area_in_mm,...
%                 phenotype_table_panCK.biopsy_resection_number_phenotype_table_PDL1_panCK,  phenotype_table_panCK.biopsy_resection_number_phenotype_table_PD1_panCK,  phenotype_table_panCK.biopsy_resection_number,...
%                 'VariableNames',{'Slide_ID','Grading',...
%                 'PDL1_panCK_SOX10_mean_vector_mean','PD1_panCK_SOX10_mean_vector_mean','Tact_panCK_SOX10_mean_vector_mean',...
%                 'PDL1_nuclei_count','PD1_nuclei_count','Tact_nuclei_count',...
%                 'PDL1_panCK_SOX10_count', 'PD1_panCK_SOX10_count',  'Tact_panCK_SOX10_count',  ...
%                 'PDL1_panCK_SOX10_density', 'PD1_panCK_SOX10_density', 'Tact_panCK_SOX10_density', ...
%                 'PDL1_panCK_SOX10_percentage', 'PD1_panCK_SOX10_percentage',  'Tact_panCK_SOX10_percentage', ...
%                 'PDL1_total_tissue_area_in_pixel', 'PD1_total_tissue_area_in_pixel','Tact_total_tissue_area_in_pixel',...
%                 'PDL1_total_tissue_area_in_mm', 'PD1_total_tissue_area_in_mm','Tact_total_tissue_area_in_mm',...
%                 'biopsy_resection_number_PDL1_panCK', 'biopsy_resection_number_PD1_panCK','biopsy_resection_number_Tact_panCK'});

        phenotype_table_panCK= table(phenotype_table_panCK.Slide_ID,phenotype_table_panCK.Grading,...
            phenotype_table_panCK.PDL1_panCK_mean_vector_mean, phenotype_table_panCK.PD1_panCK_mean_vector_mean, phenotype_table_panCK.Tact_panCK_mean_vector_mean,...
            phenotype_table_panCK.PDL1_nuclei_count, phenotype_table_panCK.PD1_nuclei_count, phenotype_table_panCK.Tact_nuclei_count,...
            phenotype_table_panCK.PDL1_panCK_Inclusive_count,  phenotype_table_panCK.PD1_panCK_Inclusive_count,  phenotype_table_panCK.Tact_panCK_Inclusive_count,...
            phenotype_table_panCK.PDL1_panCK_Inclusive_density,  phenotype_table_panCK.PD1_panCK_Inclusive_density,  phenotype_table_panCK.Tact_panCK_Inclusive_density,...
            phenotype_table_panCK.PDL1_panCK_Inclusive_percentage,phenotype_table_panCK.PD1_panCK_Inclusive_percentage,  phenotype_table_panCK.Tact_panCK_Inclusive_percentage,...
            phenotype_table_panCK.PDL1_panCK_Exclusive_count,  phenotype_table_panCK.PD1_panCK_Exclusive_count,  phenotype_table_panCK.Tact_panCK_Exclusive_count,...
            phenotype_table_panCK.PDL1_panCK_Exclusive_density,  phenotype_table_panCK.PD1_panCK_Exclusive_density,  phenotype_table_panCK.Tact_panCK_Exclusive_density,...
            phenotype_table_panCK.PDL1_panCK_Exclusive_percentage,phenotype_table_panCK.PD1_panCK_Exclusive_percentage,  phenotype_table_panCK.Tact_panCK_Exclusive_percentage,...
            phenotype_table_panCK.PDL1_total_tissue_area_in_pixel,  phenotype_table_panCK.PD1_total_tissue_area_in_pixel,  phenotype_table_panCK.Tact_total_tissue_area_in_pixel,...
            phenotype_table_panCK.PDL1_total_tissue_area_in_mm,  phenotype_table_panCK.PD1_total_tissue_area_in_mm,  phenotype_table_panCK.Tact_total_tissue_area_in_mm,...
            phenotype_table_panCK.biopsy_resection_number_phenotype_table_PDL1_panCK,  phenotype_table_panCK.biopsy_resection_number_phenotype_table_PD1_panCK,  phenotype_table_panCK.biopsy_resection_number,...
            'VariableNames',{'Slide_ID','Grading',...
            'PDL1_panCK_mean_vector_mean','PD1_panCK_mean_vector_mean','Tact_panCK_mean_vector_mean',...
            'PDL1_nuclei_count','PD1_nuclei_count','Tact_nuclei_count',...
            'PDL1_panCK_Inclusive_count', 'PD1_panCK_Inclusive_count',  'Tact_panCK_Inclusive_count',  ...
            'PDL1_panCK_Inclusive_density', 'PD1_panCK_Inclusive_density', 'Tact_panCK_Inclusive_density', ...
            'PDL1_panCK_Inclusive_percentage', 'PD1_panCK_Inclusive_percentage',  'Tact_panCK_Inclusive_percentage', ...
            'PDL1_panCK_Exclusive_count', 'PD1_panCK_Exclusive_count',  'Tact_panCK_Exclusive_count',  ...
            'PDL1_panCK_Exclusive_density', 'PD1_panCK_Exclusive_density', 'Tact_panCK_Exclusive_density', ...
            'PDL1_panCK_Exclusive_percentage', 'PD1_panCK_Exclusive_percentage',  'Tact_panCK_Exclusive_percentage', ...
            'PDL1_total_tissue_area_in_pixel', 'PD1_total_tissue_area_in_pixel','Tact_total_tissue_area_in_pixel',...
            'PDL1_total_tissue_area_in_mm', 'PD1_total_tissue_area_in_mm','Tact_total_tissue_area_in_mm',...
            'biopsy_resection_number_PDL1_panCK', 'biopsy_resection_number_PD1_panCK','biopsy_resection_number_Tact_panCK'});
    
%             phenotype_table_panCK =rmmissing(phenotype_table_panCK);
            
            phenotype_table_panCK =sortrows(phenotype_table_panCK,'Grading','ascend');
            
            filename_phenotype_table_CD3 =strcat(path_annotation,'Filtered_phenotype_table_CD3_',annotation_name,'.csv');
            writetable(phenotype_table_CD3, filename_phenotype_table_CD3);
            
            filename_phenotype_table_panCK =strcat(path_annotation,'Filtered_phenotype_table_panCK_',annotation_name,'.csv');
            writetable(phenotype_table_panCK, filename_phenotype_table_panCK);
            
            %All parsing done
            close all;
            %Bar plots across kits
            fprintf('Bar plots across kits..\n');
            name_list_CD3=phenotype_table_CD3.Properties.VariableNames;
            column_index_list_bar_CD3 = 3:2:length(name_list_CD3)-2;
            
            name_list_panCK=phenotype_table_panCK.Properties.VariableNames;
            column_index_list_bar_panCK = 3:3:length(name_list_panCK)-3;
            
            parse_csv_and_bar_plot_across_kits(path_annotation,phenotype_table_panCK,column_index_list_bar_panCK,'panCK');
            parse_csv_and_bar_plot_across_kits(path_annotation,phenotype_table_CD3,column_index_list_bar_CD3,'CD3');
            
            
            close all;
        end
        tEnd = toc(tStart_iter);
        fprintf('One set of Qupath feature analysis done for all images %d hours %d minutes and %2.2f seconds for slides.\n\n\n', floor(tEnd/3600),floor(rem(tEnd,3600)/60), rem(tEnd,60));
        
        
        
        
    end
    
end

tEnd = toc(tStart);
fprintf('All Qupath feature parsed for all images %d hours %d minutes and %2.2f seconds for slides.\n', floor(tEnd/3600),floor(rem(tEnd,3600)/60), rem(tEnd,60));

