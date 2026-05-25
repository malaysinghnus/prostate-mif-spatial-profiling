%Script to read the  QC csv files in the folder for HE, PDL1, PD1, Tact
%kits and generate the csv with biopsy_resection_number with slide id


clear all; close all; clc;

tStart_all = tic;

% 
% selected_file ='C:\Users\malays_bii\Desktop\biopsy_results_20240320\_docs\Batch_4_selected.csv';
% metadata_file ='C:\Users\malays_bii\Desktop\biopsy_results_20240320\_docs\batch_4_metadata.csv';
% 
% 
% % Load HE
% selected_table = readtable(selected_file,'PreserveVariableNames',true);
% 
% % Load PDL1, PD1, Tact
% metadata_table = readtable(metadata_file,'PreserveVariableNames',true);
% 
% 
% selected_all = outerjoin(selected_table,metadata_table,'MergeKeys',true);
% selected_all = selected_all(selected_all.Slide_ID~="",:);
% writetable(selected_all,'C:\Users\malays_bii\Desktop\biopsy_results_20240320\_docs\Slide_ID_with_date_batch_recurrence_metastasis_4_all.csv','Delimiter',',')  
% Now this CSV is manually edited to remove extraneous columns  and check
% for missing data
%Final file is at 'C:\Users\malays_bii\Desktop\biopsy_results_20240320\_docs\Slide_ID_with_date_batch_recurrence_metastasis_4_edited.csv';

%Final file is at 'C:\Users\malays_bii\Desktop\biopsy_results_20240320\_docs\Slide_ID_with_date_batch_recurrence_metastasis_4.csv';


%20251226: Creating the list of cases with selected slides after QC etc. 

% No need to run the above script for this step.

feature_file ='C:\Users\malays_bii\Desktop\biopsy_results_20240320\_docs\All_kits_phenotype_table_WSI_4.csv';
metadata_file ='C:\Users\malays_bii\Desktop\biopsy_results_20240320\_docs\Slide_ID_with_date_batch_recurrence_metastasis_4_for_table.csv';

% Slide_ID_with_date_batch_recurrence_metastasis_4_for_table.CSV is after
% removing extreneous entries with same 
% Load features
feature_table = readtable(feature_file,'PreserveVariableNames',true);
feature_table_meta = feature_table(:,[1 2 3 4 5 6]);

% Load Combined metadata
metadata_table = readtable(metadata_file,'PreserveVariableNames',true);
metadata_table_selected  = metadata_table(:, [1 8 9]);

% biopsy_data = outerjoin(feature_table_meta,metadata_table_selected,'MergeKeys',true);
biopsy_data = innerjoin(feature_table_meta,metadata_table_selected);
% biopsy_data = biopsy_data(biopsy_data.Tissue_Type~="",:);
writetable(biopsy_data,'C:\Users\malays_bii\Desktop\biopsy_results_20240320\_docs\List_of_patients_PCa_4.csv','Delimiter',',')  
tEnd = toc(tStart_all);
fprintf('All done in : %s\n',convert_tic_to_time(tEnd));

