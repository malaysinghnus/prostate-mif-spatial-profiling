%Script to read the  QC csv files in the folder for HE, PDL1, PD1, Tact
%kits and generate the csv with biopsy_resection_number with slide id


clear all; close all; clc;

tStart_all = tic;


HE_path = "C:\Users\malays_bii\Desktop\biopsy_results_20240320\_docs\Batch_4_HE.csv";
PDL1_path = "C:\Users\malays_bii\Desktop\biopsy_results_20240320\_docs\Batch_4_PDL1.csv";
PD1_path = "C:\Users\malays_bii\Desktop\biopsy_results_20240320\_docs\Batch_4_PD1.csv";
Tact_path = "C:\Users\malays_bii\Desktop\biopsy_results_20240320\_docs\Batch_4_Tact.csv";
grading_path = "Z:\Malay_workspace\B4_Biopsy\batch4_gs.mat";

load(grading_path, 'four_batch_gs');
Grading_Table = cell2table(four_batch_gs,"VariableNames",["Slide_ID","Grading"]);
Grading_Table.Slide_ID = strrep(Grading_Table.Slide_ID,"_Scan1","");


% Load HE
HE_table = readtable(HE_path,'PreserveVariableNames',true);

% Load PDL1, PD1, Tact
PDL1_table = readtable(PDL1_path,'PreserveVariableNames',true);
PD1_table = readtable(PD1_path,'PreserveVariableNames',true);
Tact_table = readtable(Tact_path,'PreserveVariableNames',true);

%selected_PDL1 = PDL1_table.visual_check==1;
selected_PDL1_table = PDL1_table(PDL1_table.visual_check==1,:);
selected_PD1_table = PD1_table(PD1_table.visual_check==1,:);
selected_Tact_table = Tact_table(Tact_table.visual_check==1,:);

selected_PD1_temp = removevars(selected_PD1_table,{'kit_name','PD1_nuclei_count','nuclei_count_check','visual_check'});
selected_PDL1_temp = removevars(selected_PDL1_table,{'kit_name','PDL1_nuclei_count','nuclei_count_check','visual_check'});
selected_Tact_temp = removevars(selected_Tact_table,{'kit_name','Tact_nuclei_count','nuclei_count_check','visual_check'});

selected_all = outerjoin(selected_PDL1_temp,selected_PD1_temp,'MergeKeys',true);
selected_all = outerjoin(selected_all,selected_Tact_temp,'MergeKeys',true);
selected_all = outerjoin(selected_all,HE_table,'MergeKeys',true);
selected_all = outerjoin(selected_all,Grading_Table,'MergeKeys',true);
selected_all = movevars(selected_all,'Slide_ID','Before','Slide_name_PDL1');
selected_all = movevars(selected_all,'Slide_name_HE','Before','Slide_name_PDL1');
selected_all = movevars(selected_all,'Grading','After','Slide_name_Tact');

writetable(selected_all,'C:\Users\malays_bii\Desktop\biopsy_results_20240320\_docs\Batch_4_selected.csv','Delimiter',',')  
% Now this CSV is manually edited to add batch id and pathology ID. 
% Run run_to_prepare_batch_4_metadata.m

tEnd = toc(tStart_all);
fprintf('All done in : %s\n',convert_tic_to_time(tEnd));

