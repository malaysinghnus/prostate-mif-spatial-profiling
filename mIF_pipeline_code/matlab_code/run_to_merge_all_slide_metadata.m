%Script to match recurrence and metastasis data in many CSV into one consolidated CSV

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

clear all;clc;close all
tStart = tic;





filename_slide ='G:\Malay_Analysis_Prostate\_docs\Slide_ID_with_date_batch_1_3.csv';  %Permanent link batch 1 to 3
filename_slide_ID_match ='G:\Malay_Analysis_Prostate\_docs\ID_match_list.csv';  %Permanent link batch 1 to 3
filename_slide_prognosis ='G:\Malay_Analysis_Prostate\_docs\Prognosis_data.csv';  %Permanent link batch 1 to 3
filename_slide_renamed ='G:\Malay_Analysis_Prostate\_docs\renamed_list.csv';  %Permanent link batch 1 to 3
filename_slide_merged_all ='G:\Malay_Analysis_Prostate\_docs\renamed_list_merged.csv';  %Permanent link batch 1 to 3
if(~isfile(filename_slide))
    filename_slide ='D:\codes\Multiplex_Ultivue\_docs\Slide_ID_with_date_batch_1_3.csv'; %Permanent link batch 1 to 3
    filename_slide_ID_match ='D:\codes\Multiplex_Ultivue\_docs\ID_match_list.csv';  %Permanent link batch 1 to 3
    filename_slide_prognosis ='D:\codes\Multiplex_Ultivue\_docs\Prognosis_data.csv';  %Permanent link batch 1 to 3
    filename_slide_renamed ='D:\codes\Multiplex_Ultivue\_docs\renamed_list.csv';  %Permanent link batch 1 to 3
    filename_slide_merged_all ='D:\codes\Multiplex_Ultivue\_docs\renamed_list_merged.csv';  %Permanent link batch 1 to 3
    
end
phenotype_table_slide = readtable(filename_slide,'PreserveVariableNames',true);
phenotype_table_slide_ID_match = readtable(filename_slide_ID_match,'PreserveVariableNames',true);
phenotype_table_slide_prognosis = readtable(filename_slide_prognosis,'PreserveVariableNames',true);

phenotype_table_slide_renamed= readtable(filename_slide_renamed,'PreserveVariableNames',true);
phenotype_table_slide_prognosis = phenotype_table_slide_prognosis(:, [1,3,4]);
table_new  = rmmissing(phenotype_table_slide_renamed(:,[6,7,8,11]));
table_new.Slide_ID   = extractBefore(table_new.Slide_Name_Updated,'_S');
table_new= rmmissing(table_new);
table_new = table_new(:,[2,4,5]);

% phenotype_table_slide_ID_match.Slide_ID = extractBefore(phenotype_table_slide_ID_match.Slide_Name,'_S');

% table_temp = outerjoin(phenotype_table_slide,phenotype_table_slide_ID_match, 'Keys',{'Slide_ID'},'MergeKeys',true);

phenotype_table_slide_prognosis = sortrows(phenotype_table_slide_prognosis,'Pathology_ID','ascend');
phenotype_table_slide_prognosis = phenotype_table_slide_prognosis(27:end,:);

table_temp2 = outerjoin(table_new,phenotype_table_slide_prognosis, 'Keys',{'Pathology_ID'},'MergeKeys',true);
table_temp2 = sortrows(table_temp2,'Slide_ID','ascend');
table_temp2 = table_temp2(5:end,:);
table_temp3 =  outerjoin(table_temp2,phenotype_table_slide, 'Keys',{'Slide_ID'},'MergeKeys',true);
table_temp3=movevars(table_temp3,{'Pathology_ID';'Slide_Name_Updated'},'After','Slide_ID');


% filename_slide_merged_cleaned ='G:\Malay_Analysis_Prostate\_docs\renamed_list_merged_cleaned.csv';  %Permanent link batch 1 to 3

% table_temp4 =  rmmissing(table_temp3);

writetable(table_temp3,filename_slide_merged_all);
% writetable(table_temp4,filename_slide_merged_cleaned);

close all;

tEnd = toc(tStart);
fprintf('Time taken: %s\n', convert_tic_to_time(tEnd));
