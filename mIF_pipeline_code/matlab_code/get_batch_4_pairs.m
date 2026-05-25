function [pattern_PDL1, pattern_PD1, pattern_Tact] = get_batch_4_pairs()

filename_slide_PDL1 ='C:\Users\malays_bii\Desktop\biopsy_results_20240320\_docs\Slide_ID_S2_PDL1_4_paired.csv';  %Permanent link batch 4 PDL1
filename_slide_PD1 ='C:\Users\malays_bii\Desktop\biopsy_results_20240320\_docs\Slide_ID_S3_PD1_4_paired.csv';  %Permanent link batch 4 PD1
filename_slide_Tact ='C:\Users\malays_bii\Desktop\biopsy_results_20240320\_docs\Slide_ID_S4_Tact_4_paired.csv';  %Permanent link batch 4 Tact

phenotype_table_slide_PDL1 = readtable(filename_slide_PDL1,'PreserveVariableNames',true);
phenotype_table_slide_PD1 = readtable(filename_slide_PD1,'PreserveVariableNames',true);
phenotype_table_slide_Tact = readtable(filename_slide_Tact,'PreserveVariableNames',true);

pattern_PDL1 = string(phenotype_table_slide_PDL1.Slide_name_PDL1);
pattern_PD1 = string(phenotype_table_slide_PD1.Slide_name_PD1);
pattern_Tact = string(phenotype_table_slide_Tact.Slide_name_Tact);

end

