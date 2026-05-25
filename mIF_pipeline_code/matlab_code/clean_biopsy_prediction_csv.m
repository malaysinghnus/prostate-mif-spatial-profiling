%Function to do remove all wrong  (low quality registration)
% Batch 4 : Biopsy dataset
%INPUT
% phenotype_table: input phenotype table
% kit_name: kit name
%OUTPUT
% phenotype_table_cleaned: output phenotype table


% All rights reserved, Malay Singh, A*STAR, BII-CVPD 2024
function phenotype_table_cleaned = clean_biopsy_prediction_csv(phenotype_table,  kit_name )

    tStart = tic;

    filename_slide_PDL1 ='C:\Users\malays_bii\Desktop\biopsy_results_20240320\_docs\Slide_ID_S2_PDL1_4_paired_alignment_QC_Longjie_parsed.csv';  %Permanent link batch 4
    filename_slide_PD1 ='C:\Users\malays_bii\Desktop\biopsy_results_20240320\_docs\Slide_ID_S3_PD1_4_paired_alignment_QC_Longjie_parsed.csv';  %Permanent link batch 4
    filename_slide_Tact ='C:\Users\malays_bii\Desktop\biopsy_results_20240320\_docs\Slide_ID_S4_Tact_4_paired_alignment_QC_Longjie_parsed.csv';  %Permanent link batch 4
    % note:0 bad;1 good;2 bad but can save


%     phenotype_table_cleaned = phenotype_table;
    switch lower(kit_name)
        case {'pd-l1','pdl1'}
            infile_name = filename_slide_PDL1;
            fprintf('in  %s to:\n%s\n',kit_name,infile_name);
        case {'pd-1','pd1'}    
            infile_name = filename_slide_PD1;
            fprintf('in  %s to:\n%s\n',kit_name,infile_name);
        case {'t-act','tact'}
            infile_name = filename_slide_Tact;
            fprintf('in  %s to:\n%s\n',kit_name,infile_name);   
    end

    phenotype_table_qc = readtable(infile_name,'PreserveVariableNames',true);
    rows_to_use =phenotype_table_qc.Alignment_Quality == 1; %Define QC labels to use
    
    phenotype_table_qc = phenotype_table_qc(rows_to_use,:);
    cleaned_slide_ID_list= transpose(string([phenotype_table_qc.Slide_ID]));

    % Find rows corresponding to names, preserving order
    [cleaned_rows,~]=find(phenotype_table.Slide_ID==cleaned_slide_ID_list);
    phenotype_table_cleaned = phenotype_table(cleaned_rows,:);    
    
    phenotype_table_cleaned =sortrows(phenotype_table_cleaned,'Slide_ID','ascend');

    tend = toc(tStart);
    fprintf('Processed %s. Time taken : %s\n',kit_name,convert_tic_to_time(tend));
end