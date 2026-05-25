%Function to do get slide metadata for batch 4 and 6

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020


function slide_meta_data =  get_slide_meta_data_batch_4(slideID,kit_name)

    slideID = extractBefore(slideID,'_S');

    slide_meta_data.kit_name = kit_name;
    slide_meta_data.slideID = strrep(slideID,'_',' ');


    filename_slide_PDL1 ='C:\Users\malays_bii\Desktop\biopsy_results_20240320\_docs\Slide_ID_with_date_batch_recurrence_metastasis_S2_PDL1_4.csv';  %Permanent link batch 4
    filename_slide_PD1 ='C:\Users\malays_bii\Desktop\biopsy_results_20240320\_docs\Slide_ID_with_date_batch_recurrence_metastasis_S3_PD1_4.csv';  %Permanent link batch 4
    filename_slide_Tact ='C:\Users\malays_bii\Desktop\biopsy_results_20240320\_docs\Slide_ID_with_date_batch_recurrence_metastasis_S4_Tact_4.csv';  %Permanent link batch 4
    
    phenotype_table_slide_PDL1 = readtable(filename_slide_PDL1,'PreserveVariableNames',true);
    phenotype_table_slide_PD1 = readtable(filename_slide_PD1,'PreserveVariableNames',true);
    phenotype_table_slide_Tact = readtable(filename_slide_Tact,'PreserveVariableNames',true);
     
    switch kit_name
        case {'pd-l1','PDL-1'}
            phenotype_table_slide = phenotype_table_slide_PDL1;
        case {'pd-1','PD-1'}
            phenotype_table_slide = phenotype_table_slide_PD1;
        case {'t-act','T-act'}
            phenotype_table_slide = phenotype_table_slide_Tact;
    end

    row_index = (string(phenotype_table_slide.Slide_ID) == string(slideID));
    if(sum(row_index(:)== 1))

        slide_meta_data.Grading =string(cell2mat(phenotype_table_slide.Grading(row_index)));
        slide_meta_data.Local_Recurrence = string(cell2mat(phenotype_table_slide.Local_recurrence(row_index)));
        slide_meta_data.Metastasis = string(cell2mat(phenotype_table_slide.Metastasis(row_index)));
        slide_meta_data.Pathology_ID = strrep(string(cell2mat(phenotype_table_slide.Pathology_ID(row_index))),'_',' ');
        slide_meta_data.batch_id = phenotype_table_slide.batch(row_index);
    else
        error('Wrong slideID %s\n',slideID);
    end

end
