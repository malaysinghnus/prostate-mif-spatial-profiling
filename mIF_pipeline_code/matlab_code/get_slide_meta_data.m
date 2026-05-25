%Function to do get slide metadata for batches 1 to 3

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020


function slide_meta_data =  get_slide_meta_data(slideID,kit_name)

    slideID = extractBefore(slideID,'_S');

    slide_meta_data.kit_name = kit_name;
    slide_meta_data.slideID = strrep(slideID,'_',' ');

    filename_slide ='G:\Malay_Analysis_Prostate\_docs\Slide_ID_with_date_batch_recurrence_metastasis_1_3.csv';  %Permanent link batch 1 to 3
    if(~isfile(filename_slide))
        filename_slide ='D:\codes\Multiplex_Ultivue\_docs\Slide_ID_with_date_batch_recurrence_metastasis_1_3.csv'; %Permanent link batch 1 to 3
    end
    phenotype_table_slide = rmmissing(readtable(filename_slide,'PreserveVariableNames',true));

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
