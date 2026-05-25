%Function to generate patient rows for given phenotype
%INPUT:
%patient_table:
%patient_name:

%OUTPUT
%patient_row: patient's values

% All rights reserved, Malay Singh, A*STAR, BII, CVPD, 2021

function patient_row = get_row_from_patient_table(patient_table,patient_name)

    %      Tissue_names = ["Slide_ID","HE_Stroma","HE_Normal","HE_G3","HE_G4","HE_G5"];
    patient_row{1} = patient_name;
    patient_row{2} =NaN;
    patient_row{3} =NaN;
    patient_row{4} =NaN;
    patient_row{5} =NaN;
    patient_row{6} =NaN;

    rows_index = (string(patient_table.Grading) == string("HE_Stroma"));
    if(sum(rows_index)>0)
        patient_row{2} = table2array(patient_table(rows_index,3));
    end




    rows_index = (string(patient_table.Grading) == string("HE_Normal"));
    if(sum(rows_index)>0)
        patient_row{3} = table2array(patient_table(rows_index,3));
    end





    rows_index = (string(patient_table.Grading) == string("HE_G3"));
    if(sum(rows_index)>0)
        patient_row{4} = table2array(patient_table(rows_index,3));
    end





    rows_index = (string(patient_table.Grading) == string("HE_G4"));
    if(sum(rows_index)>0)
        patient_row{5} = table2array(patient_table(rows_index,3));
    end




    rows_index = (string(patient_table.Grading) == string("HE_G5"));
    if(sum(rows_index)>0)
        patient_row{6} = table2array(patient_table(rows_index,3));
    end

    close all;


end
