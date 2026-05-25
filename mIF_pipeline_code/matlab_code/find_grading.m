%Function to find grading of given patient
% INPUT
% phenotype_table: Table containg slide ID and grading pairs
% SlideID: Slide ID of slide to be found
% OUTPUT
% grading: grading of patient 'slideID' as stored in table
% Steps:
% 1) Identify row according to slideID
% 2) Identify grading with row_index
% 3) Return the variables.
% 
% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function grading=find_grading(phenotype_table,slideID)

    row_index = (string(phenotype_table.Slide_ID) == string(slideID));
    if(sum(row_index(:)== 1))

        grading = string(cell2mat(phenotype_table.Grading(row_index)));
    else
        error('Wrong slideID %s\n',slideID);        
    end
end