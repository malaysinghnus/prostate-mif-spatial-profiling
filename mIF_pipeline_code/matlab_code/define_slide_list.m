%Function get the list of all slides ID according to batch and kit
%INPUT:
%batch_id: Batch ID
%kit|: name of kit. pdl1, pd1, tact, all

%OUTPUT:
%pattern: list of slideID to use


% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

% clear all;clc;close all


function pattern=define_slide_list(batch_id,kit_name)

    %Selecting the patients for analysis according to batch and kit

%     filename_slide ='G:\Malay_Analysis_Prostate\_docs\Slide_ID_with_date_batch_1_3.csv';  %Permanent link batch 1 to 3
%     if(~isfile(filename_slide))
%         filename_slide ='D:\codes\Multiplex_Ultivue\_docs\Slide_ID_with_date_batch_1_3.csv'; %Permanent link batch 1 to 3
%     end
%     
    
    filename_slide ='G:\Malay_Analysis_Prostate\_docs\Slide_ID_with_date_batch_recurrence_metastasis_1_3.csv';  %Permanent link batch 1 to 3
    if(~isfile(filename_slide))
        filename_slide ='D:\codes\Multiplex_Ultivue\_docs\Slide_ID_with_date_batch_recurrence_metastasis_1_3.csv'; %Permanent link batch 1 to 3
    end
       
    if(~isfile(filename_slide))
        filename_slide ='Y:\Malay_Analysis_Prostate\Slide_ID_with_date_batch_recurrence_metastasis_1_3.csv'; %Permanent link batch 1 to 3
    end
    
    
    
%     phenotype_table_slide = readtable(filename_slide,'PreserveVariableNames',true);
    phenotype_table_slide = readtable(filename_slide);
    rows_index = (phenotype_table_slide.batch == batch_id);
    phenotype_table_slide_temp = phenotype_table_slide(rows_index,:);

    phenotype_table_slide_temp.Slide_ID_PDL1 = strcat(phenotype_table_slide_temp.Slide_ID,'_S2_PDL1');
    phenotype_table_slide_temp.Slide_ID_PD1 = strcat(phenotype_table_slide_temp.Slide_ID,'_S3_PD1');
    phenotype_table_slide_temp.Slide_ID_Tact = strcat(phenotype_table_slide_temp.Slide_ID,'_S4_Tact');


    pattern = [phenotype_table_slide_temp.Slide_ID];

    switch lower(kit_name)

        case {'pd-1','pd1'}
            pattern = [phenotype_table_slide_temp.Slide_ID_PD1];
        case {'pd-l1','pdl1'}
            pattern = [phenotype_table_slide_temp.Slide_ID_PDL1];
        case {'t-act','tact'}
            pattern = [phenotype_table_slide_temp.Slide_ID_Tact];
    end
    pattern = string(pattern);

    close all;
end
