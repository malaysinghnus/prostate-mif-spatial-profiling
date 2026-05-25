%Function get the list of all slides ID according to batch and kit
%INPUT:
%batch_id: Batch ID
%kit|: name of kit. pdl1, pd1, tact, all

%OUTPUT:
%pattern: list of slideID to use
% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020



function pattern_qc_out = define_QC_slide_list(batch_id,kit_name)

    pattern = [];

    pattern =[pattern; define_slide_list(batch_id,'all')];
%     pattern =[pattern; define_slide_list(2,'all')];
%     pattern =[pattern; define_slide_list(2,'all')];
%     pattern =[pattern; define_slide_list(3,'all')];


    switch lower(kit_name)


        case {'pd-l1','pdl1'}
            set_bad_qc = ["17227_15_A21",  "P8720_A11", "15298_18", "P9396_A10",  "16544_18", "17070_18",  "19213_16", "15557_12_A15", "20258_17_A23" , "P8194_A15", "P9235_A8" ,  "P9746_A13"];
            pattern_qc = setdiff(pattern, set_bad_qc);
            pattern_qc_out= strcat(pattern_qc,'_S2_PDL1');

        case {'pd-1','pd1'}
            set_bad_qc = [  "17227_15_A21",  "P8720_A11", "15298_18", "P9396_A10",  "16544_18", "17070_18",  "19213_16", "15557_12_A15", "20258_17_A23" , "P8194_A15", "P9235_A8" ,  "P8965_D4","P9746_A13"];
            pattern_qc = setdiff(pattern, set_bad_qc);
            pattern_qc_out = strcat(pattern_qc,'_S3_PD1');

        case {'t-act','tact'}
            set_bad_qc = [ "17227_15_A21",  "P8720_A11", "15298_18", "P9396_A10",  "16544_18", "17070_18",  "19213_16", "15557_12_A15",  "20258_17_A23" , "P8194_A15", "P9235_A8" ,  "P9746_A13"];
            pattern_qc = setdiff(pattern, set_bad_qc);
            pattern_qc_out = strcat(pattern_qc,'_S4_Tact');
    end
    

end