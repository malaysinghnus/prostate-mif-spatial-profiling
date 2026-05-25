%Function to clean class pair names for plots
% INPUT:
% xvalues: Class pair names 

% OUTPUT
% xvalues_c: cleaned  Class pair names 

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020


function xvalues_c =  clean_class_pair_names(xvalues)

    xvalues_c = strrep(xvalues,'Count_',' ');
    xvalues_c = strrep(xvalues_c,'Pvalue_',' ');
    xvalues_c = strrep(xvalues_c,'3_H','3 vs H');    
    xvalues_c = strrep(xvalues_c,'4_H','4 vs H');
    xvalues_c = strrep(xvalues_c,'5_H','5 vs H');
    xvalues_c = strrep(xvalues_c,'l_H','l vs H');
    xvalues_c = strrep(xvalues_c,'3)_','3) vs ');
    xvalues_c = strrep(xvalues_c,'4)_','4) vs ');
    xvalues_c = strrep(xvalues_c,'5)_','5) vs ');
    xvalues_c = strrep(xvalues_c,'ce_N','ce vs N');
    xvalues_c = strrep(xvalues_c,'is_N','is vs N');
    xvalues_c = strrep(xvalues_c,'_',' ');

end