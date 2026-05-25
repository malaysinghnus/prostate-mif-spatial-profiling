%Function  to clean up rows with NaN i.e non-significant phenotypes
%INPUT
% table_temp_grouped: p-value matrix

%OUTPUT
% table_temp_grouped: cleaned p-value matrix

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2021

function table_temp_grouped = clean_pvalue_table(table_temp)

    table_temp_grouped = table_temp;
    for row_id = 1:height(table_temp)
        row_data  = table2array(table_temp(row_id,[2:end-1]));
        row_val_count = length(row_data);
        nan_row_count = sum(isnan(row_data));
        table_temp_grouped.Count_All(row_id)=row_val_count-nan_row_count;
    end
end