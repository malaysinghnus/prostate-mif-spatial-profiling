%Function to parse the input vectors  and do correlation analysis
%INPUT:
% data_1: First phenotype
% data_2: Second phenotype

%OUTPUT
%All analysis files are saved in input_folder  according to kit name and
%phenotype into filename_scatter_plot/xxx

%Steps
% 1) Extract phenotype columns and define output file name
% 2) Do correlation analysis using MATLAB libraries and save the correlation analysis.
% 3)Plot the scatter plot with the fitted straight line.

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020
function r_val = analyse_correlation_non_verbose(data_1,data_2,name_1,name_2)

    T = table(data_1,data_2,'VariableNames',{name_1,name_2});

    T_data= rmmissing(T);

    T_data=sortrows(T_data,name_1,'ascend');

    t_1= table2array(T_data(:,1));

    t_2=table2array(T_data(:,2));

    R = corrcoef(t_1,t_2,'Rows','pairwise');
    if(height(T_data)==1)

        fprintf('Pearson Correlation Coefficient between %s and %s  is: %2.3f\nSkipping\n',name_1,name_2, R);
        return;
    end
    if(isnan(R(2,1)))

        fprintf('Pearson Correlation Coefficient between %s and %s  is: %2.3f\nSkipping\n',name_1,name_2, R(2,1));
        r_val = R(2,1);

    else
        fprintf('Pearson Correlation Coefficient between %s and %s  is: %2.3f\n',name_1,name_2, R(2,1));
        r_val = R(2,1);

    end
end
