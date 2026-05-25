%Function to define standard phenotype figure properties according 
%INPUT
% phenotype_list: List of phenotypes
% kit_title: Kit name
% color_flag: Color flag to indentify individual phenotype type. 
 %OUTPUT
% fig_title: Title of figure 
% y_label: Y axis label
% xtick_labels: Xtick labels
% Steps:
% 1) Replace all the CSV header names to corresponding elaborate spatial
% phenotype name
% 2) Define xticks according to their colors
% 3) Return the variables.

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function [fig_title, y_label,xtick_labels] = define_standard_fig_properties(phenotype_list,kit_title,color_flag)


    if(contains(phenotype_list{1},'_density'))

        for i = 1:length(phenotype_list)
            xtick_name = char(strrep(strrep(string(phenotype_list{i}),'_',' '),' density',''));
            switch(color_flag(i))
                case 1
                    xtick_labels{i} = strcat('\color{blue}',32,xtick_name);
                case 0
                    if(~contains(xtick_name,'Inclusive'))
                        xtick_labels{i} = strcat('\color{red}',32,xtick_name);
                    else
                        xtick_labels{i} = strcat('\color{black}',32,xtick_name);
                    end
            end
        end
       y_label ='Cell Density (#cells/mm^2)';
       fig_title= strcat(kit_title,32,'phenotypes: Cell Density (#cells/mm^2)');
    end

    if(contains(phenotype_list{1},'_mean'))
        for i = 1:length(phenotype_list)
            xtick_name = char(strrep(strrep(string(phenotype_list{i}),'_',' '),' mean',''));
            switch(color_flag(i))
                case 1
                    xtick_labels{i} = strcat('\color{blue}',32,xtick_name);
                case 0
                    if(~contains(xtick_name,'Inclusive'))
                        xtick_labels{i} = strcat('\color{red}',32,xtick_name);
                    else
                        xtick_labels{i} = strcat('\color{black}',32,xtick_name);
                    end
            end
        end
       y_label ='Mean of Mean Cell Intensity';
       fig_title = strcat(kit_title,32,'phenotypes: Mean of Mean Cell Intensity');
    end


    if(contains(phenotype_list{1},'_median'))
        for i = 1:length(phenotype_list)
            xtick_name = char(strrep(strrep(string(phenotype_list{i}),'_',' '),' median',''));
            switch(color_flag(i))
                case 1
                    xtick_labels{i} = strcat('\color{blue}',32,xtick_name);
                case 0
                    if(~contains(xtick_name,'Inclusive'))
                        xtick_labels{i} = strcat('\color{red}',32,xtick_name);
                    else
                        xtick_labels{i} = strcat('\color{black}',32,xtick_name);
                    end
            end
        end
        y_label ='Median of Mean Cell Intensity';
        fig_title = strcat(kit_title,32,'phenotypes: Median of Mean Cell Intensity');
       
    end

    if(contains(phenotype_list{1},'_mode'))

        for i = 1:length(phenotype_list)
            xtick_name = char(strrep(strrep(string(phenotype_list{i}),'_',' '),' mode',''));

            switch(color_flag(i))
                case 1
                    xtick_labels{i} = strcat('\color{blue}',32,xtick_name);
                case 0
                    if(~contains(xtick_name,'Inclusive'))
                        xtick_labels{i} = strcat('\color{red}',32,xtick_name);
                    else
                        xtick_labels{i} = strcat('\color{black}',32,xtick_name);
                    end
            end
        end
        y_label ='Mode of Mean Cell Intensity';
        fig_title = strcat(kit_title,32,'phenotypes: Mode of Mean Cell Intensity');
       
    end
end
