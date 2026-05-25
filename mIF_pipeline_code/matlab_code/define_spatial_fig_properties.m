%Function to define spatial phenotype figure properties according 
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


function [fig_title, y_label,xtick_labels] = define_spatial_fig_properties(phenotype_list,kit_title,color_flag)

    % 1)  mean of min
    if(contains(phenotype_list{1},'mean_of_min'))
        for i = 1:length(phenotype_list)
            xtick_name = char(strrep(strrep(string(phenotype_list{i}),'_',' '),' mean of min',''));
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
        y_label = 'Mean of Nearest Neighbour Distance (Micron)';
        fig_title=strcat(kit_title,32,'phenotypes pairs: Mean of Nearest Neighbour Distance (Micron)');
    end



    %         2)  mean of mean
    if(contains(phenotype_list{1},'mean_of_mean'))
        for i = 1:length(phenotype_list)
            xtick_name = char(strrep(strrep(string(phenotype_list{i}),'_',' '),' mean of mean',''));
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
        y_label = 'Mean of Average Neighbour distance(Micron)';
        fig_title=strcat(kit_title,32,'phenotypes pairs: Mean of Average Neighbour distance(Micron)');
    end

    %         3)  mean of median
    
    
    if(contains(phenotype_list{1},'mean_of_median'))
        for i = 1:length(phenotype_list)
            xtick_name = char(strrep(strrep(string(phenotype_list{i}),'_',' '),' mean of median',''));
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
        y_label = 'Mean of Median Neighbour distance(Micron)';
        fig_title=strcat(kit_title,32,'phenotypes pairs: Mean of Median Neighbour distance(Micron)');
    end

    
    %         4)  mean of mode
    
    
    
    
    if(contains(phenotype_list{1},'mean_of_mode'))
        for i = 1:length(phenotype_list)
            xtick_name = char(strrep(strrep(string(phenotype_list{i}),'_',' '),' mean of mode',''));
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
        y_label = 'Mean of Mode Neighbour distance(Micron)';
        fig_title=strcat(kit_title,32,'phenotypes pairs: Mean of Mode Neighbour distance(Micron)');
    end

    
    
    %
    %         1)  median of min
    if(contains(phenotype_list{1},'median_of_min'))
        for i = 1:length(phenotype_list)
            xtick_name = char(strrep(strrep(string(phenotype_list{i}),'_',' '),' median of min',''));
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
        y_label = 'Median of Nearest Neighbour Distance (Micron)';
        fig_title=strcat(kit_title,32,'phenotypes pairs: Median of Nearest Neighbour Distance (Micron)');
    end

    %         2)  median of mean


    if(contains(phenotype_list{1},'median_of_mean'))
        for i = 1:length(phenotype_list)
            xtick_name = char(strrep(strrep(string(phenotype_list{i}),'_',' '),' median of mean',''));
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
        y_label = 'Median of Average Neighbour distance(Micron)';
        fig_title=strcat(kit_title,32,'phenotypes pairs: Median of Average Neighbour distance(Micron)');
    end





    %         3)  median of median
    
    
    
    if(contains(phenotype_list{1},'median_of_median'))
        for i = 1:length(phenotype_list)
            xtick_name = char(strrep(strrep(string(phenotype_list{i}),'_',' '),' median of median',''));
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
        y_label = 'Median of Median Neighbour distance(Micron)';
        fig_title=strcat(kit_title,32,'phenotypes pairs: Median of Median Neighbour distance(Micron)');
    end
    
    %         4)  median of mode
    
    if(contains(phenotype_list{1},'median_of_mode'))
        for i = 1:length(phenotype_list)
            xtick_name = char(strrep(strrep(string(phenotype_list{i}),'_',' '),' median of mode',''));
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
        y_label = 'Median of Mode Neighbour distance(Micron)';
        fig_title=strcat(kit_title,32,'phenotypes pairs: Median of Mode Neighbour distance(Micron)');
    end

    
    
    %         1)  mode of min


    if(contains(phenotype_list{1},'mode_of_min'))
        for i = 1:length(phenotype_list)
            xtick_name = char(strrep(strrep(string(phenotype_list{i}),'_',' '),' mode of min',''));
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
        y_label = 'Mode of Nearest Neighbour Distance (Micron)';
        fig_title=strcat(kit_title,32,'phenotypes pairs: Mode of Nearest Neighbour Distance (Micron)');
    end


    %         2)  mode of mean




    if(contains(phenotype_list{1},'mode_of_mean'))
        for i = 1:length(phenotype_list)
            xtick_name = char(strrep(strrep(string(phenotype_list{i}),'_',' '),' mode of mean',''));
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
        y_label = 'Mode of Average Neighbour distance(Micron)';
        fig_title=strcat(kit_title,32,'phenotypes pairs: Mode of Average Neighbour distance(Micron)');
    end
    %         3)  mode of median
    
    
    
    if(contains(phenotype_list{1},'mode_of_median'))
        for i = 1:length(phenotype_list)
            xtick_name = char(strrep(strrep(string(phenotype_list{i}),'_',' '),' mode of median',''));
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
        y_label = 'Mode of Median Neighbour distance(Micron)';
        fig_title=strcat(kit_title,32,'phenotypes pairs: Mode of Median Neighbour distance(Micron)');
    end
    
    
    
    
    %         4)  mode of mode
   
    if(contains(phenotype_list{1},'mode_of_mode'))
        for i = 1:length(phenotype_list)
            xtick_name = char(strrep(strrep(string(phenotype_list{i}),'_',' '),' mode of mode',''));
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
        y_label = 'Mode of Mode Neighbour distance(Micron)';
        fig_title=strcat(kit_title,32,'phenotypes pairs: Mode of Mode Neighbour distance(Micron)');
    end

    %
    %
    %         1)  mean of neighbour count
    
    
    if(contains(phenotype_list{1},'mean_of_neighbour_count'))
        for i = 1:length(phenotype_list)
            xtick_name = char(strrep(strrep(string(phenotype_list{i}),'_',' '),' mean of neighbour count',''));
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
        y_label = 'Mean of Neighbour Count (#cells)';
        fig_title=strcat(kit_title,32,'phenotypes pairs: Mean of Neighbour Count (#cells)');
    end


    
    
    %         1)  median of neighbour count
    
    if(contains(phenotype_list{1},'median_of_neighbour_count'))
        for i = 1:length(phenotype_list)
            xtick_name = char(strrep(strrep(string(phenotype_list{i}),'_',' '),' median of neighbour count',''));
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
        y_label = 'Median of Neighbour Count (#cells)';
        fig_title=strcat(kit_title,32,'phenotypes pairs: Median of Neighbour Count (#cells)');
    end

    %         1)  mode of neighbour count
    
    if(contains(phenotype_list{1},'mode_of_neighbour_count'))
        for i = 1:length(phenotype_list)
            xtick_name = char(strrep(strrep(string(phenotype_list{i}),'_',' '),' mode of neighbour count',''));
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
        y_label = 'Mode of Neighbour Count (#cells)';
        fig_title=strcat(kit_title,32,'phenotypes pairs: Mode of Neighbour Count (#cells)');
    end
    
    %
    %         1)  mean of neighbour density
    
    if(contains(phenotype_list{1},'mean_of_neighbour_density_mm'))
        for i = 1:length(phenotype_list)
            xtick_name = char(strrep(strrep(string(phenotype_list{i}),'_',' '),' mean of neighbour density mm',''));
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
        y_label = 'Mean of Neighbour Cell Density (#cells/mm^2)';
        fig_title=strcat(kit_title,32,'phenotypes pairs: Mean of Neighbour Cell Density (#cells/mm^2)');
    end
    %         1)  median of neighbour density
    
    if(contains(phenotype_list{1},'median_of_neighbour_density_mm'))
        for i = 1:length(phenotype_list)
            xtick_name = char(strrep(strrep(string(phenotype_list{i}),'_',' '),' median of neighbour density mm',''));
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
        y_label = 'Median of Neighbour Cell Density (#cells/mm^2)';
        fig_title=strcat(kit_title,32,'phenotypes pairs: Median of Neighbour Cell Density (#cells/mm^2)');
    end
    %         1)  mode of neighbour density
    
    if(contains(phenotype_list{1},'mode_of_neighbour_density_mm'))
        for i = 1:length(phenotype_list)
            xtick_name = char(strrep(strrep(string(phenotype_list{i}),'_',' '),' mode of neighbour density mm',''));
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
        y_label = 'Mode of Neighbour Cell Density (#cells/mm^2)';
        fig_title=strcat(kit_title,32,'phenotypes pairs: Mode of Neighbour Cell Density (#cells/mm^2)');
    end
    %
end
