%Script to generate figure 4
% All rights reserved, Malay Singh, A*STAR, BII CVPD 2022

%function figplot_plot_fig4

input_file_name = 'C:\manuscript_figure_package\data\TopHat_rosin_non_zero\across_grading_WSI\All_kits_phenotype_table_rosin_non_zero_20201201_parsed.csv';
input_tissue_file_name ='C:\manuscript_figure_package\data\TopHat_rosin_non_zero\across_prediction_WSI\All_kits_phenotype_table.csv';
plot_file_name_4A = 'C:\manuscript_figure_package\plots\fig4\4A_PDL1_panCK_grading.jpg';

plot_file_name_4C1 = 'C:\manuscript_figure_package\plots\fig4\4C1_PDL1_CD68_metastasis.jpg';
plot_file_name_4C2 = 'C:\manuscript_figure_package\plots\fig4\4C2_PDL1_CD68_panCK_metastasis.jpg';


plot_file_name_4D1 = 'C:\manuscript_figure_package\plots\fig4\4D1_PDL1_CD68_recurrence.jpg';
plot_file_name_4D2 = 'C:\manuscript_figure_package\plots\fig4\4D2_PDL1_CD68_panCK_recurrence.jpg';


if(isfile(input_file_name))

    plot_file_name_4B1 = 'C:\manuscript_figure_package\plots\fig4\4B1_PDL1_CD68_tissue.jpg';
    plot_file_name_4B2 = 'C:\manuscript_figure_package\plots\fig4\4B2_PDL1_CD68_panCK_tissue.jpg';

    phenotype_table = readtable(input_tissue_file_name,'PreserveVariableNames',true);
    phenotype_table.model = phenotype_table.Grading;
    column_name = phenotype_table.Properties.VariableNames;
    tt = column_name';


    %Fig4b CD68 across tissue groups
    xaxisname = 'Tissue Type';
    yaxisname = 'Cell Density (#cells/mm^2)';
    title_name = 'PDL1 Kit: CD68 Exclusive Cell Density (#cells/mm^2)';
    column_index= 99;
    plot_fig4_violins_tissue(plot_file_name_4B1,phenotype_table,column_index,xaxisname,yaxisname,title_name)


    %Fig4b CD68 w.r.t panCK across metastasis groups
    xaxisname = 'Tissue Type';
    yaxisname = 'Mean of Neighbour Cell Density (#cells/mm^2)';
    title_name = 'PDL1 Kit: CD68 Exclusive from panCK/SoX10 Exclusive Mean of Neighbour Cell Density (#cells/mm^2)';
    column_index= 886;
    plot_fig4_violins_tissue(plot_file_name_4B2,phenotype_table,column_index,xaxisname,yaxisname,title_name)







    phenotype_table = readtable(input_file_name,'PreserveVariableNames',true);


    column_name = phenotype_table.Properties.VariableNames;
    tt = column_name';
    rows_index = (string(phenotype_table.Metastasis) == string('X'));
    phenotype_table= phenotype_table(~rows_index,:);

    clear class_vector
    for c_index = 1:height(phenotype_table)
        class_name_t = char(phenotype_table.Metastasis(c_index));
        switch class_name_t
            case {'N'}
                class_name_num = char('No Metastasis');
            case {'Y'}
                class_name_num = char('Metastasis');
        end

        class_vector{c_index} = class_name_num;
    end
    phenotype_table = [ phenotype_table table(class_vector', 'VariableNames', {'model'}) ];
    clear class_vector

    %Fig4b CD68 across metastasis groups
    xaxisname = 'Metastasis Status';
    yaxisname = 'Cell Density (#cells/mm^2)';
    title_name = 'PDL1 Kit: CD68 Exclusive Cell Density (#cells/mm^2)';
    column_index= 98;
    plot_fig4_violins(plot_file_name_4C1,phenotype_table,column_index,xaxisname,yaxisname,title_name)




    %Fig4b CD68 w.r.t panCK across metastasis groups
    xaxisname = 'Metastasis Status';
    yaxisname = 'Mean of Neighbour Cell Density (#cells/mm^2)';
    title_name = 'PDL1 Kit: CD68 Exclusive from panCK/SoX10 Exclusive Mean of Neighbour Cell Density (#cells/mm^2)';
    column_index= 885;
    plot_fig4_violins(plot_file_name_4C2,phenotype_table,column_index,xaxisname,yaxisname,title_name)




    phenotype_table = readtable(input_file_name,'PreserveVariableNames',true);

    rows_index = (string(phenotype_table.Local_recurrence) == string('X'));
    phenotype_table= phenotype_table(~rows_index,:);

    clear class_vector
    for c_index = 1:height(phenotype_table)
        class_name_t = char(phenotype_table.Local_recurrence(c_index));
        switch class_name_t
            case {'N'}
                class_name_num = char('No Local Recurrence');
            case {'Y'}
                class_name_num = char('Local Recurrence');
        end

        class_vector{c_index} = class_name_num;
    end
    phenotype_table = [ phenotype_table table(class_vector', 'VariableNames', {'model'}) ];
    clear class_vector

    %Fig4d CD68 across Recurrence groups
    xaxisname = 'Local Recurrence Status';
    yaxisname = 'Cell Density (#cells/mm^2)';
    title_name = 'PDL1 Kit: CD68 Exclusive Cell Density (#cells/mm^2)';
    column_index= 98;
    plot_fig4_violins(plot_file_name_4D1,phenotype_table,column_index,xaxisname,yaxisname,title_name)




    %Fig4d CD68 w.r.t panCK across Recurrence groups
    xaxisname = 'Local Recurrence Status';
    yaxisname = 'Mean of Neighbour Cell Density (#cells/mm^2)';
    title_name = 'PDL1 Kit: CD68 Exclusive from panCK/SoX10 Exclusive Mean of Neighbour Cell Density (#cells/mm^2)';
    column_index= 885;
    plot_fig4_violins(plot_file_name_4D2,phenotype_table,column_index,xaxisname,yaxisname,title_name)




    %Fig4a panck across grading groups
    phenotype_table = readtable(input_file_name,'PreserveVariableNames',true);
    xaxisname = 'Grading (Gleason Score)';
    yaxisname = 'Cell Density (#cells/mm^2)';
    title_name = 'PDL1 Kit: panCK/SoX10 Exclusive Cell Density (#cells/mm^2)';
    column_index= 100;
    clear class_vector
    for c_index = 1:height(phenotype_table)
        class_name_t = char(phenotype_table.Grading(c_index));
        switch class_name_t
            case {'6(3+3)','7(3+4)','7(4+3)'}
                class_name_num = char(class_name_t);
            otherwise
                class_name_num = char('8 to 9');
        end

        class_vector{c_index} = class_name_num;
    end
    phenotype_table = [ phenotype_table table(class_vector', 'VariableNames', {'model'}) ];
    clear class_vector
    plot_fig4_violins(plot_file_name_4A,phenotype_table,column_index,xaxisname,yaxisname,title_name);


end






close all;
