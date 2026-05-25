%Function to analyse qupath features for all gradings 6 to 9 using spatial features only.
%The analysis for the qupath features is done using ttest and bar chart.
% Steps:
%1) Read the CSV files
%2) compute grading wise bar chart
%3) compute p value using parse_csv_and_t_test()
%4) plot bar chart with p value. Save the phenotype with corresponding p value
%5) compute patient wise phenotype across kits in bar plot
%6) compute all the correlation between various phenotypes within and
%across kits using analyse_correlation_on_all_phenotypes()
% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020
% clear all;clc;close all

function run_to_analyse_qupath_feature_spatial_all_kits (folder_name_batch)

    tStart = tic;

    %
    % filename_slide ='D:\codes\Multiplex_Ultivue\_docs\Slide_ID_with_date.csv'; %Permanent link batch 1 and 2
    %     filename_slide ='D:\codes\Multiplex_Ultivue\_docs\Slide_ID_with_date_batch_1_3.csv'; %Permanent link batch 1 to 3
    % filename_slide ='D:\codes\Multiplex_Ultivue\_docs\Slide_ID_with_date_batch_3.csv'; %Permanent link batch 3

    %     input_path_list = ["D:\codes\Multiplex_Ultivue\grading_wise_analysis\20200924\"]; %Exhaustive feature batch 1:3 with spatial features
    % input_path_list = ["D:\codes\Multiplex_Ultivue\grading_wise_analysis\20200928\"]; %Exhaustive feature batch 1:2 with spatial features
    % input_path_list = ["D:\codes\Multiplex_Ultivue\grading_wise_analysis\20200929\"]; %Exhaustive feature batch 3 with spatial features

    switch folder_name_batch
        case '20210104_batch_1_to_3'
            filename_slide ='G:\Malay_Analysis_Prostate\_docs\Slide_ID_with_date_batch_1_3.csv';  %Permanent link batch 1 to 3
            input_path_list = ["G:\Malay_Analysis_Prostate\grading_wise_analysis\20210104_batch_1_to_3\"]; %Exhaustive feature batch 1:3 with spatial features
        case '20210104_batch_1_and_2'
            filename_slide ='G:\Malay_Analysis_Prostate\_docs\Slide_ID_with_date.csv';  %Permanent link batch 1 and 2
            input_path_list = ["G:\Malay_Analysis_Prostate\grading_wise_analysis\20210104_batch_1_and_2\"]; %Exhaustive feature batch 1:2 with spatial features
        case '20210104_batch_3'
            filename_slide ='G:\Malay_Analysis_Prostate\_docs\Slide_ID_with_date_batch_3.csv'; %Permanent link batch 3
            input_path_list = ["G:\Malay_Analysis_Prostate\grading_wise_analysis\20210104_batch_3\"]; %Exhaustive feature batch 3 with spatial features
    end
    DateStrings = {'2020-01-01'};
    current_time = datetime(DateStrings,'InputFormat','yyyy-MM-dd');

    for path_index = 1:length(input_path_list)
        tStart_iter = tic;
        input_folder = input_path_list(path_index);
        fprintf('Qupath spatial feature %s\n',input_folder);

        %
        %         filename_PD1 = strcat(input_folder,'PD1_phenotype_table_enhanced_20200820.csv');
        %         filename_PDL1 = strcat(input_folder,'PDL1_phenotype_table_enhanced_20200820.csv');
        %         filename_Tact = strcat(input_folder,'Tact_phenotype_table_enhanced_20200820.csv');


        filename_PD1 = strcat(input_folder,'PD1_phenotype_table_enhanced_20201201.csv');
        filename_PDL1 = strcat(input_folder,'PDL1_phenotype_table_enhanced_20201201.csv');
        filename_Tact = strcat(input_folder,'Tact_phenotype_table_enhanced_20201201.csv');


        phenotype_table_PD1 = readtable(filename_PD1,'PreserveVariableNames',true);
        phenotype_table_PDL1 = readtable(filename_PDL1,'PreserveVariableNames',true);
        phenotype_table_Tact = readtable(filename_Tact,'PreserveVariableNames',true);
        phenotype_table_slide = readtable(filename_slide,'PreserveVariableNames',true);

        phenotype_table_PD1.Slide_ID= extractBefore(phenotype_table_PD1.biopsy_resection_number,'_S');
        phenotype_table_PDL1.Slide_ID= extractBefore(phenotype_table_PDL1.biopsy_resection_number,'_S');
        phenotype_table_Tact.Slide_ID= extractBefore(phenotype_table_Tact.biopsy_resection_number,'_S');



        phenotype_table_PDL1=movevars(phenotype_table_PDL1,'Slide_ID','After','biopsy_resection_number');
        phenotype_table_PD1=movevars(phenotype_table_PD1,'Slide_ID','After','biopsy_resection_number');
        phenotype_table_Tact=movevars(phenotype_table_Tact,'Slide_ID','After','biopsy_resection_number');



        phenotype_table_all = outerjoin(phenotype_table_PDL1,phenotype_table_PD1, 'Keys',{'Slide_ID'},'MergeKeys',true);
        phenotype_table_all = outerjoin(phenotype_table_all,phenotype_table_Tact, 'Keys',{'Slide_ID'},'MergeKeys',true);
        phenotype_table_all = outerjoin(phenotype_table_all,phenotype_table_slide, 'Keys',{'Slide_ID'},'MergeKeys',true);

        %     phenotype_table_all = rmmissing(phenotype_table_all);


        phenotype_table_all.block_age_month =   split(between(phenotype_table_all.date_of_diagnosis,current_time,'month'),{'month'});
        phenotype_table_all.block_age_year =    split(between(phenotype_table_all.date_of_diagnosis,current_time,'year'),{'year'});
        phenotype_table_all.patient_age_year =  split(between(phenotype_table_all.dob,phenotype_table_all.date_of_diagnosis,'year'),{'year'});


        phenotype_table_all =sortrows(phenotype_table_all,'Grading','ascend');

        phenotype_table_all=movevars(phenotype_table_all,{'Grading';'date_of_diagnosis';'dob';'batch';'block_age_month';'block_age_year';'patient_age_year'},'After','Slide_ID');

        filename_all = strcat(input_folder,'All_kits_phenotype_table.csv');
        writetable(phenotype_table_all, filename_all);

        name_list_all=phenotype_table_all.Properties.VariableNames;
        index_list = 1:length(name_list_all);

        %     All parsing done
        close all;

        %     %Correlation analysis
        %     fprintf('Correlation analysis...\n');
        %
        %     filename_scatter_plot  = strcat(input_folder,'correlation_plots/');
        %     if(~isfolder(filename_scatter_plot))
        %         mkdir(filename_scatter_plot);
        %     end
        %
        %     analyse_correlation_on_all_phenotypes(filename_scatter_plot,phenotype_table_all);
        %
        %     %Scatter Heatmap using date informations
        %     parse_csv_and_analyse_tissue_block_age(filename_scatter_plot,phenotype_table_all)
        %

        %     Grading Signatures
        fprintf('Grading Signatures...\n');
        %     class_name_list = sort(unique( [phenotype_table.Grading])); %all gradings
        %     class_name_list = sort(["7(3+4)";"7(4+3)";"8(4+4)";"9(4+5)";"6(3+3)";"8(3+5)";"9(5+4)"]);
        class_name_list = sort(["7(3+4)";"7(4+3)";"8(4+4)";"9(4+5)";"6(3+3)";]);
        %
        %     %Spatial features
        %     %         Mean of Min
        %     %         All
        column_index_list_curves=  index_list(contains(name_list_all,'mean_of_min')); %All in kit order    spatial distance Mean of Nearest Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves))];
        parse_csv_and_plot_curve_for_classes(input_folder,phenotype_table_all,column_index_list_curves,'All_kits_spatial_mean_of_min',class_name_list,'_All_kits_spatial_mean_of_min','Spatial All Kits',color_flag);
        %PDL1
        column_index_list_curves_PDL1=  index_list(and(contains(name_list_all,'PDL1'),contains(name_list_all,'mean_of_min'))); %PDL1 in kit order    spatial distance Mean of Nearest Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves_PDL1))];
        parse_csv_and_plot_curve_for_classes(input_folder,phenotype_table_all,column_index_list_curves_PDL1,'All_kits_spatial_mean_of_min',class_name_list,'_PDL1_spatial_mean_of_min','Spatial PD-L1',color_flag);
        %PD1
        column_index_list_curves_PD1=  index_list(and(contains(name_list_all,'PD1'),contains(name_list_all,'mean_of_min'))); %PD1 in kit order    spatial distance Mean of Nearest Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves_PD1))];
        parse_csv_and_plot_curve_for_classes(input_folder,phenotype_table_all,column_index_list_curves_PD1,'All_kits_spatial_mean_of_min',class_name_list,'_PD1_spatial_mean_of_min','Spatial PD-1',color_flag);
        %Tact
        column_index_list_curves_Tact=  index_list(and(contains(name_list_all,'Tact'),contains(name_list_all,'mean_of_min'))); %Tact in kit order    spatial distance Mean of Nearest Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves_Tact))];
        parse_csv_and_plot_curve_for_classes(input_folder,phenotype_table_all,column_index_list_curves_Tact,'All_kits_spatial_mean_of_min',class_name_list,'_Tact_spatial_mean_of_min','Spatial T-act',color_flag);

        %Median of Min
        %All
        column_index_list_curves=  index_list(contains(name_list_all,'median_of_min')); %All in kit order    spatial distance Median of Nearest Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves))];
        parse_csv_and_plot_curve_for_classes(input_folder,phenotype_table_all,column_index_list_curves,'All_kits_spatial_median_of_min',class_name_list,'_All_kits_spatial_median_of_min','Spatial All Kits',color_flag);
        %PDL1
        column_index_list_curves_PDL1=  index_list(and(contains(name_list_all,'PDL1'),contains(name_list_all,'median_of_min'))); %PDL1 in kit order    spatial distance Median of Nearest Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves_PDL1))];
        parse_csv_and_plot_curve_for_classes(input_folder,phenotype_table_all,column_index_list_curves_PDL1,'All_kits_spatial_median_of_min',class_name_list,'_PDL1_spatial_median_of_min','Spatial PD-L1',color_flag);
        %PD1
        column_index_list_curves_PD1=  index_list(and(contains(name_list_all,'PD1'),contains(name_list_all,'median_of_min'))); %PD1 in kit order    spatial distance Median of Nearest Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves_PD1))];
        parse_csv_and_plot_curve_for_classes(input_folder,phenotype_table_all,column_index_list_curves_PD1,'All_kits_spatial_median_of_min',class_name_list,'_PD1_spatial_median_of_min','Spatial PD-1',color_flag);
        %Tact
        column_index_list_curves_Tact=  index_list(and(contains(name_list_all,'Tact'),contains(name_list_all,'median_of_min'))); %Tact in kit order    spatial distance Median of Nearest Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves_Tact))];
        parse_csv_and_plot_curve_for_classes(input_folder,phenotype_table_all,column_index_list_curves_Tact,'All_kits_spatial_median_of_min',class_name_list,'_Tact_spatial_median_of_min','Spatial T-act',color_flag);


        %Mode of Min
        %All
        column_index_list_curves=  index_list(contains(name_list_all,'mode_of_min')); %All in kit order    spatial distance Mode of Nearest Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves))];
        parse_csv_and_plot_curve_for_classes(input_folder,phenotype_table_all,column_index_list_curves,'All_kits_spatial_mode_of_min',class_name_list,'_All_kits_spatial_mode_of_min','Spatial All Kits',color_flag);
        %PDL1
        column_index_list_curves_PDL1=  index_list(and(contains(name_list_all,'PDL1'),contains(name_list_all,'mode_of_min'))); %PDL1 in kit order    spatial distance Mode of Nearest Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves_PDL1))];
        parse_csv_and_plot_curve_for_classes(input_folder,phenotype_table_all,column_index_list_curves_PDL1,'All_kits_spatial_mode_of_min',class_name_list,'_PDL1_spatial_mode_of_min','Spatial PD-L1',color_flag);
        %PD1
        column_index_list_curves_PD1=  index_list(and(contains(name_list_all,'PD1'),contains(name_list_all,'mode_of_min'))); %PD1 in kit order    spatial distance Mode of Nearest Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves_PD1))];
        parse_csv_and_plot_curve_for_classes(input_folder,phenotype_table_all,column_index_list_curves_PD1,'All_kits_spatial_mode_of_min',class_name_list,'_PD1_spatial_mode_of_min','Spatial PD-1',color_flag);
        %Tact
        column_index_list_curves_Tact=  index_list(and(contains(name_list_all,'Tact'),contains(name_list_all,'mode_of_min'))); %Tact in kit order    spatial distance Mode of Nearest Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves_Tact))];
        parse_csv_and_plot_curve_for_classes(input_folder,phenotype_table_all,column_index_list_curves_Tact,'All_kits_spatial_mode_of_min',class_name_list,'_Tact_spatial_mode_of_min','Spatial T-act',color_flag);



        %%Mean of Mean
        %All
        column_index_list_curves=  index_list(contains(name_list_all,'mean_of_mean')); %All in kit order    spatial distance Mean of Average Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves))];
        parse_csv_and_plot_curve_for_classes(input_folder,phenotype_table_all,column_index_list_curves,'All_kits_spatial_mean_of_mean',class_name_list,'_All_kits_spatial_mean_of_mean','Spatial All Kits',color_flag);
        %PDL1
        column_index_list_curves_PDL1=  index_list(and(contains(name_list_all,'PDL1'),contains(name_list_all,'mean_of_mean'))); %PDL1 in kit order    spatial distance Mean of Average Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves_PDL1))];
        parse_csv_and_plot_curve_for_classes(input_folder,phenotype_table_all,column_index_list_curves_PDL1,'All_kits_spatial_mean_of_mean',class_name_list,'_PDL1_spatial_mean_of_mean','Spatial PD-L1',color_flag);
        %PD1
        column_index_list_curves_PD1=  index_list(and(contains(name_list_all,'PD1'),contains(name_list_all,'mean_of_mean'))); %PD1 in kit order    spatial distance Mean of Average Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves_PD1))];
        parse_csv_and_plot_curve_for_classes(input_folder,phenotype_table_all,column_index_list_curves_PD1,'All_kits_spatial_mean_of_mean',class_name_list,'_PD1_spatial_mean_of_mean','Spatial PD-1',color_flag);
        %Tact
        column_index_list_curves_Tact=  index_list(and(contains(name_list_all,'Tact'),contains(name_list_all,'mean_of_mean'))); %Tact in kit order    spatial distance Mean of Average Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves_Tact))];
        parse_csv_and_plot_curve_for_classes(input_folder,phenotype_table_all,column_index_list_curves_Tact,'All_kits_spatial_mean_of_mean',class_name_list,'_Tact_spatial_mean_of_mean','Spatial T-act',color_flag);



        %%Median of Mean
        %All
        column_index_list_curves=  index_list(contains(name_list_all,'median_of_mean')); %All in kit order    spatial distance Median of Average Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves))];
        parse_csv_and_plot_curve_for_classes(input_folder,phenotype_table_all,column_index_list_curves,'All_kits_spatial_median_of_mean',class_name_list,'_All_kits_spatial_median_of_mean','Spatial All Kits',color_flag);
        %PDL1
        column_index_list_curves_PDL1=  index_list(and(contains(name_list_all,'PDL1'),contains(name_list_all,'median_of_mean'))); %PDL1 in kit order    spatial distance Median of Average Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves_PDL1))];
        parse_csv_and_plot_curve_for_classes(input_folder,phenotype_table_all,column_index_list_curves_PDL1,'All_kits_spatial_median_of_mean',class_name_list,'_PDL1_spatial_median_of_mean','Spatial PD-L1',color_flag);
        %PD1
        column_index_list_curves_PD1=  index_list(and(contains(name_list_all,'PD1'),contains(name_list_all,'median_of_mean'))); %PD1 in kit order    spatial distance Median of Average Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves_PD1))];
        parse_csv_and_plot_curve_for_classes(input_folder,phenotype_table_all,column_index_list_curves_PD1,'All_kits_spatial_median_of_mean',class_name_list,'_PD1_spatial_median_of_mean','Spatial PD-1',color_flag);
        %Tact
        column_index_list_curves_Tact=  index_list(and(contains(name_list_all,'Tact'),contains(name_list_all,'median_of_mean'))); %Tact in kit order    spatial distance Median of Average Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves_Tact))];
        parse_csv_and_plot_curve_for_classes(input_folder,phenotype_table_all,column_index_list_curves_Tact,'All_kits_spatial_median_of_mean',class_name_list,'_Tact_spatial_median_of_mean','Spatial T-act',color_flag);


        %%Mode of Mean
        %All
        column_index_list_curves=  index_list(contains(name_list_all,'mode_of_mean')); %All in kit order    spatial distance Mode of Average Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves))];
        parse_csv_and_plot_curve_for_classes(input_folder,phenotype_table_all,column_index_list_curves,'All_kits_spatial_mode_of_mean',class_name_list,'_All_kits_spatial_mode_of_mean','Spatial All Kits',color_flag);
        %PDL1
        column_index_list_curves_PDL1=  index_list(and(contains(name_list_all,'PDL1'),contains(name_list_all,'mode_of_mean'))); %PDL1 in kit order    spatial distance Mode of Average Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves_PDL1))];
        parse_csv_and_plot_curve_for_classes(input_folder,phenotype_table_all,column_index_list_curves_PDL1,'All_kits_spatial_mode_of_mean',class_name_list,'_PDL1_spatial_mode_of_mean','Spatial PD-L1',color_flag);
        %PD1
        column_index_list_curves_PD1=  index_list(and(contains(name_list_all,'PD1'),contains(name_list_all,'mode_of_mean'))); %PD1 in kit order    spatial distance Mode of Average Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves_PD1))];
        parse_csv_and_plot_curve_for_classes(input_folder,phenotype_table_all,column_index_list_curves_PD1,'All_kits_spatial_mode_of_mean',class_name_list,'_PD1_spatial_mode_of_mean','Spatial PD-1',color_flag);
        %Tact
        column_index_list_curves_Tact=  index_list(and(contains(name_list_all,'Tact'),contains(name_list_all,'mode_of_mean'))); %Tact in kit order    spatial distance Mode of Average Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves_Tact))];
        parse_csv_and_plot_curve_for_classes(input_folder,phenotype_table_all,column_index_list_curves_Tact,'All_kits_spatial_mode_of_mean',class_name_list,'_Tact_spatial_mode_of_mean','Spatial T-act',color_flag);



        %%Mean of Median
        %All
        column_index_list_curves=  index_list(contains(name_list_all,'mean_of_median')); %All in kit order    spatial distance Mean of Median Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves))];
        parse_csv_and_plot_curve_for_classes(input_folder,phenotype_table_all,column_index_list_curves,'All_kits_spatial_mean_of_median',class_name_list,'_All_kits_spatial_mean_of_median','Spatial All Kits',color_flag);
        %PDL1
        column_index_list_curves_PDL1=  index_list(and(contains(name_list_all,'PDL1'),contains(name_list_all,'mean_of_median'))); %PDL1 in kit order    spatial distance Mean of Median Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves_PDL1))];
        parse_csv_and_plot_curve_for_classes(input_folder,phenotype_table_all,column_index_list_curves_PDL1,'All_kits_spatial_mean_of_median',class_name_list,'_PDL1_spatial_mean_of_median','Spatial PD-L1',color_flag);
        %PD1
        column_index_list_curves_PD1=  index_list(and(contains(name_list_all,'PD1'),contains(name_list_all,'mean_of_median'))); %PD1 in kit order    spatial distance Mean of Median Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves_PD1))];
        parse_csv_and_plot_curve_for_classes(input_folder,phenotype_table_all,column_index_list_curves_PD1,'All_kits_spatial_mean_of_median',class_name_list,'_PD1_spatial_mean_of_median','Spatial PD-1',color_flag);
        %Tact
        column_index_list_curves_Tact=  index_list(and(contains(name_list_all,'Tact'),contains(name_list_all,'mean_of_median'))); %Tact in kit order    spatial distance Mean of Median Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves_Tact))];
        parse_csv_and_plot_curve_for_classes(input_folder,phenotype_table_all,column_index_list_curves_Tact,'All_kits_spatial_mean_of_median',class_name_list,'_Tact_spatial_mean_of_median','Spatial T-act',color_flag);



        %%Median of Median
        %All
        column_index_list_curves=  index_list(contains(name_list_all,'median_of_median')); %All in kit order    spatial distance Median of Median Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves))];
        parse_csv_and_plot_curve_for_classes(input_folder,phenotype_table_all,column_index_list_curves,'All_kits_spatial_median_of_median',class_name_list,'_All_kits_spatial_median_of_median','Spatial All Kits',color_flag);
        %PDL1
        column_index_list_curves_PDL1=  index_list(and(contains(name_list_all,'PDL1'),contains(name_list_all,'median_of_median'))); %PDL1 in kit order    spatial distance Median of Median Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves_PDL1))];
        parse_csv_and_plot_curve_for_classes(input_folder,phenotype_table_all,column_index_list_curves_PDL1,'All_kits_spatial_median_of_median',class_name_list,'_PDL1_spatial_median_of_median','Spatial PD-L1',color_flag);
        %PD1
        column_index_list_curves_PD1=  index_list(and(contains(name_list_all,'PD1'),contains(name_list_all,'median_of_median'))); %PD1 in kit order    spatial distance Median of Median Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves_PD1))];
        parse_csv_and_plot_curve_for_classes(input_folder,phenotype_table_all,column_index_list_curves_PD1,'All_kits_spatial_median_of_median',class_name_list,'_PD1_spatial_median_of_median','Spatial PD-1',color_flag);
        %Tact
        column_index_list_curves_Tact=  index_list(and(contains(name_list_all,'Tact'),contains(name_list_all,'median_of_median'))); %Tact in kit order    spatial distance Median of Median Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves_Tact))];
        parse_csv_and_plot_curve_for_classes(input_folder,phenotype_table_all,column_index_list_curves_Tact,'All_kits_spatial_median_of_median',class_name_list,'_Tact_spatial_median_of_median','Spatial T-act',color_flag);


        %%Mode of Median
        %All
        column_index_list_curves=  index_list(contains(name_list_all,'mode_of_median')); %All in kit order    spatial distance Mode of Median Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves))];
        parse_csv_and_plot_curve_for_classes(input_folder,phenotype_table_all,column_index_list_curves,'All_kits_spatial_mode_of_median',class_name_list,'_All_kits_spatial_mode_of_median','Spatial All Kits',color_flag);
        %PDL1
        column_index_list_curves_PDL1=  index_list(and(contains(name_list_all,'PDL1'),contains(name_list_all,'mode_of_median'))); %PDL1 in kit order    spatial distance Mode of Median Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves_PDL1))];
        parse_csv_and_plot_curve_for_classes(input_folder,phenotype_table_all,column_index_list_curves_PDL1,'All_kits_spatial_mode_of_median',class_name_list,'_PDL1_spatial_mode_of_median','Spatial PD-L1',color_flag);
        %PD1
        column_index_list_curves_PD1=  index_list(and(contains(name_list_all,'PD1'),contains(name_list_all,'mode_of_median'))); %PD1 in kit order    spatial distance Mode of Median Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves_PD1))];
        parse_csv_and_plot_curve_for_classes(input_folder,phenotype_table_all,column_index_list_curves_PD1,'All_kits_spatial_mode_of_median',class_name_list,'_PD1_spatial_mode_of_median','Spatial PD-1',color_flag);
        %Tact
        column_index_list_curves_Tact=  index_list(and(contains(name_list_all,'Tact'),contains(name_list_all,'mode_of_median'))); %Tact in kit order    spatial distance Mode of Median Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves_Tact))];
        parse_csv_and_plot_curve_for_classes(input_folder,phenotype_table_all,column_index_list_curves_Tact,'All_kits_spatial_mode_of_median',class_name_list,'_Tact_spatial_mode_of_median','Spatial T-act',color_flag);





        %%Mean of Mode
        %All
        column_index_list_curves=  index_list(contains(name_list_all,'mean_of_mode')); %All in kit order    spatial distance Mean of Mode Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves))];
        parse_csv_and_plot_curve_for_classes(input_folder,phenotype_table_all,column_index_list_curves,'All_kits_spatial_mean_of_mode',class_name_list,'_All_kits_spatial_mean_of_mode','Spatial All Kits',color_flag);
        %PDL1
        column_index_list_curves_PDL1=  index_list(and(contains(name_list_all,'PDL1'),contains(name_list_all,'mean_of_mode'))); %PDL1 in kit order    spatial distance Mean of Mode Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves_PDL1))];
        parse_csv_and_plot_curve_for_classes(input_folder,phenotype_table_all,column_index_list_curves_PDL1,'All_kits_spatial_mean_of_mode',class_name_list,'_PDL1_spatial_mean_of_mode','Spatial PD-L1',color_flag);
        %PD1
        column_index_list_curves_PD1=  index_list(and(contains(name_list_all,'PD1'),contains(name_list_all,'mean_of_mode'))); %PD1 in kit order    spatial distance Mean of Mode Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves_PD1))];
        parse_csv_and_plot_curve_for_classes(input_folder,phenotype_table_all,column_index_list_curves_PD1,'All_kits_spatial_mean_of_mode',class_name_list,'_PD1_spatial_mean_of_mode','Spatial PD-1',color_flag);
        %Tact
        column_index_list_curves_Tact=  index_list(and(contains(name_list_all,'Tact'),contains(name_list_all,'mean_of_mode'))); %Tact in kit order    spatial distance Mean of Mode Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves_Tact))];
        parse_csv_and_plot_curve_for_classes(input_folder,phenotype_table_all,column_index_list_curves_Tact,'All_kits_spatial_mean_of_mode',class_name_list,'_Tact_spatial_mean_of_mode','Spatial T-act',color_flag);





        %%Median of Mode
        %All
        column_index_list_curves=  index_list(contains(name_list_all,'median_of_mode')); %All in kit order    spatial distance Median of Mode Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves))];
        parse_csv_and_plot_curve_for_classes(input_folder,phenotype_table_all,column_index_list_curves,'All_kits_spatial_median_of_mode',class_name_list,'_All_kits_spatial_median_of_mode','Spatial All Kits',color_flag);
        %PDL1
        column_index_list_curves_PDL1=  index_list(and(contains(name_list_all,'PDL1'),contains(name_list_all,'median_of_mode'))); %PDL1 in kit order    spatial distance Median of Mode Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves_PDL1))];
        parse_csv_and_plot_curve_for_classes(input_folder,phenotype_table_all,column_index_list_curves_PDL1,'All_kits_spatial_median_of_mode',class_name_list,'_PDL1_spatial_median_of_mode','Spatial PD-L1',color_flag);
        %PD1
        column_index_list_curves_PD1=  index_list(and(contains(name_list_all,'PD1'),contains(name_list_all,'median_of_mode'))); %PD1 in kit order    spatial distance Median of Mode Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves_PD1))];
        parse_csv_and_plot_curve_for_classes(input_folder,phenotype_table_all,column_index_list_curves_PD1,'All_kits_spatial_median_of_mode',class_name_list,'_PD1_spatial_median_of_mode','Spatial PD-1',color_flag);
        %Tact
        column_index_list_curves_Tact=  index_list(and(contains(name_list_all,'Tact'),contains(name_list_all,'median_of_mode'))); %Tact in kit order    spatial distance Median of Mode Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves_Tact))];
        parse_csv_and_plot_curve_for_classes(input_folder,phenotype_table_all,column_index_list_curves_Tact,'All_kits_spatial_median_of_mode',class_name_list,'_Tact_spatial_median_of_mode','Spatial T-act',color_flag);





        %%Mode of Mode
        %All
        column_index_list_curves=  index_list(contains(name_list_all,'mode_of_mode')); %All in kit order    spatial distance Mode of Mode Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves))];
        parse_csv_and_plot_curve_for_classes(input_folder,phenotype_table_all,column_index_list_curves,'All_kits_spatial_mode_of_mode',class_name_list,'_All_kits_spatial_mode_of_mode','Spatial All Kits',color_flag);
        %PDL1
        column_index_list_curves_PDL1=  index_list(and(contains(name_list_all,'PDL1'),contains(name_list_all,'mode_of_mode'))); %PDL1 in kit order    spatial distance Mode of Mode Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves_PDL1))];
        parse_csv_and_plot_curve_for_classes(input_folder,phenotype_table_all,column_index_list_curves_PDL1,'All_kits_spatial_mode_of_mode',class_name_list,'_PDL1_spatial_mode_of_mode','Spatial PD-L1',color_flag);
        %PD1
        column_index_list_curves_PD1=  index_list(and(contains(name_list_all,'PD1'),contains(name_list_all,'mode_of_mode'))); %PD1 in kit order    spatial distance Mode of Mode Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves_PD1))];
        parse_csv_and_plot_curve_for_classes(input_folder,phenotype_table_all,column_index_list_curves_PD1,'All_kits_spatial_mode_of_mode',class_name_list,'_PD1_spatial_mode_of_mode','Spatial PD-1',color_flag);
        %Tact
        column_index_list_curves_Tact=  index_list(and(contains(name_list_all,'Tact'),contains(name_list_all,'mode_of_mode'))); %Tact in kit order    spatial distance Mode of Mode Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves_Tact))];
        parse_csv_and_plot_curve_for_classes(input_folder,phenotype_table_all,column_index_list_curves_Tact,'All_kits_spatial_mode_of_mode',class_name_list,'_Tact_spatial_mode_of_mode','Spatial T-act',color_flag);


        %%Mean of Count
        %All
        column_index_list_curves=  index_list(contains(name_list_all,'mean_of_neighbour_count')); %All in kit order    spatial distance Mean of Neighbour count
        color_flag= [ones(1,length(column_index_list_curves))];
        parse_csv_and_plot_curve_for_classes(input_folder,phenotype_table_all,column_index_list_curves,'All_kits_spatial_mean_of_neighbour_count',class_name_list,'_All_kits_spatial_mean_of_neighbour_count','Spatial All Kits',color_flag);
        %PDL1
        column_index_list_curves_PDL1=  index_list(and(contains(name_list_all,'PDL1'),contains(name_list_all,'mean_of_neighbour_count'))); %PDL1 in kit order    spatial distance Mean of Neighbour count
        color_flag= [ones(1,length(column_index_list_curves_PDL1))];
        parse_csv_and_plot_curve_for_classes(input_folder,phenotype_table_all,column_index_list_curves_PDL1,'All_kits_spatial_mean_of_neighbour_count',class_name_list,'_PDL1_spatial_mean_of_neighbour_count','Spatial PD-L1',color_flag);
        %PD1
        column_index_list_curves_PD1=  index_list(and(contains(name_list_all,'PD1'),contains(name_list_all,'mean_of_neighbour_count'))); %PD1 in kit order    spatial distance Mean of Neighbour count
        color_flag= [ones(1,length(column_index_list_curves_PD1))];
        parse_csv_and_plot_curve_for_classes(input_folder,phenotype_table_all,column_index_list_curves_PD1,'All_kits_spatial_mean_of_neighbour_count',class_name_list,'_PD1_spatial_mean_of_neighbour_count','Spatial PD-1',color_flag);
        %Tact
        column_index_list_curves_Tact=  index_list(and(contains(name_list_all,'Tact'),contains(name_list_all,'mean_of_neighbour_count'))); %Tact in kit order    spatial distance Mean of Neighbour count
        color_flag= [ones(1,length(column_index_list_curves_Tact))];
        parse_csv_and_plot_curve_for_classes(input_folder,phenotype_table_all,column_index_list_curves_Tact,'All_kits_spatial_mean_of_neighbour_count',class_name_list,'_Tact_spatial_mean_of_neighbour_count','Spatial T-act',color_flag);


        %%Median of Count
        %All
        column_index_list_curves=  index_list(contains(name_list_all,'median_of_neighbour_count')); %All in kit order    spatial distance Median of Neighbour count
        color_flag= [ones(1,length(column_index_list_curves))];
        parse_csv_and_plot_curve_for_classes(input_folder,phenotype_table_all,column_index_list_curves,'All_kits_spatial_median_of_neighbour_count',class_name_list,'_All_kits_spatial_median_of_neighbour_count','Spatial All Kits',color_flag);
        %PDL1
        column_index_list_curves_PDL1=  index_list(and(contains(name_list_all,'PDL1'),contains(name_list_all,'median_of_neighbour_count'))); %PDL1 in kit order    spatial distance Median of Neighbour count
        color_flag= [ones(1,length(column_index_list_curves_PDL1))];
        parse_csv_and_plot_curve_for_classes(input_folder,phenotype_table_all,column_index_list_curves_PDL1,'All_kits_spatial_median_of_neighbour_count',class_name_list,'_PDL1_spatial_median_of_neighbour_count','Spatial PD-L1',color_flag);
        %PD1
        column_index_list_curves_PD1=  index_list(and(contains(name_list_all,'PD1'),contains(name_list_all,'median_of_neighbour_count'))); %PD1 in kit order    spatial distance Median of Neighbour count
        color_flag= [ones(1,length(column_index_list_curves_PD1))];
        parse_csv_and_plot_curve_for_classes(input_folder,phenotype_table_all,column_index_list_curves_PD1,'All_kits_spatial_median_of_neighbour_count',class_name_list,'_PD1_spatial_median_of_neighbour_count','Spatial PD-1',color_flag);
        %Tact
        column_index_list_curves_Tact=  index_list(and(contains(name_list_all,'Tact'),contains(name_list_all,'median_of_neighbour_count'))); %Tact in kit order    spatial distance Median of Neighbour count
        color_flag= [ones(1,length(column_index_list_curves_Tact))];
        parse_csv_and_plot_curve_for_classes(input_folder,phenotype_table_all,column_index_list_curves_Tact,'All_kits_spatial_median_of_neighbour_count',class_name_list,'_Tact_spatial_median_of_neighbour_count','Spatial T-act',color_flag);



        %%Mode of Count
        %All
        column_index_list_curves=  index_list(contains(name_list_all,'mode_of_neighbour_count')); %All in kit order    spatial distance Mode of Neighbour count
        color_flag= [ones(1,length(column_index_list_curves))];
        parse_csv_and_plot_curve_for_classes(input_folder,phenotype_table_all,column_index_list_curves,'All_kits_spatial_mode_of_neighbour_count',class_name_list,'_All_kits_spatial_mode_of_neighbour_count','Spatial All Kits',color_flag);
        %PDL1
        column_index_list_curves_PDL1=  index_list(and(contains(name_list_all,'PDL1'),contains(name_list_all,'mode_of_neighbour_count'))); %PDL1 in kit order    spatial distance Mode of Neighbour count
        color_flag= [ones(1,length(column_index_list_curves_PDL1))];
        parse_csv_and_plot_curve_for_classes(input_folder,phenotype_table_all,column_index_list_curves_PDL1,'All_kits_spatial_mode_of_neighbour_count',class_name_list,'_PDL1_spatial_mode_of_neighbour_count','Spatial PD-L1',color_flag);
        %PD1
        column_index_list_curves_PD1=  index_list(and(contains(name_list_all,'PD1'),contains(name_list_all,'mode_of_neighbour_count'))); %PD1 in kit order    spatial distance Mode of Neighbour count
        color_flag= [ones(1,length(column_index_list_curves_PD1))];
        parse_csv_and_plot_curve_for_classes(input_folder,phenotype_table_all,column_index_list_curves_PD1,'All_kits_spatial_mode_of_neighbour_count',class_name_list,'_PD1_spatial_mode_of_neighbour_count','Spatial PD-1',color_flag);
        %Tact
        column_index_list_curves_Tact=  index_list(and(contains(name_list_all,'Tact'),contains(name_list_all,'mode_of_neighbour_count'))); %Tact in kit order    spatial distance Mode of Neighbour count
        color_flag= [ones(1,length(column_index_list_curves_Tact))];
        parse_csv_and_plot_curve_for_classes(input_folder,phenotype_table_all,column_index_list_curves_Tact,'All_kits_spatial_mode_of_neighbour_count',class_name_list,'_Tact_spatial_mode_of_neighbour_count','Spatial T-act',color_flag);




        %%Mean of density
        %All
        column_index_list_curves=  index_list(contains(name_list_all,'mean_of_neighbour_density_mm')); %All in kit order    spatial distance Mean of Neighbour density
        color_flag= [ones(1,length(column_index_list_curves))];
        parse_csv_and_plot_curve_for_classes(input_folder,phenotype_table_all,column_index_list_curves,'All_kits_spatial_mean_of_neighbour_density_mm',class_name_list,'_All_kits_spatial_mean_of_neighbour_density_mm','Spatial All Kits',color_flag);
        %PDL1
        column_index_list_curves_PDL1=  index_list(and(contains(name_list_all,'PDL1'),contains(name_list_all,'mean_of_neighbour_density_mm'))); %PDL1 in kit order    spatial distance Mean of Neighbour density
        color_flag= [ones(1,length(column_index_list_curves_PDL1))];
        parse_csv_and_plot_curve_for_classes(input_folder,phenotype_table_all,column_index_list_curves_PDL1,'All_kits_spatial_mean_of_neighbour_density_mm',class_name_list,'_PDL1_spatial_mean_of_neighbour_density_mm','Spatial PD-L1',color_flag);
        %PD1
        column_index_list_curves_PD1=  index_list(and(contains(name_list_all,'PD1'),contains(name_list_all,'mean_of_neighbour_density_mm'))); %PD1 in kit order    spatial distance Mean of Neighbour density
        color_flag= [ones(1,length(column_index_list_curves_PD1))];
        parse_csv_and_plot_curve_for_classes(input_folder,phenotype_table_all,column_index_list_curves_PD1,'All_kits_spatial_mean_of_neighbour_density_mm',class_name_list,'_PD1_spatial_mean_of_neighbour_density_mm','Spatial PD-1',color_flag);
        %Tact
        column_index_list_curves_Tact=  index_list(and(contains(name_list_all,'Tact'),contains(name_list_all,'mean_of_neighbour_density_mm'))); %Tact in kit order    spatial distance Mean of Neighbour density
        color_flag= [ones(1,length(column_index_list_curves_Tact))];
        parse_csv_and_plot_curve_for_classes(input_folder,phenotype_table_all,column_index_list_curves_Tact,'All_kits_spatial_mean_of_neighbour_density_mm',class_name_list,'_Tact_spatial_mean_of_neighbour_density_mm','Spatial T-act',color_flag);


        %%Median of density
        %All
        column_index_list_curves=  index_list(contains(name_list_all,'median_of_neighbour_density_mm')); %All in kit order    spatial distance Median of Neighbour density
        color_flag= [ones(1,length(column_index_list_curves))];
        parse_csv_and_plot_curve_for_classes(input_folder,phenotype_table_all,column_index_list_curves,'All_kits_spatial_median_of_neighbour_density_mm',class_name_list,'_All_kits_spatial_median_of_neighbour_density_mm','Spatial All Kits',color_flag);
        %PDL1
        column_index_list_curves_PDL1=  index_list(and(contains(name_list_all,'PDL1'),contains(name_list_all,'median_of_neighbour_density_mm'))); %PDL1 in kit order    spatial distance Median of Neighbour density
        color_flag= [ones(1,length(column_index_list_curves_PDL1))];
        parse_csv_and_plot_curve_for_classes(input_folder,phenotype_table_all,column_index_list_curves_PDL1,'All_kits_spatial_median_of_neighbour_density_mm',class_name_list,'_PDL1_spatial_median_of_neighbour_density_mm','Spatial PD-L1',color_flag);
        %PD1
        column_index_list_curves_PD1=  index_list(and(contains(name_list_all,'PD1'),contains(name_list_all,'median_of_neighbour_density_mm'))); %PD1 in kit order    spatial distance Median of Neighbour density
        color_flag= [ones(1,length(column_index_list_curves_PD1))];
        parse_csv_and_plot_curve_for_classes(input_folder,phenotype_table_all,column_index_list_curves_PD1,'All_kits_spatial_median_of_neighbour_density_mm',class_name_list,'_PD1_spatial_median_of_neighbour_density_mm','Spatial PD-1',color_flag);
        %Tact
        column_index_list_curves_Tact=  index_list(and(contains(name_list_all,'Tact'),contains(name_list_all,'median_of_neighbour_density_mm'))); %Tact in kit order    spatial distance Median of Neighbour density
        color_flag= [ones(1,length(column_index_list_curves_Tact))];
        parse_csv_and_plot_curve_for_classes(input_folder,phenotype_table_all,column_index_list_curves_Tact,'All_kits_spatial_median_of_neighbour_density_mm',class_name_list,'_Tact_spatial_median_of_neighbour_density_mm','Spatial T-act',color_flag);



        %%Mode of density
        %All
        column_index_list_curves=  index_list(contains(name_list_all,'mode_of_neighbour_density_mm')); %All in kit order    spatial distance Mode of Neighbour density
        color_flag= [ones(1,length(column_index_list_curves))];
        parse_csv_and_plot_curve_for_classes(input_folder,phenotype_table_all,column_index_list_curves,'All_kits_spatial_mode_of_neighbour_density_mm',class_name_list,'_All_kits_spatial_mode_of_neighbour_density_mm','Spatial All Kits',color_flag);
        %PDL1
        column_index_list_curves_PDL1=  index_list(and(contains(name_list_all,'PDL1'),contains(name_list_all,'mode_of_neighbour_density_mm'))); %PDL1 in kit order    spatial distance Mode of Neighbour density
        color_flag= [ones(1,length(column_index_list_curves_PDL1))];
        parse_csv_and_plot_curve_for_classes(input_folder,phenotype_table_all,column_index_list_curves_PDL1,'All_kits_spatial_mode_of_neighbour_density_mm',class_name_list,'_PDL1_spatial_mode_of_neighbour_density_mm','Spatial PD-L1',color_flag);
        %PD1
        column_index_list_curves_PD1=  index_list(and(contains(name_list_all,'PD1'),contains(name_list_all,'mode_of_neighbour_density_mm'))); %PD1 in kit order    spatial distance Mode of Neighbour density
        color_flag= [ones(1,length(column_index_list_curves_PD1))];
        parse_csv_and_plot_curve_for_classes(input_folder,phenotype_table_all,column_index_list_curves_PD1,'All_kits_spatial_mode_of_neighbour_density_mm',class_name_list,'_PD1_spatial_mode_of_neighbour_density_mm','Spatial PD-1',color_flag);
        %     Tact
        column_index_list_curves_Tact=  index_list(and(contains(name_list_all,'Tact'),contains(name_list_all,'mode_of_neighbour_density_mm'))); %Tact in kit order    spatial distance Mode of Neighbour density
        color_flag= [ones(1,length(column_index_list_curves_Tact))];
        parse_csv_and_plot_curve_for_classes(input_folder,phenotype_table_all,column_index_list_curves_Tact,'All_kits_spatial_mode_of_neighbour_density_mm',class_name_list,'_Tact_spatial_mode_of_neighbour_density_mm','Spatial T-act',color_flag);



        %Bar plots and t-tests
        fprintf('\n\nBar and box plots and t-tests...\n');
        %Bar and box plots
        fprintf('\n\nBar and box plots...\n');

        %     %Spatial
        column_index_list_all=  index_list(contains(name_list_all,'mean_of_min')); %All 3 kits spatial
        parse_csv_and_bar_plot_across_classes(input_folder,phenotype_table_all,column_index_list_all,'All_kits_spatial_mean_of_min');

        column_index_list_all=  index_list(and(contains(name_list_all,'PDL1'),contains(name_list_all,'mean_of_neighbour_density_mm'))); %PDL1 kits spatial
        parse_csv_and_bar_plot_across_classes(input_folder,phenotype_table_all,column_index_list_all,'All_kits_spatial_mean_of_neighbour_density_mm');


        column_index_list_all=  index_list(and(contains(name_list_all,'PDL1'),contains(name_list_all,'median_of_neighbour_density_mm'))); %PDL1 kits spatial
        parse_csv_and_bar_plot_across_classes(input_folder,phenotype_table_all,column_index_list_all,'All_kits_spatial_median_of_neighbour_density_mm');



        column_index_list_all=  index_list(contains(name_list_all,'mean_of_mean')); %All 3 kits spatial
        parse_csv_and_bar_plot_across_classes(input_folder,phenotype_table_all,column_index_list_all,'All_kits_spatial_mean_of_mean');
        %

        column_index_list_all=  index_list(contains(name_list_all,'median_of_min')); %All 3 kits spatial
        parse_csv_and_bar_plot_across_classes(input_folder,phenotype_table_all,column_index_list_all,'All_kits_spatial_median_of_min');

        column_index_list_all=  index_list(contains(name_list_all,'mode_of_min')); %All 3 kits spatial
        parse_csv_and_bar_plot_across_classes(input_folder,phenotype_table_all,column_index_list_all,'All_kits_spatial_mode_of_min');
        fprintf('\n\n T-tests...\n');


        %  Spatial




        column_index_list_all=  index_list(contains(name_list_all,'mean_of_min')); %All 3 kits spatial
        parse_csv_and_t_test(input_folder,phenotype_table_all,column_index_list_all,'All_kits_spatial_mean_of_min');


        column_index_list_all=  index_list(contains(name_list_all,'mean_of_neighbour_density_mm')); %All 3  kits spatial
        parse_csv_and_t_test(input_folder,phenotype_table_all,column_index_list_all,'All_kits_spatial_mean_of_neighbour_density_mm');

        column_index_list_all=  index_list(contains(name_list_all,'median_of_neighbour_density_mm')); %All 3 kits spatial
        parse_csv_and_t_test(input_folder,phenotype_table_all,column_index_list_all,'All_kits_spatial_median_of_neighbour_density_mm');

        column_index_list_all=  index_list(contains(name_list_all,'mode_of_neighbour_density_mm')); %All 3 kits spatial
        parse_csv_and_t_test(input_folder,phenotype_table_all,column_index_list_all,'All_kits_spatial_mode_of_neighbour_density_mm');


        column_index_list_all=  index_list(contains(name_list_all,'median_of_min')); %All 3 kits spatial
        parse_csv_and_t_test(input_folder,phenotype_table_all,column_index_list_all,'All_kits_spatial_median_of_min');


        column_index_list_all=  index_list(contains(name_list_all,'mode_of_min')); %All 3 kits spatial
        parse_csv_and_t_test(input_folder,phenotype_table_all,column_index_list_all,'All_kits_spatial_mode_of_min');

        column_index_list_all=  index_list(contains(name_list_all,'mean_of_mean')); %All 3 kits spatial
        parse_csv_and_t_test(input_folder,phenotype_table_all,column_index_list_all,'All_kits_spatial_mean_of_mean');




        tEnd = toc(tStart_iter);
        fprintf('One set of Qupath feature analysis done for all images %d hours %d minutes and %2.2f seconds for slides.\n', floor(tEnd/3600),floor(rem(tEnd,3600)/60), rem(tEnd,60));
        close all;

    end
    tEnd = toc(tStart);
    fprintf('All Qupath feature analysis done for all images %d hours %d minutes and %2.2f seconds for slides.\n', floor(tEnd/3600),floor(rem(tEnd,3600)/60), rem(tEnd,60));

end