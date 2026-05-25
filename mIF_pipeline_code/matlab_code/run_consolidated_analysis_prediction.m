%Function to do parse all the consolidated data for all detection methods
%INPUT
% histogram_data_path: path to CSV files
% output_path: consolidated data output path
% threshold_type: type of threshold to define folder names
%OUTPUT
% Data is saved to output_path folder

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020


function run_consolidated_analysis_prediction(input_path,threshold_type,batch_list,prediction_name)

    tStart = tic;
    
    switch lower(threshold_type)

        case 'rosin_non_zero'
            mat_suffix_date =  strcat('rosin_non_zero_',prediction_name,'_20201201_adaptive'); % Rosin non zero and tophat background removal.

        case 'mu_3sigma_moderate'
            mat_suffix_date = strcat('mu_3sigma_moderate_',prediction_name,'_20201201_adaptive'); % Mu +3 sigma  moderate and tophat background removal.

        case 'mu_3sigma_strong'
            mat_suffix_date =  strcat( 'mu_3sigma_strong_',prediction_name,'_20201201_adaptive'); % Mu +3 sigma  strong and tophat background removal.

        case 'manual_gmm'
            mat_suffix_date = strcat(prediction_name, '_20200820_adaptive'); % Original Mesaurements

        case 'manual_mean'
            mat_suffix_date = strcat(prediction_name, '_20220501_adaptive'); % Original Mesaurements

        case 'moments'
            mat_suffix_date = strcat(prediction_name, '_20201201_adaptive'); % Moments and tophat background removal.

        case 'mu_3sigma'
            mat_suffix_date = strcat('mu_3sigma_', prediction_name,'_20201201_adaptive'); % Mu +3 sigma and tophat background removal.

        case 'moments_tri_first_non_zero'
            mat_suffix_date = strcat('moments_tri_first_non_zero_',prediction_name, '_20201201_adaptive'); % Moments Trilevel First Non Zero and tophat background removal.

        otherwise
            fprintf('Please input one of the following detection methods. Exiting.\n');
            fprintf('rosin_non_zero\n');
            fprintf('mu_3sigma_moderate\n');
            fprintf('mu_3sigma_strong\n');
            fprintf('manual_gmm\n');
            fprintf('moments\n');
            fprintf('mu_3sigma\n');
            fprintf('moments_tri_first_non_zero\n');
            return;

    end

    path_batch_all = strcat(input_path,filesep,'All_kits_phenotype_table_',mat_suffix_date,'_parsed.csv');
    phenotype_table_all = readtable(path_batch_all,'PreserveVariableNames',true);

    %     All parsing done
    close all;
    %
    %Correlation analysis
    fprintf('Correlation analysis...\n');

    for batch_id  = batch_list % 0:0 %[0,1,2,3]
        switch batch_id
            case 0
                foldername_scatter_plot  = strcat(input_path,filesep,prediction_name,'_correlation_plots_all/');
                phenotype_table_all_use = phenotype_table_all;
                output_folder  = strcat(input_path,filesep,prediction_name,'_all_batch/');

                if(~isfolder(foldername_scatter_plot))
                    mkdir(foldername_scatter_plot);
                end
                if(~isfolder(output_folder))
                    mkdir(output_folder);
                end

                fprintf('Saving to:\n%s\n%s\n',foldername_scatter_plot,output_folder);



            case {1,2,3}
                foldername_scatter_plot  = strcat(input_path,filesep,prediction_name,'_correlation_plots_batch_',num2str(batch_id,'%d'),'/');
                rows_index = (phenotype_table_all.batch == batch_id);
                phenotype_table_all_use = phenotype_table_all(rows_index,:);

                output_folder  = strcat(input_path,filesep,prediction_name,'_batch_',num2str(batch_id,'%d'),'/');
                if(~isfolder(foldername_scatter_plot))
                    mkdir(foldername_scatter_plot);
                end
                if(~isfolder(output_folder))
                    mkdir(output_folder);
                end


                fprintf('Saving to:\n%s\n%s\n',foldername_scatter_plot,output_folder);

        end

        name_list_all=phenotype_table_all_use.Properties.VariableNames;
        index_list = 1:length(name_list_all);

        %%Scatter Heatmap using date informations
        parse_csv_and_analyse_tissue_block_age(foldername_scatter_plot,phenotype_table_all_use);


        %%Scatter Heatmap using recurrence
        parse_csv_and_analyse_tissue_recurrence(foldername_scatter_plot,phenotype_table_all_use);


        %%Scatter Heatmap using recurrence
        parse_csv_and_analyse_tissue_grading(foldername_scatter_plot,phenotype_table_all_use);

        %         %correlation for all
        analyse_correlation_on_all_phenotypes(foldername_scatter_plot,phenotype_table_all_use);



        %         %     Grading Signatures
        fprintf('Grading Signatures...\n');
        % %         class_name_list = sort(unique( [phenotype_table.Grading])); %all gradings
        class_name_list = sort(["7(3+4)";"7(4+3)";"8(4+4)";"9(4+5)";"6(3+3)";]);
        %         %         without Negative phenotype density phenotype metrics
        column_index_list_curves=  index_list(and(~contains(name_list_all,'pair'),and(~contains(name_list_all,'neighbour'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'density'))))); %all in kit order

        %         tt_1 = name_list_all(column_index_list_curves)';
        %         tt_2 = column_index_list_curves';
        %         tt = table(tt_1,tt_2);

        all_first_index = [97:100,104,106,1218:1223,1225,1228,2807:2814,2817];
        all_second_index = setdiff(column_index_list_curves,all_first_index);
        all_index_use = [all_first_index,all_second_index];
        color_flag= [ones(1,length(all_first_index)),zeros(1,length(all_second_index))];
        parse_csv_and_plot_curve_for_classes(output_folder,phenotype_table_all_use,all_index_use,'All_kits_density',class_name_list,'_positive_density_only','All',color_flag);

        all_column_index_list_curves_PDL1=  index_list(and(~contains(name_list_all,'pair'),and(~contains(name_list_all,'Negative'),and(contains(name_list_all,'PDL1_'),contains(name_list_all,'density')))));
        first_index_PDL1 = [97:100,104,106];  %PDL1 all in kit order
        second_index_PDL1 = setdiff(all_column_index_list_curves_PDL1,first_index_PDL1);
        index_use_PDL1 = [first_index_PDL1,second_index_PDL1];
        color_flag= [ones(1,length(first_index_PDL1)),zeros(1,length(second_index_PDL1))];
        parse_csv_and_plot_curve_for_classes(output_folder,phenotype_table_all_use,index_use_PDL1,'All_kits_density',class_name_list,'_positive_S2_PDL1_density_only','PD-L1',color_flag);

        all_column_index_list_curves_PD1=  index_list(and(~contains(name_list_all,'pair'),and(~contains(name_list_all,'Negative'),and(contains(name_list_all,'PD1_'),contains(name_list_all,'density')))));
        first_index_PD1 = [1218:1223,1225,1228]; %PD1 all in kit order
        second_index_PD1 = setdiff(all_column_index_list_curves_PD1,first_index_PD1);
        index_use_PD1 = [first_index_PD1,second_index_PD1];
        color_flag= [ones(1,length(first_index_PD1)),zeros(1,length(second_index_PD1))];
        parse_csv_and_plot_curve_for_classes(output_folder,phenotype_table_all_use,index_use_PD1,'All_kits_density',class_name_list,'_positive_S3_PD1_density_only','PD-1',color_flag);

        all_column_index_list_curves_Tact=  index_list(and(~contains(name_list_all,'pair'),and(~contains(name_list_all,'Negative'),and(contains(name_list_all,'Tact_'),contains(name_list_all,'density')))));
        first_index_Tact = [2807:2814,2817]; %Tact all in kit order
        second_index_Tact = setdiff(all_column_index_list_curves_Tact,first_index_Tact);
        index_use_Tact = [first_index_Tact,second_index_Tact];
        color_flag= [ones(1,length(first_index_Tact)),zeros(1,length(second_index_Tact))];
        parse_csv_and_plot_curve_for_classes(output_folder,phenotype_table_all_use,index_use_Tact,'All_kits_density',class_name_list,'_positive_S4_Tact_density_only','T-act',color_flag);


        %     %Spatial features
        %     %         Mean of Min
        %     %         All
        column_index_list_curves=  index_list(contains(name_list_all,'mean_of_min')); %All in kit order    spatial distance Mean of Nearest Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves))];
        parse_csv_and_plot_curve_for_classes(output_folder,phenotype_table_all_use,column_index_list_curves,'All_kits_spatial_mean_of_min',class_name_list,'_All_kits_spatial_mean_of_min','Spatial All Kits',color_flag);
        %PDL1
        column_index_list_curves_PDL1=  index_list(and(contains(name_list_all,'PDL1'),contains(name_list_all,'mean_of_min'))); %PDL1 in kit order    spatial distance Mean of Nearest Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves_PDL1))];
        parse_csv_and_plot_curve_for_classes(output_folder,phenotype_table_all_use,column_index_list_curves_PDL1,'All_kits_spatial_mean_of_min',class_name_list,'_PDL1_spatial_mean_of_min','Spatial PD-L1',color_flag);
        %PD1
        column_index_list_curves_PD1=  index_list(and(contains(name_list_all,'PD1'),contains(name_list_all,'mean_of_min'))); %PD1 in kit order    spatial distance Mean of Nearest Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves_PD1))];
        parse_csv_and_plot_curve_for_classes(output_folder,phenotype_table_all_use,column_index_list_curves_PD1,'All_kits_spatial_mean_of_min',class_name_list,'_PD1_spatial_mean_of_min','Spatial PD-1',color_flag);
        %Tact
        column_index_list_curves_Tact=  index_list(and(contains(name_list_all,'Tact'),contains(name_list_all,'mean_of_min'))); %Tact in kit order    spatial distance Mean of Nearest Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves_Tact))];
        parse_csv_and_plot_curve_for_classes(output_folder,phenotype_table_all_use,column_index_list_curves_Tact,'All_kits_spatial_mean_of_min',class_name_list,'_Tact_spatial_mean_of_min','Spatial T-act',color_flag);

        %Median of Min
        %All
        column_index_list_curves=  index_list(contains(name_list_all,'median_of_min')); %All in kit order    spatial distance Median of Nearest Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves))];
        parse_csv_and_plot_curve_for_classes(output_folder,phenotype_table_all_use,column_index_list_curves,'All_kits_spatial_median_of_min',class_name_list,'_All_kits_spatial_median_of_min','Spatial All Kits',color_flag);
        %PDL1
        column_index_list_curves_PDL1=  index_list(and(contains(name_list_all,'PDL1'),contains(name_list_all,'median_of_min'))); %PDL1 in kit order    spatial distance Median of Nearest Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves_PDL1))];
        parse_csv_and_plot_curve_for_classes(output_folder,phenotype_table_all_use,column_index_list_curves_PDL1,'All_kits_spatial_median_of_min',class_name_list,'_PDL1_spatial_median_of_min','Spatial PD-L1',color_flag);
        %PD1
        column_index_list_curves_PD1=  index_list(and(contains(name_list_all,'PD1'),contains(name_list_all,'median_of_min'))); %PD1 in kit order    spatial distance Median of Nearest Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves_PD1))];
        parse_csv_and_plot_curve_for_classes(output_folder,phenotype_table_all_use,column_index_list_curves_PD1,'All_kits_spatial_median_of_min',class_name_list,'_PD1_spatial_median_of_min','Spatial PD-1',color_flag);
        %Tact
        column_index_list_curves_Tact=  index_list(and(contains(name_list_all,'Tact'),contains(name_list_all,'median_of_min'))); %Tact in kit order    spatial distance Median of Nearest Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves_Tact))];
        parse_csv_and_plot_curve_for_classes(output_folder,phenotype_table_all_use,column_index_list_curves_Tact,'All_kits_spatial_median_of_min',class_name_list,'_Tact_spatial_median_of_min','Spatial T-act',color_flag);


        %Mode of Min
        %All
        column_index_list_curves=  index_list(contains(name_list_all,'mode_of_min')); %All in kit order    spatial distance Mode of Nearest Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves))];
        parse_csv_and_plot_curve_for_classes(output_folder,phenotype_table_all_use,column_index_list_curves,'All_kits_spatial_mode_of_min',class_name_list,'_All_kits_spatial_mode_of_min','Spatial All Kits',color_flag);
        %PDL1
        column_index_list_curves_PDL1=  index_list(and(contains(name_list_all,'PDL1'),contains(name_list_all,'mode_of_min'))); %PDL1 in kit order    spatial distance Mode of Nearest Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves_PDL1))];
        parse_csv_and_plot_curve_for_classes(output_folder,phenotype_table_all_use,column_index_list_curves_PDL1,'All_kits_spatial_mode_of_min',class_name_list,'_PDL1_spatial_mode_of_min','Spatial PD-L1',color_flag);
        %PD1
        column_index_list_curves_PD1=  index_list(and(contains(name_list_all,'PD1'),contains(name_list_all,'mode_of_min'))); %PD1 in kit order    spatial distance Mode of Nearest Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves_PD1))];
        parse_csv_and_plot_curve_for_classes(output_folder,phenotype_table_all_use,column_index_list_curves_PD1,'All_kits_spatial_mode_of_min',class_name_list,'_PD1_spatial_mode_of_min','Spatial PD-1',color_flag);
        %Tact
        column_index_list_curves_Tact=  index_list(and(contains(name_list_all,'Tact'),contains(name_list_all,'mode_of_min'))); %Tact in kit order    spatial distance Mode of Nearest Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves_Tact))];
        parse_csv_and_plot_curve_for_classes(output_folder,phenotype_table_all_use,column_index_list_curves_Tact,'All_kits_spatial_mode_of_min',class_name_list,'_Tact_spatial_mode_of_min','Spatial T-act',color_flag);



        %%Mean of Mean
        %All
        column_index_list_curves=  index_list(contains(name_list_all,'mean_of_mean')); %All in kit order    spatial distance Mean of Average Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves))];
        parse_csv_and_plot_curve_for_classes(output_folder,phenotype_table_all_use,column_index_list_curves,'All_kits_spatial_mean_of_mean',class_name_list,'_All_kits_spatial_mean_of_mean','Spatial All Kits',color_flag);
        %PDL1
        column_index_list_curves_PDL1=  index_list(and(contains(name_list_all,'PDL1'),contains(name_list_all,'mean_of_mean'))); %PDL1 in kit order    spatial distance Mean of Average Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves_PDL1))];
        parse_csv_and_plot_curve_for_classes(output_folder,phenotype_table_all_use,column_index_list_curves_PDL1,'All_kits_spatial_mean_of_mean',class_name_list,'_PDL1_spatial_mean_of_mean','Spatial PD-L1',color_flag);
        %PD1
        column_index_list_curves_PD1=  index_list(and(contains(name_list_all,'PD1'),contains(name_list_all,'mean_of_mean'))); %PD1 in kit order    spatial distance Mean of Average Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves_PD1))];
        parse_csv_and_plot_curve_for_classes(output_folder,phenotype_table_all_use,column_index_list_curves_PD1,'All_kits_spatial_mean_of_mean',class_name_list,'_PD1_spatial_mean_of_mean','Spatial PD-1',color_flag);
        %Tact
        column_index_list_curves_Tact=  index_list(and(contains(name_list_all,'Tact'),contains(name_list_all,'mean_of_mean'))); %Tact in kit order    spatial distance Mean of Average Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves_Tact))];
        parse_csv_and_plot_curve_for_classes(output_folder,phenotype_table_all_use,column_index_list_curves_Tact,'All_kits_spatial_mean_of_mean',class_name_list,'_Tact_spatial_mean_of_mean','Spatial T-act',color_flag);



        %%Median of Mean
        %All
        column_index_list_curves=  index_list(contains(name_list_all,'median_of_mean')); %All in kit order    spatial distance Median of Average Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves))];
        parse_csv_and_plot_curve_for_classes(output_folder,phenotype_table_all_use,column_index_list_curves,'All_kits_spatial_median_of_mean',class_name_list,'_All_kits_spatial_median_of_mean','Spatial All Kits',color_flag);
        %PDL1
        column_index_list_curves_PDL1=  index_list(and(contains(name_list_all,'PDL1'),contains(name_list_all,'median_of_mean'))); %PDL1 in kit order    spatial distance Median of Average Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves_PDL1))];
        parse_csv_and_plot_curve_for_classes(output_folder,phenotype_table_all_use,column_index_list_curves_PDL1,'All_kits_spatial_median_of_mean',class_name_list,'_PDL1_spatial_median_of_mean','Spatial PD-L1',color_flag);
        %PD1
        column_index_list_curves_PD1=  index_list(and(contains(name_list_all,'PD1'),contains(name_list_all,'median_of_mean'))); %PD1 in kit order    spatial distance Median of Average Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves_PD1))];
        parse_csv_and_plot_curve_for_classes(output_folder,phenotype_table_all_use,column_index_list_curves_PD1,'All_kits_spatial_median_of_mean',class_name_list,'_PD1_spatial_median_of_mean','Spatial PD-1',color_flag);
        %Tact
        column_index_list_curves_Tact=  index_list(and(contains(name_list_all,'Tact'),contains(name_list_all,'median_of_mean'))); %Tact in kit order    spatial distance Median of Average Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves_Tact))];
        parse_csv_and_plot_curve_for_classes(output_folder,phenotype_table_all_use,column_index_list_curves_Tact,'All_kits_spatial_median_of_mean',class_name_list,'_Tact_spatial_median_of_mean','Spatial T-act',color_flag);


        %%Mode of Mean
        %All
        column_index_list_curves=  index_list(contains(name_list_all,'mode_of_mean')); %All in kit order    spatial distance Mode of Average Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves))];
        parse_csv_and_plot_curve_for_classes(output_folder,phenotype_table_all_use,column_index_list_curves,'All_kits_spatial_mode_of_mean',class_name_list,'_All_kits_spatial_mode_of_mean','Spatial All Kits',color_flag);
        %PDL1
        column_index_list_curves_PDL1=  index_list(and(contains(name_list_all,'PDL1'),contains(name_list_all,'mode_of_mean'))); %PDL1 in kit order    spatial distance Mode of Average Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves_PDL1))];
        parse_csv_and_plot_curve_for_classes(output_folder,phenotype_table_all_use,column_index_list_curves_PDL1,'All_kits_spatial_mode_of_mean',class_name_list,'_PDL1_spatial_mode_of_mean','Spatial PD-L1',color_flag);
        %PD1
        column_index_list_curves_PD1=  index_list(and(contains(name_list_all,'PD1'),contains(name_list_all,'mode_of_mean'))); %PD1 in kit order    spatial distance Mode of Average Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves_PD1))];
        parse_csv_and_plot_curve_for_classes(output_folder,phenotype_table_all_use,column_index_list_curves_PD1,'All_kits_spatial_mode_of_mean',class_name_list,'_PD1_spatial_mode_of_mean','Spatial PD-1',color_flag);
        %Tact
        column_index_list_curves_Tact=  index_list(and(contains(name_list_all,'Tact'),contains(name_list_all,'mode_of_mean'))); %Tact in kit order    spatial distance Mode of Average Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves_Tact))];
        parse_csv_and_plot_curve_for_classes(output_folder,phenotype_table_all_use,column_index_list_curves_Tact,'All_kits_spatial_mode_of_mean',class_name_list,'_Tact_spatial_mode_of_mean','Spatial T-act',color_flag);



        %%Mean of Median
        %All
        column_index_list_curves=  index_list(contains(name_list_all,'mean_of_median')); %All in kit order    spatial distance Mean of Median Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves))];
        parse_csv_and_plot_curve_for_classes(output_folder,phenotype_table_all_use,column_index_list_curves,'All_kits_spatial_mean_of_median',class_name_list,'_All_kits_spatial_mean_of_median','Spatial All Kits',color_flag);
        %PDL1
        column_index_list_curves_PDL1=  index_list(and(contains(name_list_all,'PDL1'),contains(name_list_all,'mean_of_median'))); %PDL1 in kit order    spatial distance Mean of Median Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves_PDL1))];
        parse_csv_and_plot_curve_for_classes(output_folder,phenotype_table_all_use,column_index_list_curves_PDL1,'All_kits_spatial_mean_of_median',class_name_list,'_PDL1_spatial_mean_of_median','Spatial PD-L1',color_flag);
        %PD1
        column_index_list_curves_PD1=  index_list(and(contains(name_list_all,'PD1'),contains(name_list_all,'mean_of_median'))); %PD1 in kit order    spatial distance Mean of Median Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves_PD1))];
        parse_csv_and_plot_curve_for_classes(output_folder,phenotype_table_all_use,column_index_list_curves_PD1,'All_kits_spatial_mean_of_median',class_name_list,'_PD1_spatial_mean_of_median','Spatial PD-1',color_flag);
        %Tact
        column_index_list_curves_Tact=  index_list(and(contains(name_list_all,'Tact'),contains(name_list_all,'mean_of_median'))); %Tact in kit order    spatial distance Mean of Median Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves_Tact))];
        parse_csv_and_plot_curve_for_classes(output_folder,phenotype_table_all_use,column_index_list_curves_Tact,'All_kits_spatial_mean_of_median',class_name_list,'_Tact_spatial_mean_of_median','Spatial T-act',color_flag);



        %%Median of Median
        %All
        column_index_list_curves=  index_list(contains(name_list_all,'median_of_median')); %All in kit order    spatial distance Median of Median Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves))];
        parse_csv_and_plot_curve_for_classes(output_folder,phenotype_table_all_use,column_index_list_curves,'All_kits_spatial_median_of_median',class_name_list,'_All_kits_spatial_median_of_median','Spatial All Kits',color_flag);
        %PDL1
        column_index_list_curves_PDL1=  index_list(and(contains(name_list_all,'PDL1'),contains(name_list_all,'median_of_median'))); %PDL1 in kit order    spatial distance Median of Median Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves_PDL1))];
        parse_csv_and_plot_curve_for_classes(output_folder,phenotype_table_all_use,column_index_list_curves_PDL1,'All_kits_spatial_median_of_median',class_name_list,'_PDL1_spatial_median_of_median','Spatial PD-L1',color_flag);
        %PD1
        column_index_list_curves_PD1=  index_list(and(contains(name_list_all,'PD1'),contains(name_list_all,'median_of_median'))); %PD1 in kit order    spatial distance Median of Median Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves_PD1))];
        parse_csv_and_plot_curve_for_classes(output_folder,phenotype_table_all_use,column_index_list_curves_PD1,'All_kits_spatial_median_of_median',class_name_list,'_PD1_spatial_median_of_median','Spatial PD-1',color_flag);
        %Tact
        column_index_list_curves_Tact=  index_list(and(contains(name_list_all,'Tact'),contains(name_list_all,'median_of_median'))); %Tact in kit order    spatial distance Median of Median Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves_Tact))];
        parse_csv_and_plot_curve_for_classes(output_folder,phenotype_table_all_use,column_index_list_curves_Tact,'All_kits_spatial_median_of_median',class_name_list,'_Tact_spatial_median_of_median','Spatial T-act',color_flag);


        %%Mode of Median
        %All
        column_index_list_curves=  index_list(contains(name_list_all,'mode_of_median')); %All in kit order    spatial distance Mode of Median Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves))];
        parse_csv_and_plot_curve_for_classes(output_folder,phenotype_table_all_use,column_index_list_curves,'All_kits_spatial_mode_of_median',class_name_list,'_All_kits_spatial_mode_of_median','Spatial All Kits',color_flag);
        %PDL1
        column_index_list_curves_PDL1=  index_list(and(contains(name_list_all,'PDL1'),contains(name_list_all,'mode_of_median'))); %PDL1 in kit order    spatial distance Mode of Median Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves_PDL1))];
        parse_csv_and_plot_curve_for_classes(output_folder,phenotype_table_all_use,column_index_list_curves_PDL1,'All_kits_spatial_mode_of_median',class_name_list,'_PDL1_spatial_mode_of_median','Spatial PD-L1',color_flag);
        %PD1
        column_index_list_curves_PD1=  index_list(and(contains(name_list_all,'PD1'),contains(name_list_all,'mode_of_median'))); %PD1 in kit order    spatial distance Mode of Median Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves_PD1))];
        parse_csv_and_plot_curve_for_classes(output_folder,phenotype_table_all_use,column_index_list_curves_PD1,'All_kits_spatial_mode_of_median',class_name_list,'_PD1_spatial_mode_of_median','Spatial PD-1',color_flag);
        %Tact
        column_index_list_curves_Tact=  index_list(and(contains(name_list_all,'Tact'),contains(name_list_all,'mode_of_median'))); %Tact in kit order    spatial distance Mode of Median Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves_Tact))];
        parse_csv_and_plot_curve_for_classes(output_folder,phenotype_table_all_use,column_index_list_curves_Tact,'All_kits_spatial_mode_of_median',class_name_list,'_Tact_spatial_mode_of_median','Spatial T-act',color_flag);


        %%Mean of Mode
        %All
        column_index_list_curves=  index_list(contains(name_list_all,'mean_of_mode')); %All in kit order    spatial distance Mean of Mode Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves))];
        parse_csv_and_plot_curve_for_classes(output_folder,phenotype_table_all_use,column_index_list_curves,'All_kits_spatial_mean_of_mode',class_name_list,'_All_kits_spatial_mean_of_mode','Spatial All Kits',color_flag);
        %PDL1
        column_index_list_curves_PDL1=  index_list(and(contains(name_list_all,'PDL1'),contains(name_list_all,'mean_of_mode'))); %PDL1 in kit order    spatial distance Mean of Mode Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves_PDL1))];
        parse_csv_and_plot_curve_for_classes(output_folder,phenotype_table_all_use,column_index_list_curves_PDL1,'All_kits_spatial_mean_of_mode',class_name_list,'_PDL1_spatial_mean_of_mode','Spatial PD-L1',color_flag);
        %PD1
        column_index_list_curves_PD1=  index_list(and(contains(name_list_all,'PD1'),contains(name_list_all,'mean_of_mode'))); %PD1 in kit order    spatial distance Mean of Mode Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves_PD1))];
        parse_csv_and_plot_curve_for_classes(output_folder,phenotype_table_all_use,column_index_list_curves_PD1,'All_kits_spatial_mean_of_mode',class_name_list,'_PD1_spatial_mean_of_mode','Spatial PD-1',color_flag);
        %Tact
        column_index_list_curves_Tact=  index_list(and(contains(name_list_all,'Tact'),contains(name_list_all,'mean_of_mode'))); %Tact in kit order    spatial distance Mean of Mode Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves_Tact))];
        parse_csv_and_plot_curve_for_classes(output_folder,phenotype_table_all_use,column_index_list_curves_Tact,'All_kits_spatial_mean_of_mode',class_name_list,'_Tact_spatial_mean_of_mode','Spatial T-act',color_flag);


        %%Median of Mode
        %All
        column_index_list_curves=  index_list(contains(name_list_all,'median_of_mode')); %All in kit order    spatial distance Median of Mode Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves))];
        parse_csv_and_plot_curve_for_classes(output_folder,phenotype_table_all_use,column_index_list_curves,'All_kits_spatial_median_of_mode',class_name_list,'_All_kits_spatial_median_of_mode','Spatial All Kits',color_flag);
        %PDL1
        column_index_list_curves_PDL1=  index_list(and(contains(name_list_all,'PDL1'),contains(name_list_all,'median_of_mode'))); %PDL1 in kit order    spatial distance Median of Mode Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves_PDL1))];
        parse_csv_and_plot_curve_for_classes(output_folder,phenotype_table_all_use,column_index_list_curves_PDL1,'All_kits_spatial_median_of_mode',class_name_list,'_PDL1_spatial_median_of_mode','Spatial PD-L1',color_flag);
        %PD1
        column_index_list_curves_PD1=  index_list(and(contains(name_list_all,'PD1'),contains(name_list_all,'median_of_mode'))); %PD1 in kit order    spatial distance Median of Mode Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves_PD1))];
        parse_csv_and_plot_curve_for_classes(output_folder,phenotype_table_all_use,column_index_list_curves_PD1,'All_kits_spatial_median_of_mode',class_name_list,'_PD1_spatial_median_of_mode','Spatial PD-1',color_flag);
        %Tact
        column_index_list_curves_Tact=  index_list(and(contains(name_list_all,'Tact'),contains(name_list_all,'median_of_mode'))); %Tact in kit order    spatial distance Median of Mode Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves_Tact))];
        parse_csv_and_plot_curve_for_classes(output_folder,phenotype_table_all_use,column_index_list_curves_Tact,'All_kits_spatial_median_of_mode',class_name_list,'_Tact_spatial_median_of_mode','Spatial T-act',color_flag);





        %%Mode of Mode
        %All
        column_index_list_curves=  index_list(contains(name_list_all,'mode_of_mode')); %All in kit order    spatial distance Mode of Mode Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves))];
        parse_csv_and_plot_curve_for_classes(output_folder,phenotype_table_all_use,column_index_list_curves,'All_kits_spatial_mode_of_mode',class_name_list,'_All_kits_spatial_mode_of_mode','Spatial All Kits',color_flag);
        %PDL1
        column_index_list_curves_PDL1=  index_list(and(contains(name_list_all,'PDL1'),contains(name_list_all,'mode_of_mode'))); %PDL1 in kit order    spatial distance Mode of Mode Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves_PDL1))];
        parse_csv_and_plot_curve_for_classes(output_folder,phenotype_table_all_use,column_index_list_curves_PDL1,'All_kits_spatial_mode_of_mode',class_name_list,'_PDL1_spatial_mode_of_mode','Spatial PD-L1',color_flag);
        %PD1
        column_index_list_curves_PD1=  index_list(and(contains(name_list_all,'PD1'),contains(name_list_all,'mode_of_mode'))); %PD1 in kit order    spatial distance Mode of Mode Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves_PD1))];
        parse_csv_and_plot_curve_for_classes(output_folder,phenotype_table_all_use,column_index_list_curves_PD1,'All_kits_spatial_mode_of_mode',class_name_list,'_PD1_spatial_mode_of_mode','Spatial PD-1',color_flag);
        %Tact
        column_index_list_curves_Tact=  index_list(and(contains(name_list_all,'Tact'),contains(name_list_all,'mode_of_mode'))); %Tact in kit order    spatial distance Mode of Mode Neighbour distance
        color_flag= [ones(1,length(column_index_list_curves_Tact))];
        parse_csv_and_plot_curve_for_classes(output_folder,phenotype_table_all_use,column_index_list_curves_Tact,'All_kits_spatial_mode_of_mode',class_name_list,'_Tact_spatial_mode_of_mode','Spatial T-act',color_flag);


        %%Mean of Count
        %All
        column_index_list_curves=  index_list(contains(name_list_all,'mean_of_neighbour_count')); %All in kit order    spatial distance Mean of Neighbour count
        color_flag= [ones(1,length(column_index_list_curves))];
        parse_csv_and_plot_curve_for_classes(output_folder,phenotype_table_all_use,column_index_list_curves,'All_kits_spatial_mean_of_neighbour_count',class_name_list,'_All_kits_spatial_mean_of_neighbour_count','Spatial All Kits',color_flag);
        %PDL1
        column_index_list_curves_PDL1=  index_list(and(contains(name_list_all,'PDL1'),contains(name_list_all,'mean_of_neighbour_count'))); %PDL1 in kit order    spatial distance Mean of Neighbour count
        color_flag= [ones(1,length(column_index_list_curves_PDL1))];
        parse_csv_and_plot_curve_for_classes(output_folder,phenotype_table_all_use,column_index_list_curves_PDL1,'All_kits_spatial_mean_of_neighbour_count',class_name_list,'_PDL1_spatial_mean_of_neighbour_count','Spatial PD-L1',color_flag);
        %PD1
        column_index_list_curves_PD1=  index_list(and(contains(name_list_all,'PD1'),contains(name_list_all,'mean_of_neighbour_count'))); %PD1 in kit order    spatial distance Mean of Neighbour count
        color_flag= [ones(1,length(column_index_list_curves_PD1))];
        parse_csv_and_plot_curve_for_classes(output_folder,phenotype_table_all_use,column_index_list_curves_PD1,'All_kits_spatial_mean_of_neighbour_count',class_name_list,'_PD1_spatial_mean_of_neighbour_count','Spatial PD-1',color_flag);
        %Tact
        column_index_list_curves_Tact=  index_list(and(contains(name_list_all,'Tact'),contains(name_list_all,'mean_of_neighbour_count'))); %Tact in kit order    spatial distance Mean of Neighbour count
        color_flag= [ones(1,length(column_index_list_curves_Tact))];
        parse_csv_and_plot_curve_for_classes(output_folder,phenotype_table_all_use,column_index_list_curves_Tact,'All_kits_spatial_mean_of_neighbour_count',class_name_list,'_Tact_spatial_mean_of_neighbour_count','Spatial T-act',color_flag);


        %%Median of Count
        %All
        column_index_list_curves=  index_list(contains(name_list_all,'median_of_neighbour_count')); %All in kit order    spatial distance Median of Neighbour count
        color_flag= [ones(1,length(column_index_list_curves))];
        parse_csv_and_plot_curve_for_classes(output_folder,phenotype_table_all_use,column_index_list_curves,'All_kits_spatial_median_of_neighbour_count',class_name_list,'_All_kits_spatial_median_of_neighbour_count','Spatial All Kits',color_flag);
        %PDL1
        column_index_list_curves_PDL1=  index_list(and(contains(name_list_all,'PDL1'),contains(name_list_all,'median_of_neighbour_count'))); %PDL1 in kit order    spatial distance Median of Neighbour count
        color_flag= [ones(1,length(column_index_list_curves_PDL1))];
        parse_csv_and_plot_curve_for_classes(output_folder,phenotype_table_all_use,column_index_list_curves_PDL1,'All_kits_spatial_median_of_neighbour_count',class_name_list,'_PDL1_spatial_median_of_neighbour_count','Spatial PD-L1',color_flag);
        %PD1
        column_index_list_curves_PD1=  index_list(and(contains(name_list_all,'PD1'),contains(name_list_all,'median_of_neighbour_count'))); %PD1 in kit order    spatial distance Median of Neighbour count
        color_flag= [ones(1,length(column_index_list_curves_PD1))];
        parse_csv_and_plot_curve_for_classes(output_folder,phenotype_table_all_use,column_index_list_curves_PD1,'All_kits_spatial_median_of_neighbour_count',class_name_list,'_PD1_spatial_median_of_neighbour_count','Spatial PD-1',color_flag);
        %Tact
        column_index_list_curves_Tact=  index_list(and(contains(name_list_all,'Tact'),contains(name_list_all,'median_of_neighbour_count'))); %Tact in kit order    spatial distance Median of Neighbour count
        color_flag= [ones(1,length(column_index_list_curves_Tact))];
        parse_csv_and_plot_curve_for_classes(output_folder,phenotype_table_all_use,column_index_list_curves_Tact,'All_kits_spatial_median_of_neighbour_count',class_name_list,'_Tact_spatial_median_of_neighbour_count','Spatial T-act',color_flag);



        %%Mode of Count
        %All
        column_index_list_curves=  index_list(contains(name_list_all,'mode_of_neighbour_count')); %All in kit order    spatial distance Mode of Neighbour count
        color_flag= [ones(1,length(column_index_list_curves))];
        parse_csv_and_plot_curve_for_classes(output_folder,phenotype_table_all_use,column_index_list_curves,'All_kits_spatial_mode_of_neighbour_count',class_name_list,'_All_kits_spatial_mode_of_neighbour_count','Spatial All Kits',color_flag);
        %PDL1
        column_index_list_curves_PDL1=  index_list(and(contains(name_list_all,'PDL1'),contains(name_list_all,'mode_of_neighbour_count'))); %PDL1 in kit order    spatial distance Mode of Neighbour count
        color_flag= [ones(1,length(column_index_list_curves_PDL1))];
        parse_csv_and_plot_curve_for_classes(output_folder,phenotype_table_all_use,column_index_list_curves_PDL1,'All_kits_spatial_mode_of_neighbour_count',class_name_list,'_PDL1_spatial_mode_of_neighbour_count','Spatial PD-L1',color_flag);
        %PD1
        column_index_list_curves_PD1=  index_list(and(contains(name_list_all,'PD1'),contains(name_list_all,'mode_of_neighbour_count'))); %PD1 in kit order    spatial distance Mode of Neighbour count
        color_flag= [ones(1,length(column_index_list_curves_PD1))];
        parse_csv_and_plot_curve_for_classes(output_folder,phenotype_table_all_use,column_index_list_curves_PD1,'All_kits_spatial_mode_of_neighbour_count',class_name_list,'_PD1_spatial_mode_of_neighbour_count','Spatial PD-1',color_flag);
        %Tact
        column_index_list_curves_Tact=  index_list(and(contains(name_list_all,'Tact'),contains(name_list_all,'mode_of_neighbour_count'))); %Tact in kit order    spatial distance Mode of Neighbour count
        color_flag= [ones(1,length(column_index_list_curves_Tact))];
        parse_csv_and_plot_curve_for_classes(output_folder,phenotype_table_all_use,column_index_list_curves_Tact,'All_kits_spatial_mode_of_neighbour_count',class_name_list,'_Tact_spatial_mode_of_neighbour_count','Spatial T-act',color_flag);




        %%Mean of density
        %All
        column_index_list_curves=  index_list(contains(name_list_all,'mean_of_neighbour_density_mm')); %All in kit order    spatial distance Mean of Neighbour density
        color_flag= [ones(1,length(column_index_list_curves))];
        parse_csv_and_plot_curve_for_classes(output_folder,phenotype_table_all_use,column_index_list_curves,'All_kits_spatial_mean_of_neighbour_density_mm',class_name_list,'_All_kits_spatial_mean_of_neighbour_density_mm','Spatial All Kits',color_flag);
        %PDL1
        column_index_list_curves_PDL1=  index_list(and(contains(name_list_all,'PDL1'),contains(name_list_all,'mean_of_neighbour_density_mm'))); %PDL1 in kit order    spatial distance Mean of Neighbour density
        color_flag= [ones(1,length(column_index_list_curves_PDL1))];
        parse_csv_and_plot_curve_for_classes(output_folder,phenotype_table_all_use,column_index_list_curves_PDL1,'All_kits_spatial_mean_of_neighbour_density_mm',class_name_list,'_PDL1_spatial_mean_of_neighbour_density_mm','Spatial PD-L1',color_flag);
        %PD1
        column_index_list_curves_PD1=  index_list(and(contains(name_list_all,'PD1'),contains(name_list_all,'mean_of_neighbour_density_mm'))); %PD1 in kit order    spatial distance Mean of Neighbour density
        color_flag= [ones(1,length(column_index_list_curves_PD1))];
        parse_csv_and_plot_curve_for_classes(output_folder,phenotype_table_all_use,column_index_list_curves_PD1,'All_kits_spatial_mean_of_neighbour_density_mm',class_name_list,'_PD1_spatial_mean_of_neighbour_density_mm','Spatial PD-1',color_flag);
        %Tact
        column_index_list_curves_Tact=  index_list(and(contains(name_list_all,'Tact'),contains(name_list_all,'mean_of_neighbour_density_mm'))); %Tact in kit order    spatial distance Mean of Neighbour density
        color_flag= [ones(1,length(column_index_list_curves_Tact))];
        parse_csv_and_plot_curve_for_classes(output_folder,phenotype_table_all_use,column_index_list_curves_Tact,'All_kits_spatial_mean_of_neighbour_density_mm',class_name_list,'_Tact_spatial_mean_of_neighbour_density_mm','Spatial T-act',color_flag);


        %%Median of density
        %All
        column_index_list_curves=  index_list(contains(name_list_all,'median_of_neighbour_density_mm')); %All in kit order    spatial distance Median of Neighbour density
        color_flag= [ones(1,length(column_index_list_curves))];
        parse_csv_and_plot_curve_for_classes(output_folder,phenotype_table_all_use,column_index_list_curves,'All_kits_spatial_median_of_neighbour_density_mm',class_name_list,'_All_kits_spatial_median_of_neighbour_density_mm','Spatial All Kits',color_flag);
        %PDL1
        column_index_list_curves_PDL1=  index_list(and(contains(name_list_all,'PDL1'),contains(name_list_all,'median_of_neighbour_density_mm'))); %PDL1 in kit order    spatial distance Median of Neighbour density
        color_flag= [ones(1,length(column_index_list_curves_PDL1))];
        parse_csv_and_plot_curve_for_classes(output_folder,phenotype_table_all_use,column_index_list_curves_PDL1,'All_kits_spatial_median_of_neighbour_density_mm',class_name_list,'_PDL1_spatial_median_of_neighbour_density_mm','Spatial PD-L1',color_flag);
        %PD1
        column_index_list_curves_PD1=  index_list(and(contains(name_list_all,'PD1'),contains(name_list_all,'median_of_neighbour_density_mm'))); %PD1 in kit order    spatial distance Median of Neighbour density
        color_flag= [ones(1,length(column_index_list_curves_PD1))];
        parse_csv_and_plot_curve_for_classes(output_folder,phenotype_table_all_use,column_index_list_curves_PD1,'All_kits_spatial_median_of_neighbour_density_mm',class_name_list,'_PD1_spatial_median_of_neighbour_density_mm','Spatial PD-1',color_flag);
        %Tact
        column_index_list_curves_Tact=  index_list(and(contains(name_list_all,'Tact'),contains(name_list_all,'median_of_neighbour_density_mm'))); %Tact in kit order    spatial distance Median of Neighbour density
        color_flag= [ones(1,length(column_index_list_curves_Tact))];
        parse_csv_and_plot_curve_for_classes(output_folder,phenotype_table_all_use,column_index_list_curves_Tact,'All_kits_spatial_median_of_neighbour_density_mm',class_name_list,'_Tact_spatial_median_of_neighbour_density_mm','Spatial T-act',color_flag);



        %%Mode of density
        %All
        column_index_list_curves=  index_list(contains(name_list_all,'mode_of_neighbour_density_mm')); %All in kit order    spatial distance Mode of Neighbour density
        color_flag= [ones(1,length(column_index_list_curves))];
        parse_csv_and_plot_curve_for_classes(output_folder,phenotype_table_all_use,column_index_list_curves,'All_kits_spatial_mode_of_neighbour_density_mm',class_name_list,'_All_kits_spatial_mode_of_neighbour_density_mm','Spatial All Kits',color_flag);
        %PDL1
        column_index_list_curves_PDL1=  index_list(and(contains(name_list_all,'PDL1'),contains(name_list_all,'mode_of_neighbour_density_mm'))); %PDL1 in kit order    spatial distance Mode of Neighbour density
        color_flag= [ones(1,length(column_index_list_curves_PDL1))];
        parse_csv_and_plot_curve_for_classes(output_folder,phenotype_table_all_use,column_index_list_curves_PDL1,'All_kits_spatial_mode_of_neighbour_density_mm',class_name_list,'_PDL1_spatial_mode_of_neighbour_density_mm','Spatial PD-L1',color_flag);
        %PD1
        column_index_list_curves_PD1=  index_list(and(contains(name_list_all,'PD1'),contains(name_list_all,'mode_of_neighbour_density_mm'))); %PD1 in kit order    spatial distance Mode of Neighbour density
        color_flag= [ones(1,length(column_index_list_curves_PD1))];
        parse_csv_and_plot_curve_for_classes(output_folder,phenotype_table_all_use,column_index_list_curves_PD1,'All_kits_spatial_mode_of_neighbour_density_mm',class_name_list,'_PD1_spatial_mode_of_neighbour_density_mm','Spatial PD-1',color_flag);
        %     Tact
        column_index_list_curves_Tact=  index_list(and(contains(name_list_all,'Tact'),contains(name_list_all,'mode_of_neighbour_density_mm'))); %Tact in kit order    spatial distance Mode of Neighbour density
        color_flag= [ones(1,length(column_index_list_curves_Tact))];
        parse_csv_and_plot_curve_for_classes(output_folder,phenotype_table_all_use,column_index_list_curves_Tact,'All_kits_spatial_mode_of_neighbour_density_mm',class_name_list,'_Tact_spatial_mode_of_neighbour_density_mm','Spatial T-act',color_flag);


        %T-test and bar plot

        %Bar plots and t-tests
        fprintf('\n\nBar and box plots and t-tests...\n');
        fprintf('\n\n We do T-tests first...\n');
        %     All kits t-test: density
        column_index_list_all=    index_list(and(~contains(name_list_all,'pair'),and(~contains(name_list_all,'neighbour'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'density'))))); %Only  +ves and density phenotypes
        parse_csv_and_t_test(output_folder,phenotype_table_all_use,column_index_list_all,'All_kits_density');

%         %         All kits t-test: mean of mean cell intensity
%         column_index_list_all=    index_list(and(~contains(name_list_all,'pair'),and(~contains(name_list_all,'neighbour'),and(~contains(name_list_all,'_DAPI_mean'),and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'_mean'))))))); %Only  +ves and mean phenotypes
%         parse_csv_and_t_test(output_folder,phenotype_table_all_use,column_index_list_all,'All_kits_mean');
% 
%         %         All kits t-test: median of mean cell intensity
%         column_index_list_all=    index_list(and(~contains(name_list_all,'pair'),and(~contains(name_list_all,'neighbour'),and(~contains(name_list_all,'_DAPI_median'),and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'_median'))))))); %Only  +ves and median phenotypes
%         parse_csv_and_t_test(output_folder,phenotype_table_all_use,column_index_list_all,'All_kits_median');
% 
% 
%         %         All kits t-test: mode of mean cell intensity
%         column_index_list_all=    index_list(and(~contains(name_list_all,'pair'),and(~contains(name_list_all,'neighbour'),and(~contains(name_list_all,'_DAPI_mode'),and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'_mode'))))))); %Only  +ves and mode phenotypes
%         parse_csv_and_t_test(output_folder,phenotype_table_all_use,column_index_list_all,'All_kits_mode');
% 

        column_index_list_all=  index_list(contains(name_list_all,'mean_of_min')); %All 3 kits spatial
        parse_csv_and_t_test(output_folder,phenotype_table_all_use,column_index_list_all,'All_kits_spatial_mean_of_min');


        column_index_list_all=  index_list(contains(name_list_all,'mean_of_neighbour_density_mm')); %All 3  kits spatial
        parse_csv_and_t_test(output_folder,phenotype_table_all_use,column_index_list_all,'All_kits_spatial_mean_of_neighbour_density_mm');

%         column_index_list_all=  index_list(contains(name_list_all,'median_of_neighbour_density_mm')); %All 3 kits spatial
%         parse_csv_and_t_test(output_folder,phenotype_table_all_use,column_index_list_all,'All_kits_spatial_median_of_neighbour_density_mm');
% 
%         column_index_list_all=  index_list(contains(name_list_all,'mode_of_neighbour_density_mm')); %All 3 kits spatial
%         parse_csv_and_t_test(output_folder,phenotype_table_all_use,column_index_list_all,'All_kits_spatial_mode_of_neighbour_density_mm');
% 
% 
%         column_index_list_all=  index_list(contains(name_list_all,'median_of_min')); %All 3 kits spatial
%         parse_csv_and_t_test(output_folder,phenotype_table_all_use,column_index_list_all,'All_kits_spatial_median_of_min');
% 
% 
%         column_index_list_all=  index_list(contains(name_list_all,'mode_of_min')); %All 3 kits spatial
%         parse_csv_and_t_test(output_folder,phenotype_table_all_use,column_index_list_all,'All_kits_spatial_mode_of_min');

        column_index_list_all=  index_list(contains(name_list_all,'mean_of_mean')); %All 3 kits spatial
        parse_csv_and_t_test(output_folder,phenotype_table_all_use,column_index_list_all,'All_kits_spatial_mean_of_mean');

        
        
        %         Bar and box plots        
        fprintf('\n\nBar and box plots...\n');
        column_index_list_all= index_list(and(~contains(name_list_all,'neighbour'),or( contains(name_list_all,'mean_vector_mean'),or( contains(name_list_all,'count'),or( contains(name_list_all,'tissue'),or(contains(name_list_all,'percentage'),contains(name_list_all,'density')))))));
        parse_csv_and_bar_plot_across_classes(output_folder,phenotype_table_all_use,column_index_list_all,'All_kits_density');
% 
% 
%         column_index_list_all=  index_list(and(~contains(name_list_all,'pair'),and(~contains(name_list_all,'neighbour'),and(~contains(name_list_all,'_DAPI_mean'),and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'_mean'))))))); %Only  +ves and mean phenotypes
%         parse_csv_and_bar_plot_across_classes(output_folder,phenotype_table_all_use,column_index_list_all,'All_kits_mean');
% 
% 
%         column_index_list_all=  index_list(and(~contains(name_list_all,'pair'),and(~contains(name_list_all,'neighbour'),and(~contains(name_list_all,'_DAPI_median'),and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'_median'))))))); %Only  +ves and median phenotypes
%         parse_csv_and_bar_plot_across_classes(output_folder,phenotype_table_all_use,column_index_list_all,'All_kits_median');
% 
%         column_index_list_all=  index_list(and(~contains(name_list_all,'pair'),and(~contains(name_list_all,'neighbour'),and(~contains(name_list_all,'_DAPI_mode'),and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'_mode'))))))); %Only  +ves and median phenotypes
%         parse_csv_and_bar_plot_across_classes(output_folder,phenotype_table_all_use,column_index_list_all,'All_kits_mode');

        %     %Spatial
        column_index_list_all=  index_list(contains(name_list_all,'mean_of_min')); %All 3 kits spatial
        parse_csv_and_bar_plot_across_classes(output_folder,phenotype_table_all_use,column_index_list_all,'All_kits_spatial_mean_of_min');

        column_index_list_all=  index_list(and(contains(name_list_all,'PDL1'),contains(name_list_all,'mean_of_neighbour_density_mm'))); %PDL1 kits spatial
        parse_csv_and_bar_plot_across_classes(output_folder,phenotype_table_all_use,column_index_list_all,'All_kits_spatial_mean_of_neighbour_density_mm');

% 
%         column_index_list_all=  index_list(and(contains(name_list_all,'PDL1'),contains(name_list_all,'median_of_neighbour_density_mm'))); %PDL1 kits spatial
%         parse_csv_and_bar_plot_across_classes(output_folder,phenotype_table_all_use,column_index_list_all,'All_kits_spatial_median_of_neighbour_density_mm');
% 
% 
        column_index_list_all=  index_list(contains(name_list_all,'mean_of_mean')); %All 3 kits spatial
        parse_csv_and_bar_plot_across_classes(output_folder,phenotype_table_all_use,column_index_list_all,'All_kits_spatial_mean_of_mean');
        %

%         column_index_list_all=  index_list(contains(name_list_all,'median_of_min')); %All 3 kits spatial
%         parse_csv_and_bar_plot_across_classes(output_folder,phenotype_table_all_use,column_index_list_all,'All_kits_spatial_median_of_min');

%         column_index_list_all=  index_list(contains(name_list_all,'mode_of_min')); %All 3 kits spatial
%         parse_csv_and_bar_plot_across_classes(output_folder,phenotype_table_all_use,column_index_list_all,'All_kits_spatial_mode_of_min');


    end

    tend = toc(tStart);
    fprintf('Time taken : %s\n',convert_tic_to_time(tend));

end