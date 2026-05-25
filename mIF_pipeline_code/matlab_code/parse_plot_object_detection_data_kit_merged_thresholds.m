%Function to parse the saved histogram data CSV and save the statistics
%binary thresholds
%INPUT
% batch_id: batch id
%kit_name: Name of the kit
% filename: path to all CSV for this kit and batch
% channel_name: channel names
% output_plot_name: output plot name
% metric_type: mean/median/entropy

%OUTPUT
% Updated file are saved in the same path
% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function parse_plot_object_detection_data_kit_merged_thresholds(batch_id,kit_name,filename,channel_name,output_plot_name,metric_type)

    %Read CSV
    %Consolidate into one table
    %Plot from table

    if(and(and(isfile(filename{1}),isfile(filename{2})),and(isfile(filename{3}),isfile(filename{4})))) % Check if the CSV's exist

        fprintf('Batch:%d and Kit:%s\n',batch_id,kit_name);
        for index = 1:4
            fprintf('Channel: %s, File:\n%s\n%s\n',channel_name{index},filename{index});
        end

        fprintf('The following files exists...\n%s\n%s\n%s\n%s\n',filename{1},filename{2},filename{3},filename{4});
        fprintf('Parsing and Plotting..\n');

        table_ch1_all = readtable(filename{1},'PreserveVariableNames',true);
        table_ch2_all = readtable(filename{2},'PreserveVariableNames',true);
        table_ch3_all = readtable(filename{3},'PreserveVariableNames',true);
        table_ch4_all = readtable(filename{4},'PreserveVariableNames',true);

        %Finding grading and batch id for scatter plot
        filename_slide ='G:\Malay_Analysis_Prostate\_docs\Slide_ID_with_date_batch_1_3.csv';  %Permanent link batch 1 to 3
        if(~isfile(filename_slide))
            filename_slide ='D:\codes\Multiplex_Ultivue\_docs\Slide_ID_with_date_batch_1_3.csv'; %Permanent link batch 1 to 3
        end
        phenotype_table_slide = readtable(filename_slide,'PreserveVariableNames',true);

        if(and(and(height(table_ch1_all)>0, height(table_ch2_all)>0), and(height(table_ch3_all)>0,height(table_ch4_all)>0)))
            rng('default');

            slide_ID_list = string(unique(table_ch1_all.Slide_ID));
            t=[1,randperm(length(slide_ID_list)-1)+1];
            for index = 1:5 %;1:length(t)
                slide_ID =slide_ID_list(t(index));
                grading= char(find_grading(phenotype_table_slide,slide_ID));

                fprintf('Slide: %s, Batch: %d, Grading: %s, metric: %s\n',slide_ID,  batch_id, grading, metric_type);


                rows_index = (string(table_ch1_all.Slide_ID) == string(slide_ID));
                table_ch1 = table_ch1_all(rows_index,:);
                rows_index = (string(table_ch2_all.Slide_ID) == string(slide_ID));
                table_ch2 = table_ch2_all(rows_index,:);
                rows_index = (string(table_ch3_all.Slide_ID) == string(slide_ID));
                table_ch3 = table_ch3_all(rows_index,:);
                rows_index = (string(table_ch4_all.Slide_ID) == string(slide_ID));
                table_ch4 = table_ch4_all(rows_index,:);

                tt=table_ch1.Properties.VariableNames';
                %                 tt2=tt(contains(table_ch1.Properties.VariableNames,'GMM'));



                phenotype_table= table(table_ch1.Slide_ID,...
                    table_ch1.Improved_WSI_Cell_Moments,...
                    table_ch1.Improved_WSI_Cell_Count_Moments,...
                    table_ch1.Improved_WSI_Cell_Percentage_Moments,...
                    table_ch1.Improved_WSI_Cell_Density_Moments,...
                    table_ch1.Improved_WSI_Cell_Rosin_non_zero,...
                    table_ch1.Improved_WSI_Cell_Count_Rosin_non_zero,...
                    table_ch1.Improved_WSI_Cell_Percentage_Rosin_non_zero,...
                    table_ch1.Improved_WSI_Cell_Density_Rosin_non_zero,...
                    table_ch1.Improved_WSI_Cell_Mu_3sigma,...
                    table_ch1.Improved_WSI_Cell_Count_Mu_3sigma,...
                    table_ch1.Improved_WSI_Cell_Percentage_Mu_3sigma,...
                    table_ch1.Improved_WSI_Cell_Density_Mu_3sigma,...
                    table_ch1.Improved_WSI_Cell_Mu_3sigma_Moderate,...
                    table_ch1.Improved_WSI_Cell_Count_Mu_3sigma_Moderate,...
                    table_ch1.Improved_WSI_Cell_Percentage_Mu_3sigma_Moderate,...
                    table_ch1.Improved_WSI_Cell_Density_Mu_3sigma_Moderate,...
                    table_ch1.Improved_WSI_Cell_Mu_3sigma_Strong,...
                    table_ch1.Improved_WSI_Cell_Count_Mu_3sigma_Strong,...
                    table_ch1.Improved_WSI_Cell_Percentage_Mu_3sigma_Strong,...
                    table_ch1.Improved_WSI_Cell_Density_Mu_3sigma_Strong,...
                    table_ch1.Improved_WSI_Cell_Moments_Tri_First_non_zero,...
                    table_ch1.Improved_WSI_Cell_Count_Moments_Tri_First_non_zero,...
                    table_ch1.Improved_WSI_Cell_Percentage_Moments_Tri_First_non_zero,...
                    table_ch1.Improved_WSI_Cell_Density_Moments_Tri_First_non_zero,...
                    table_ch2.Improved_WSI_Cell_Moments,...
                    table_ch2.Improved_WSI_Cell_Count_Moments,...
                    table_ch2.Improved_WSI_Cell_Percentage_Moments,...
                    table_ch2.Improved_WSI_Cell_Density_Moments,...
                    table_ch2.Improved_WSI_Cell_Rosin_non_zero,...
                    table_ch2.Improved_WSI_Cell_Count_Rosin_non_zero,...
                    table_ch2.Improved_WSI_Cell_Percentage_Rosin_non_zero,...
                    table_ch2.Improved_WSI_Cell_Density_Rosin_non_zero,...
                    table_ch2.Improved_WSI_Cell_Mu_3sigma,...
                    table_ch2.Improved_WSI_Cell_Count_Mu_3sigma,...
                    table_ch2.Improved_WSI_Cell_Percentage_Mu_3sigma,...
                    table_ch2.Improved_WSI_Cell_Density_Mu_3sigma,...
                    table_ch2.Improved_WSI_Cell_Mu_3sigma_Moderate,...
                    table_ch2.Improved_WSI_Cell_Count_Mu_3sigma_Moderate,...
                    table_ch2.Improved_WSI_Cell_Percentage_Mu_3sigma_Moderate,...
                    table_ch2.Improved_WSI_Cell_Density_Mu_3sigma_Moderate,...
                    table_ch2.Improved_WSI_Cell_Mu_3sigma_Strong,...
                    table_ch2.Improved_WSI_Cell_Count_Mu_3sigma_Strong,...
                    table_ch2.Improved_WSI_Cell_Percentage_Mu_3sigma_Strong,...
                    table_ch2.Improved_WSI_Cell_Density_Mu_3sigma_Strong,...
                    table_ch2.Improved_WSI_Cell_Moments_Tri_First_non_zero,...
                    table_ch2.Improved_WSI_Cell_Count_Moments_Tri_First_non_zero,...
                    table_ch2.Improved_WSI_Cell_Percentage_Moments_Tri_First_non_zero,...
                    table_ch2.Improved_WSI_Cell_Density_Moments_Tri_First_non_zero,...
                    table_ch3.Improved_WSI_Cell_Moments,...
                    table_ch3.Improved_WSI_Cell_Count_Moments,...
                    table_ch3.Improved_WSI_Cell_Percentage_Moments,...
                    table_ch3.Improved_WSI_Cell_Density_Moments,...
                    table_ch3.Improved_WSI_Cell_Rosin_non_zero,...
                    table_ch3.Improved_WSI_Cell_Count_Rosin_non_zero,...
                    table_ch3.Improved_WSI_Cell_Percentage_Rosin_non_zero,...
                    table_ch3.Improved_WSI_Cell_Density_Rosin_non_zero,...
                    table_ch3.Improved_WSI_Cell_Mu_3sigma,...
                    table_ch3.Improved_WSI_Cell_Count_Mu_3sigma,...
                    table_ch3.Improved_WSI_Cell_Percentage_Mu_3sigma,...
                    table_ch3.Improved_WSI_Cell_Density_Mu_3sigma,...
                    table_ch3.Improved_WSI_Cell_Mu_3sigma_Moderate,...
                    table_ch3.Improved_WSI_Cell_Count_Mu_3sigma_Moderate,...
                    table_ch3.Improved_WSI_Cell_Percentage_Mu_3sigma_Moderate,...
                    table_ch3.Improved_WSI_Cell_Density_Mu_3sigma_Moderate,...
                    table_ch3.Improved_WSI_Cell_Mu_3sigma_Strong,...
                    table_ch3.Improved_WSI_Cell_Count_Mu_3sigma_Strong,...
                    table_ch3.Improved_WSI_Cell_Percentage_Mu_3sigma_Strong,...
                    table_ch3.Improved_WSI_Cell_Density_Mu_3sigma_Strong,...
                    table_ch3.Improved_WSI_Cell_Moments_Tri_First_non_zero,...
                    table_ch3.Improved_WSI_Cell_Count_Moments_Tri_First_non_zero,...
                    table_ch3.Improved_WSI_Cell_Percentage_Moments_Tri_First_non_zero,...
                    table_ch3.Improved_WSI_Cell_Density_Moments_Tri_First_non_zero,...
                    table_ch4.Improved_WSI_Cell_Moments,...
                    table_ch4.Improved_WSI_Cell_Count_Moments,...
                    table_ch4.Improved_WSI_Cell_Percentage_Moments,...
                    table_ch4.Improved_WSI_Cell_Density_Moments,...
                    table_ch4.Improved_WSI_Cell_Rosin_non_zero,...
                    table_ch4.Improved_WSI_Cell_Count_Rosin_non_zero,...
                    table_ch4.Improved_WSI_Cell_Percentage_Rosin_non_zero,...
                    table_ch4.Improved_WSI_Cell_Density_Rosin_non_zero,...
                    table_ch4.Improved_WSI_Cell_Mu_3sigma,...
                    table_ch4.Improved_WSI_Cell_Count_Mu_3sigma,...
                    table_ch4.Improved_WSI_Cell_Percentage_Mu_3sigma,...
                    table_ch4.Improved_WSI_Cell_Density_Mu_3sigma,...
                    table_ch4.Improved_WSI_Cell_Mu_3sigma_Moderate,...
                    table_ch4.Improved_WSI_Cell_Count_Mu_3sigma_Moderate,...
                    table_ch4.Improved_WSI_Cell_Percentage_Mu_3sigma_Moderate,...
                    table_ch4.Improved_WSI_Cell_Density_Mu_3sigma_Moderate,...
                    table_ch4.Improved_WSI_Cell_Mu_3sigma_Strong,...
                    table_ch4.Improved_WSI_Cell_Count_Mu_3sigma_Strong,...
                    table_ch4.Improved_WSI_Cell_Percentage_Mu_3sigma_Strong,...
                    table_ch4.Improved_WSI_Cell_Density_Mu_3sigma_Strong,...
                    table_ch4.Improved_WSI_Cell_Moments_Tri_First_non_zero,...
                    table_ch4.Improved_WSI_Cell_Count_Moments_Tri_First_non_zero,...
                    table_ch4.Improved_WSI_Cell_Percentage_Moments_Tri_First_non_zero,...
                    table_ch4.Improved_WSI_Cell_Density_Moments_Tri_First_non_zero,...
                    'VariableNames',{'Slide_ID',...
                    'Improved_WSI_Cell_Moments_1',...
                    'Improved_WSI_Cell_Count_Moments_1',...
                    'Improved_WSI_Cell_Percentage_Moments_1',...
                    'Improved_WSI_Cell_Density_Moments_1',...
                    'Improved_WSI_Cell_Rosin_non_zero_1',...
                    'Improved_WSI_Cell_Count_Rosin_non_zero_1',...
                    'Improved_WSI_Cell_Percentage_Rosin_non_zero_1',...
                    'Improved_WSI_Cell_Density_Rosin_non_zero_1',...
                    'Improved_WSI_Cell_Mu_3sigma_1',...
                    'Improved_WSI_Cell_Count_Mu_3sigma_1',...
                    'Improved_WSI_Cell_Percentage_Mu_3sigma_1',...
                    'Improved_WSI_Cell_Density_Mu_3sigma_1',...
                    'Improved_WSI_Cell_Mu_3sigma_Moderate_1',...
                    'Improved_WSI_Cell_Count_Mu_3sigma_Moderate_1',...
                    'Improved_WSI_Cell_Percentage_Mu_3sigma_Moderate_1',...
                    'Improved_WSI_Cell_Density_Mu_3sigma_Moderate_1',...
                    'Improved_WSI_Cell_Mu_3sigma_Strong_1',...
                    'Improved_WSI_Cell_Count_Mu_3sigma_Strong_1',...
                    'Improved_WSI_Cell_Percentage_Mu_3sigma_Strong_1',...
                    'Improved_WSI_Cell_Density_Mu_3sigma_Strong_1',...
                    'Improved_WSI_Cell_Moments_Tri_First_non_zero_1',...
                    'Improved_WSI_Cell_Count_Moments_Tri_First_non_zero_1',...
                    'Improved_WSI_Cell_Percentage_Moments_Tri_First_non_zero_1',...
                    'Improved_WSI_Cell_Density_Moments_Tri_First_non_zero_1',...
                    'Improved_WSI_Cell_Moments_2',...
                    'Improved_WSI_Cell_Count_Moments_2',...
                    'Improved_WSI_Cell_Percentage_Moments_2',...
                    'Improved_WSI_Cell_Density_Moments_2',...
                    'Improved_WSI_Cell_Rosin_non_zero_2',...
                    'Improved_WSI_Cell_Count_Rosin_non_zero_2',...
                    'Improved_WSI_Cell_Percentage_Rosin_non_zero_2',...
                    'Improved_WSI_Cell_Density_Rosin_non_zero_2',...
                    'Improved_WSI_Cell_Mu_3sigma_2',...
                    'Improved_WSI_Cell_Count_Mu_3sigma_2',...
                    'Improved_WSI_Cell_Percentage_Mu_3sigma_2',...
                    'Improved_WSI_Cell_Density_Mu_3sigma_2',...
                    'Improved_WSI_Cell_Mu_3sigma_Moderate_2',...
                    'Improved_WSI_Cell_Count_Mu_3sigma_Moderate_2',...
                    'Improved_WSI_Cell_Percentage_Mu_3sigma_Moderate_2',...
                    'Improved_WSI_Cell_Density_Mu_3sigma_Moderate_2',...
                    'Improved_WSI_Cell_Mu_3sigma_Strong_2',...
                    'Improved_WSI_Cell_Count_Mu_3sigma_Strong_2',...
                    'Improved_WSI_Cell_Percentage_Mu_3sigma_Strong_2',...
                    'Improved_WSI_Cell_Density_Mu_3sigma_Strong_2',...
                    'Improved_WSI_Cell_Moments_Tri_First_non_zero_2',...
                    'Improved_WSI_Cell_Count_Moments_Tri_First_non_zero_2',...
                    'Improved_WSI_Cell_Percentage_Moments_Tri_First_non_zero_2',...
                    'Improved_WSI_Cell_Density_Moments_Tri_First_non_zero_2',...
                    'Improved_WSI_Cell_Moments_3',...
                    'Improved_WSI_Cell_Count_Moments_3',...
                    'Improved_WSI_Cell_Percentage_Moments_3',...
                    'Improved_WSI_Cell_Density_Moments_3',...
                    'Improved_WSI_Cell_Rosin_non_zero_3',...
                    'Improved_WSI_Cell_Count_Rosin_non_zero_3',...
                    'Improved_WSI_Cell_Percentage_Rosin_non_zero_3',...
                    'Improved_WSI_Cell_Density_Rosin_non_zero_3',...
                    'Improved_WSI_Cell_Mu_3sigma_3',...
                    'Improved_WSI_Cell_Count_Mu_3sigma_3',...
                    'Improved_WSI_Cell_Percentage_Mu_3sigma_3',...
                    'Improved_WSI_Cell_Density_Mu_3sigma_3',...
                    'Improved_WSI_Cell_Mu_3sigma_Moderate_3',...
                    'Improved_WSI_Cell_Count_Mu_3sigma_Moderate_3',...
                    'Improved_WSI_Cell_Percentage_Mu_3sigma_Moderate_3',...
                    'Improved_WSI_Cell_Density_Mu_3sigma_Moderate_3',...
                    'Improved_WSI_Cell_Mu_3sigma_Strong_3',...
                    'Improved_WSI_Cell_Count_Mu_3sigma_Strong_3',...
                    'Improved_WSI_Cell_Percentage_Mu_3sigma_Strong_3',...
                    'Improved_WSI_Cell_Density_Mu_3sigma_Strong_3',...
                    'Improved_WSI_Cell_Moments_Tri_First_non_zero_3',...
                    'Improved_WSI_Cell_Count_Moments_Tri_First_non_zero_3',...
                    'Improved_WSI_Cell_Percentage_Moments_Tri_First_non_zero_3',...
                    'Improved_WSI_Cell_Density_Moments_Tri_First_non_zero_3',...
                    'Improved_WSI_Cell_Moments_4',...
                    'Improved_WSI_Cell_Count_Moments_4',...
                    'Improved_WSI_Cell_Percentage_Moments_4',...
                    'Improved_WSI_Cell_Density_Moments_4',...
                    'Improved_WSI_Cell_Rosin_non_zero_4',...
                    'Improved_WSI_Cell_Count_Rosin_non_zero_4',...
                    'Improved_WSI_Cell_Percentage_Rosin_non_zero_4',...
                    'Improved_WSI_Cell_Density_Rosin_non_zero_4',...
                    'Improved_WSI_Cell_Mu_3sigma_4',...
                    'Improved_WSI_Cell_Count_Mu_3sigma_4',...
                    'Improved_WSI_Cell_Percentage_Mu_3sigma_4',...
                    'Improved_WSI_Cell_Density_Mu_3sigma_4',...
                    'Improved_WSI_Cell_Mu_3sigma_Moderate_4',...
                    'Improved_WSI_Cell_Count_Mu_3sigma_Moderate_4',...
                    'Improved_WSI_Cell_Percentage_Mu_3sigma_Moderate_4',...
                    'Improved_WSI_Cell_Density_Mu_3sigma_Moderate_4',...
                    'Improved_WSI_Cell_Mu_3sigma_Strong_4',...
                    'Improved_WSI_Cell_Count_Mu_3sigma_Strong_4',...
                    'Improved_WSI_Cell_Percentage_Mu_3sigma_Strong_4',...
                    'Improved_WSI_Cell_Density_Mu_3sigma_Strong_4',...
                    'Improved_WSI_Cell_Moments_Tri_First_non_zero_4',...
                    'Improved_WSI_Cell_Count_Moments_Tri_First_non_zero_4',...
                    'Improved_WSI_Cell_Percentage_Moments_Tri_First_non_zero_4',...
                    'Improved_WSI_Cell_Density_Moments_Tri_First_non_zero_4',...
                    });

                tt_all=phenotype_table.Properties.VariableNames';
                clear legend_char;
                x_index = 1:6;

                legend_char_all{1} = '1) Rosin (Non Zero)';
                legend_char_all{2} = '2) \mu + 3\sigma';
                legend_char_all{3} = '3) \mu + 3\sigma Moderate';
                legend_char_all{4} = '4) \mu + 3\sigma Strong';
                legend_char_all{5} = '5) Moments';
                legend_char_all{6} = '6) Moments Tri First (Non Zero)';

                close all;



                %Improved data
                improved_threshold_1_1 = [phenotype_table.Improved_WSI_Cell_Rosin_non_zero_1];
                improved_threshold_2_1 = [phenotype_table.Improved_WSI_Cell_Mu_3sigma_1];
                improved_threshold_3_1 = [phenotype_table.Improved_WSI_Cell_Mu_3sigma_Moderate_1];
                improved_threshold_4_1 = [phenotype_table.Improved_WSI_Cell_Mu_3sigma_Strong_1];
                improved_threshold_5_1 = [phenotype_table.Improved_WSI_Cell_Moments_1];
                improved_threshold_6_1 = [phenotype_table.Improved_WSI_Cell_Moments_Tri_First_non_zero_1];
                improved_threshold_ch1  = [improved_threshold_1_1;improved_threshold_2_1;improved_threshold_3_1;improved_threshold_4_1;improved_threshold_5_1;improved_threshold_6_1];


                improved_count_1_1 = [phenotype_table.Improved_WSI_Cell_Count_Rosin_non_zero_1];
                improved_count_2_1 = [phenotype_table.Improved_WSI_Cell_Count_Mu_3sigma_1];
                improved_count_3_1 = [phenotype_table.Improved_WSI_Cell_Count_Mu_3sigma_Moderate_1];
                improved_count_4_1 = [phenotype_table.Improved_WSI_Cell_Count_Mu_3sigma_Strong_1];
                improved_count_5_1 = [phenotype_table.Improved_WSI_Cell_Count_Moments_1];
                improved_count_6_1 = [phenotype_table.Improved_WSI_Cell_Count_Moments_Tri_First_non_zero_1];
                improved_count_ch1  = [improved_count_1_1;improved_count_2_1;improved_count_3_1;improved_count_4_1;improved_count_5_1;improved_count_6_1];

                improved_percentage_1_1 = [phenotype_table.Improved_WSI_Cell_Percentage_Rosin_non_zero_1];
                improved_percentage_2_1 = [phenotype_table.Improved_WSI_Cell_Percentage_Mu_3sigma_1];
                improved_percentage_3_1 = [phenotype_table.Improved_WSI_Cell_Percentage_Mu_3sigma_Moderate_1];
                improved_percentage_4_1 = [phenotype_table.Improved_WSI_Cell_Percentage_Mu_3sigma_Strong_1];
                improved_percentage_5_1 = [phenotype_table.Improved_WSI_Cell_Percentage_Moments_1];
                improved_percentage_6_1 = [phenotype_table.Improved_WSI_Cell_Percentage_Moments_Tri_First_non_zero_1];
                improved_percentage_ch1  = [improved_percentage_1_1;improved_percentage_2_1;improved_percentage_3_1;improved_percentage_4_1;improved_percentage_5_1;improved_percentage_6_1];

                improved_density_1_1 = [phenotype_table.Improved_WSI_Cell_Density_Rosin_non_zero_1];
                improved_density_2_1 = [phenotype_table.Improved_WSI_Cell_Density_Mu_3sigma_1];
                improved_density_3_1 = [phenotype_table.Improved_WSI_Cell_Density_Mu_3sigma_Moderate_1];
                improved_density_4_1 = [phenotype_table.Improved_WSI_Cell_Density_Mu_3sigma_Strong_1];
                improved_density_5_1 = [phenotype_table.Improved_WSI_Cell_Density_Moments_1];
                improved_density_6_1 = [phenotype_table.Improved_WSI_Cell_Density_Moments_Tri_First_non_zero_1];
                improved_density_ch1  = [improved_density_1_1;improved_density_2_1;improved_density_3_1;improved_density_4_1;improved_density_5_1;improved_density_6_1];



                %Improved data


                improved_threshold_1_2 = [phenotype_table.Improved_WSI_Cell_Rosin_non_zero_2];
                improved_threshold_2_2 = [phenotype_table.Improved_WSI_Cell_Mu_3sigma_2];
                improved_threshold_3_2 = [phenotype_table.Improved_WSI_Cell_Mu_3sigma_Moderate_2];
                improved_threshold_4_2 = [phenotype_table.Improved_WSI_Cell_Mu_3sigma_Strong_2];
                improved_threshold_5_2 = [phenotype_table.Improved_WSI_Cell_Moments_2];
                improved_threshold_6_2 = [phenotype_table.Improved_WSI_Cell_Moments_Tri_First_non_zero_2];
                improved_threshold_ch2  = [improved_threshold_1_2;improved_threshold_2_2;improved_threshold_3_2;improved_threshold_4_2;improved_threshold_5_2;improved_threshold_6_2];

                improved_count_1_2 = [phenotype_table.Improved_WSI_Cell_Count_Rosin_non_zero_2];
                improved_count_2_2 = [phenotype_table.Improved_WSI_Cell_Count_Mu_3sigma_2];
                improved_count_3_2 = [phenotype_table.Improved_WSI_Cell_Count_Mu_3sigma_Moderate_2];
                improved_count_4_2 = [phenotype_table.Improved_WSI_Cell_Count_Mu_3sigma_Strong_2];
                improved_count_5_2 = [phenotype_table.Improved_WSI_Cell_Count_Moments_2];
                improved_count_6_2 = [phenotype_table.Improved_WSI_Cell_Count_Moments_Tri_First_non_zero_2];
                improved_count_ch2  = [improved_count_1_2;improved_count_2_2;improved_count_3_2;improved_count_4_2;improved_count_5_2;improved_count_6_2];

                improved_percentage_1_2 = [phenotype_table.Improved_WSI_Cell_Percentage_Rosin_non_zero_2];
                improved_percentage_2_2 = [phenotype_table.Improved_WSI_Cell_Percentage_Mu_3sigma_2];
                improved_percentage_3_2 = [phenotype_table.Improved_WSI_Cell_Percentage_Mu_3sigma_Moderate_2];
                improved_percentage_4_2 = [phenotype_table.Improved_WSI_Cell_Percentage_Mu_3sigma_Strong_2];
                improved_percentage_5_2 = [phenotype_table.Improved_WSI_Cell_Percentage_Moments_2];
                improved_percentage_6_2 = [phenotype_table.Improved_WSI_Cell_Percentage_Moments_Tri_First_non_zero_2];
                improved_percentage_ch2  = [improved_percentage_1_2;improved_percentage_2_2;improved_percentage_3_2;improved_percentage_4_2;improved_percentage_5_2;improved_percentage_6_2];

                improved_density_1_2 = [phenotype_table.Improved_WSI_Cell_Density_Rosin_non_zero_2];
                improved_density_2_2 = [phenotype_table.Improved_WSI_Cell_Density_Mu_3sigma_2];
                improved_density_3_2 = [phenotype_table.Improved_WSI_Cell_Density_Mu_3sigma_Moderate_2];
                improved_density_4_2 = [phenotype_table.Improved_WSI_Cell_Density_Mu_3sigma_Strong_2];
                improved_density_5_2 = [phenotype_table.Improved_WSI_Cell_Density_Moments_2];
                improved_density_6_2 = [phenotype_table.Improved_WSI_Cell_Density_Moments_Tri_First_non_zero_2];
                improved_density_ch2  = [improved_density_1_2;improved_density_2_2;improved_density_3_2;improved_density_4_2;improved_density_5_2;improved_density_6_2];




                %Improved data
                improved_threshold_1_3 = [phenotype_table.Improved_WSI_Cell_Rosin_non_zero_3];
                improved_threshold_2_3 = [phenotype_table.Improved_WSI_Cell_Mu_3sigma_3];
                improved_threshold_3_3 = [phenotype_table.Improved_WSI_Cell_Mu_3sigma_Moderate_3];
                improved_threshold_4_3 = [phenotype_table.Improved_WSI_Cell_Mu_3sigma_Strong_3];
                improved_threshold_5_3 = [phenotype_table.Improved_WSI_Cell_Moments_3];
                improved_threshold_6_3 = [phenotype_table.Improved_WSI_Cell_Moments_Tri_First_non_zero_3];
                improved_threshold_ch3  = [improved_threshold_1_3;improved_threshold_2_3;improved_threshold_3_3;improved_threshold_4_3;improved_threshold_5_3;improved_threshold_6_3];
                improved_count_1_3 = [phenotype_table.Improved_WSI_Cell_Count_Rosin_non_zero_3];
                improved_count_2_3 = [phenotype_table.Improved_WSI_Cell_Count_Mu_3sigma_3];
                improved_count_3_3 = [phenotype_table.Improved_WSI_Cell_Count_Mu_3sigma_Moderate_3];
                improved_count_4_3 = [phenotype_table.Improved_WSI_Cell_Count_Mu_3sigma_Strong_3];
                improved_count_5_3 = [phenotype_table.Improved_WSI_Cell_Count_Moments_3];
                improved_count_6_3 = [phenotype_table.Improved_WSI_Cell_Count_Moments_Tri_First_non_zero_3];
                improved_count_ch3  = [improved_count_1_3;improved_count_2_3;improved_count_3_3;improved_count_4_3;improved_count_5_3;improved_count_6_3];
                improved_percentage_1_3 = [phenotype_table.Improved_WSI_Cell_Percentage_Rosin_non_zero_3];
                improved_percentage_2_3 = [phenotype_table.Improved_WSI_Cell_Percentage_Mu_3sigma_3];
                improved_percentage_3_3 = [phenotype_table.Improved_WSI_Cell_Percentage_Mu_3sigma_Moderate_3];
                improved_percentage_4_3 = [phenotype_table.Improved_WSI_Cell_Percentage_Mu_3sigma_Strong_3];
                improved_percentage_5_3 = [phenotype_table.Improved_WSI_Cell_Percentage_Moments_3];
                improved_percentage_6_3 = [phenotype_table.Improved_WSI_Cell_Percentage_Moments_Tri_First_non_zero_3];
                improved_percentage_ch3  = [improved_percentage_1_3;improved_percentage_2_3;improved_percentage_3_3;improved_percentage_4_3;improved_percentage_5_3;improved_percentage_6_3];
                improved_density_1_3 = [phenotype_table.Improved_WSI_Cell_Density_Rosin_non_zero_3];
                improved_density_2_3 = [phenotype_table.Improved_WSI_Cell_Density_Mu_3sigma_3];
                improved_density_3_3 = [phenotype_table.Improved_WSI_Cell_Density_Mu_3sigma_Moderate_3];
                improved_density_4_3 = [phenotype_table.Improved_WSI_Cell_Density_Mu_3sigma_Strong_3];
                improved_density_5_3 = [phenotype_table.Improved_WSI_Cell_Density_Moments_3];
                improved_density_6_3 = [phenotype_table.Improved_WSI_Cell_Density_Moments_Tri_First_non_zero_3];
                improved_density_ch3  = [improved_density_1_3;improved_density_2_3;improved_density_3_3;improved_density_4_3;improved_density_5_3;improved_density_6_3];



                %Improved data
                improved_threshold_1_4 = [phenotype_table.Improved_WSI_Cell_Rosin_non_zero_4];
                improved_threshold_2_4 = [phenotype_table.Improved_WSI_Cell_Mu_3sigma_4];
                improved_threshold_3_4 = [phenotype_table.Improved_WSI_Cell_Mu_3sigma_Moderate_4];
                improved_threshold_4_4 = [phenotype_table.Improved_WSI_Cell_Mu_3sigma_Strong_4];
                improved_threshold_5_4 = [phenotype_table.Improved_WSI_Cell_Moments_4];
                improved_threshold_6_4 = [phenotype_table.Improved_WSI_Cell_Moments_Tri_First_non_zero_4];
                improved_threshold_ch4  = [improved_threshold_1_4;improved_threshold_2_4;improved_threshold_3_4;improved_threshold_4_4;improved_threshold_5_4;improved_threshold_6_4];

                improved_count_1_4 = [phenotype_table.Improved_WSI_Cell_Count_Rosin_non_zero_4];
                improved_count_2_4 = [phenotype_table.Improved_WSI_Cell_Count_Mu_3sigma_4];
                improved_count_3_4 = [phenotype_table.Improved_WSI_Cell_Count_Mu_3sigma_Moderate_4];
                improved_count_4_4 = [phenotype_table.Improved_WSI_Cell_Count_Mu_3sigma_Strong_4];
                improved_count_5_4 = [phenotype_table.Improved_WSI_Cell_Count_Moments_4];
                improved_count_6_4 = [phenotype_table.Improved_WSI_Cell_Count_Moments_Tri_First_non_zero_4];
                improved_count_ch4  = [improved_count_1_4;improved_count_2_4;improved_count_3_4;improved_count_4_4;improved_count_5_4;improved_count_6_4];

                improved_percentage_1_4 = [phenotype_table.Improved_WSI_Cell_Percentage_Rosin_non_zero_4];
                improved_percentage_2_4 = [phenotype_table.Improved_WSI_Cell_Percentage_Mu_3sigma_4];
                improved_percentage_3_4 = [phenotype_table.Improved_WSI_Cell_Percentage_Mu_3sigma_Moderate_4];
                improved_percentage_4_4 = [phenotype_table.Improved_WSI_Cell_Percentage_Mu_3sigma_Strong_4];
                improved_percentage_5_4 = [phenotype_table.Improved_WSI_Cell_Percentage_Moments_4];
                improved_percentage_6_4 = [phenotype_table.Improved_WSI_Cell_Percentage_Moments_Tri_First_non_zero_4];
                improved_percentage_ch4  = [improved_percentage_1_4;improved_percentage_2_4;improved_percentage_3_4;improved_percentage_4_4;improved_percentage_5_4;improved_percentage_6_4];

                improved_density_1_4 = [phenotype_table.Improved_WSI_Cell_Density_Rosin_non_zero_4];
                improved_density_2_4 = [phenotype_table.Improved_WSI_Cell_Density_Mu_3sigma_4];
                improved_density_3_4 = [phenotype_table.Improved_WSI_Cell_Density_Mu_3sigma_Moderate_4];
                improved_density_4_4 = [phenotype_table.Improved_WSI_Cell_Density_Mu_3sigma_Strong_4];
                improved_density_5_4 = [phenotype_table.Improved_WSI_Cell_Density_Moments_4];
                improved_density_6_4 = [phenotype_table.Improved_WSI_Cell_Density_Moments_Tri_First_non_zero_4];
                improved_density_ch4  = [improved_density_1_4;improved_density_2_4;improved_density_3_4;improved_density_4_4;improved_density_5_4;improved_density_6_4];





                close all;
                num_methods=6;
                x_index_methods = 1:num_methods;
                bar_color_map = [0 0 0; 0 1 1; 0 0 1;lines(num_methods-3);];

                %Figures



                %Subplot based fig
                figure_improved_binary_thresholds= figure(1);

                subplot(4,4,1);
                for bar_index = 1 : num_methods
                    handleToThisBarSeries(bar_index) = bar(x_index_methods(bar_index), improved_threshold_ch1(bar_index), 'BarWidth', 0.9);
                    set(handleToThisBarSeries(bar_index),'FaceColor', bar_color_map(bar_index,:));
                    hold on;
                end
                title({'Improved: TopHat';'Threshold'},'FontSize',16);
                xlabel('Methods','FontSize',16);
                ylabel('Threshold','FontSize',16);
                grid on ;
                xticks(x_index);
                xlim([0 num_methods+1]);
                set(gca,'XTickLabel',x_index,'FontSize',12);


                subplot(4,4,2);
                for bar_index = 1 : num_methods
                    handleToThisBarSeries(bar_index) = bar(x_index_methods(bar_index), improved_density_ch1(bar_index), 'BarWidth', 0.9);
                    set(handleToThisBarSeries(bar_index),'FaceColor', bar_color_map(bar_index,:));
                    hold on;
                end
                title({'Improved: TopHat';'Positive Cell Density (#cells/mm^2)'},'FontSize',12);
                xlabel('Methods','FontSize',16);
                ylabel('Positive Cell Density','FontSize',12);
                grid on ;
                xticks(x_index);
                xlim([0 num_methods+1]);
                set(gca,'XTickLabel',x_index,'FontSize',12);


                subplot(4,4,3);
                for bar_index = 1 : num_methods
                    handleToThisBarSeries(bar_index) = bar(x_index_methods(bar_index), improved_percentage_ch1(bar_index), 'BarWidth', 0.9);
                    set(handleToThisBarSeries(bar_index),'FaceColor', bar_color_map(bar_index,:));
                    hold on;
                end
                title({'Improved: TopHat';'Positive Cell Percentage '},'FontSize',16);
                xlabel('Methods','FontSize',16);
                ylabel('Positive Cell Percentage ','FontSize',16);
                grid on ;
                xticks(x_index);
                xlim([0 num_methods+1]);
                set(gca,'XTickLabel',x_index,'FontSize',12);

                subplot(4,4,4);
                for bar_index = 1 : num_methods
                    handleToThisBarSeries(bar_index) = bar(x_index_methods(bar_index), NaN, 'BarWidth', 0.9);
                    set(handleToThisBarSeries(bar_index),'FaceColor', bar_color_map(bar_index,:));
                    hold on;
                end
                axis off
                %                 hleg=legend(legend_char_all,'FontSize',8,'Location','eastoutside');
                hleg=legend(legend_char_all,'FontSize',10);
                title(hleg, {strcat('Improved: TopHat Batch: ',num2str(batch_id,'%d'));strcat(char(strrep(slide_ID,'_',' ')),',',32,grading);strcat(kit_name,':',channel_name{1},32,'Methods')},'FontSize',12);



                subplot(4,4,5);
                for bar_index = 1 : num_methods
                    handleToThisBarSeries(bar_index) = bar(x_index_methods(bar_index), improved_threshold_ch2(bar_index), 'BarWidth', 0.9);
                    set(handleToThisBarSeries(bar_index),'FaceColor', bar_color_map(bar_index,:));
                    hold on;
                end
                title({'Improved: TopHat';'Threshold'},'FontSize',16);
                xlabel('Methods','FontSize',16);
                ylabel('Threshold','FontSize',16);
                grid on ;
                xticks(x_index);
                xlim([0 num_methods+1]);
                set(gca,'XTickLabel',x_index,'FontSize',12);

                subplot(4,4,6);
                for bar_index = 1 : num_methods
                    handleToThisBarSeries(bar_index) = bar(x_index_methods(bar_index), improved_density_ch2(bar_index), 'BarWidth', 0.9);
                    set(handleToThisBarSeries(bar_index),'FaceColor', bar_color_map(bar_index,:));
                    hold on;
                end
                title({'Improved: TopHat';'Positive Cell Density (#cells/mm^2)'},'FontSize',12);
                xlabel('Methods','FontSize',16);
                ylabel('Positive Cell Density','FontSize',12);
                grid on ;
                xticks(x_index);
                xlim([0 num_methods+1]);
                set(gca,'XTickLabel',x_index,'FontSize',12);

                subplot(4,4,7);
                for bar_index = 1 : num_methods
                    handleToThisBarSeries(bar_index) = bar(x_index_methods(bar_index), improved_percentage_ch2(bar_index), 'BarWidth', 0.9);
                    set(handleToThisBarSeries(bar_index),'FaceColor', bar_color_map(bar_index,:));
                    hold on;
                end
                title({'Improved: TopHat';'Positive Cell Percentage '},'FontSize',16);
                xlabel('Methods','FontSize',16);
                ylabel('Positive Cell Percentage ','FontSize',16);
                grid on ;
                xticks(x_index);
                xlim([0 num_methods+1]);
                set(gca,'XTickLabel',x_index,'FontSize',12);


                subplot(4,4,8);
                for bar_index = 1 : num_methods
                    handleToThisBarSeries(bar_index) = bar(x_index_methods(bar_index), NaN, 'BarWidth', 0.9);
                    set(handleToThisBarSeries(bar_index),'FaceColor', bar_color_map(bar_index,:));
                    hold on;
                end
                axis off
                %                 hleg=legend(legend_char_all,'FontSize',8,'Location','eastoutside');
                hleg=legend(legend_char_all,'FontSize',10);
                title(hleg, {strcat('Improved: TopHat Batch: ',num2str(batch_id,'%d'));strcat(char(strrep(slide_ID,'_',' ')),',',32,grading);strcat(kit_name,':',channel_name{2},32,'Methods')},'FontSize',12);



                subplot(4,4,9);
                for bar_index = 1 : num_methods
                    handleToThisBarSeries(bar_index) = bar(x_index_methods(bar_index), improved_threshold_ch3(bar_index), 'BarWidth', 0.9);
                    set(handleToThisBarSeries(bar_index),'FaceColor', bar_color_map(bar_index,:));
                    hold on;
                end
                title({'Improved: TopHat';'Threshold'},'FontSize',16);
                xlabel('Methods','FontSize',16);
                ylabel('Threshold','FontSize',16);
                grid on ;
                xticks(x_index);
                xlim([0 num_methods+1]);
                set(gca,'XTickLabel',x_index,'FontSize',12);

                subplot(4,4,10);
                for bar_index = 1 : num_methods
                    handleToThisBarSeries(bar_index) = bar(x_index_methods(bar_index), improved_density_ch3(bar_index), 'BarWidth', 0.9);
                    set(handleToThisBarSeries(bar_index),'FaceColor', bar_color_map(bar_index,:));
                    hold on;
                end
                title({'Improved: TopHat';'Positive Cell Density (#cells/mm^2)'},'FontSize',12);
                xlabel('Methods','FontSize',16);
                ylabel('Positive Cell Density','FontSize',12);
                grid on ;
                xticks(x_index);
                xlim([0 num_methods+1]);
                set(gca,'XTickLabel',x_index,'FontSize',12);

                subplot(4,4,11);
                for bar_index = 1 : num_methods
                    handleToThisBarSeries(bar_index) = bar(x_index_methods(bar_index), improved_percentage_ch3(bar_index), 'BarWidth', 0.9);
                    set(handleToThisBarSeries(bar_index),'FaceColor', bar_color_map(bar_index,:));
                    hold on;
                end
                title({'Improved: TopHat';'Positive Cell Percentage '},'FontSize',16);
                xlabel('Methods','FontSize',16);
                ylabel('Positive Cell Percentage ','FontSize',16);
                grid on ;
                xticks(x_index);
                xlim([0 num_methods+1]);
                set(gca,'XTickLabel',x_index,'FontSize',12);

                subplot(4,4,12);
                for bar_index = 1 : num_methods
                    handleToThisBarSeries(bar_index) = bar(x_index_methods(bar_index), NaN, 'BarWidth', 0.9);
                    set(handleToThisBarSeries(bar_index),'FaceColor', bar_color_map(bar_index,:));
                    hold on;
                end
                axis off
                %                 hleg=legend(legend_char_all,'FontSize',8,'Location','eastoutside');
                hleg=legend(legend_char_all,'FontSize',10);
                title(hleg, {strcat('Improved: TopHat Batch: ',num2str(batch_id,'%d'));strcat(char(strrep(slide_ID,'_',' ')),',',32,grading);strcat(kit_name,':',channel_name{3},32,'Methods')},'FontSize',12);

                subplot(4,4,13);
                for bar_index = 1 : num_methods
                    handleToThisBarSeries(bar_index) = bar(x_index_methods(bar_index), improved_threshold_ch4(bar_index), 'BarWidth', 0.9);
                    set(handleToThisBarSeries(bar_index),'FaceColor', bar_color_map(bar_index,:));
                    hold on;
                end
                title({'Improved: TopHat';'Threshold'},'FontSize',16);
                xlabel('Methods','FontSize',16);
                ylabel('Threshold','FontSize',16);
                grid on ;
                xticks(x_index);
                xlim([0 num_methods+1]);
                set(gca,'XTickLabel',x_index,'FontSize',12);

                subplot(4,4,14);
                for bar_index = 1 : num_methods
                    handleToThisBarSeries(bar_index) = bar(x_index_methods(bar_index), improved_density_ch4(bar_index), 'BarWidth', 0.9);
                    set(handleToThisBarSeries(bar_index),'FaceColor', bar_color_map(bar_index,:));
                    hold on;
                end
                title({'Improved: TopHat';'Positive Cell Density (#cells/mm^2)'},'FontSize',12);
                xlabel('Methods','FontSize',16);
                ylabel('Positive Cell Density','FontSize',12);
                grid on ;
                xticks(x_index);
                xlim([0 num_methods+1]);
                set(gca,'XTickLabel',x_index,'FontSize',12);

                subplot(4,4,15);
                for bar_index = 1 : num_methods
                    handleToThisBarSeries(bar_index) = bar(x_index_methods(bar_index), improved_percentage_ch4(bar_index), 'BarWidth', 0.9);
                    set(handleToThisBarSeries(bar_index),'FaceColor', bar_color_map(bar_index,:));
                    hold on;
                end
                title({'Improved: TopHat';'Positive Cell Percentage '},'FontSize',16);
                xlabel('Methods','FontSize',16);
                ylabel('Positive Cell Percentage ','FontSize',16);
                grid on ;
                xticks(x_index);
                xlim([0 num_methods+1]);
                set(gca,'XTickLabel',x_index,'FontSize',12);

                subplot(4,4,16);
                for bar_index = 1 : num_methods
                    handleToThisBarSeries(bar_index) = bar(x_index_methods(bar_index), NaN, 'BarWidth', 0.9);
                    set(handleToThisBarSeries(bar_index),'FaceColor', bar_color_map(bar_index,:));
                    hold on;
                end
                axis off
                %                 hleg=legend(legend_char_all,'FontSize',8,'Location','eastoutside');
                hleg=legend(legend_char_all,'FontSize',10);
                title(hleg, {strcat('Improved: TopHat Batch: ',num2str(batch_id,'%d'));strcat(char(strrep(slide_ID,'_',' ')),',',32,grading);strcat(kit_name,':',channel_name{4},32,'Methods')},'FontSize',12);

                set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
                print(figure_improved_binary_thresholds, '-djpeg',strcat(output_plot_name,'_',char(slide_ID),'_',lower(metric_type),'_improved_merged_mean_barplots.jpg'), '-r400');

                close all;
            end
            fprintf('Done..\n');
        else
            fprintf('One or all of following files do not exist\n%s\n%s\n%s\n%s\n',filename{1},filename{2},filename{3},filename{4});
        end
    end
end