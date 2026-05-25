%Function to parse the saved histogram data CSV and save the statistics
%binary thresholds
%INPUT
%kit_name: Name of the kit
% filename: path to all CSV for this kit and batch
% channel_name: channel name
% output_plot_name: output plot name
% metric_type: mean/median/entropy

%OUTPUT
% Updated file are saved in the same path
% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function analyse_object_detection_data_kit_merged_thresholds(kit_name,filename,channel_name,output_plot_name,metric_type)

    %Read CSV
    %Consolidate into one table
    %Plot from table

    if(and(and(isfile(filename{1}),isfile(filename{2})),isfile(filename{3}))) % Check if the CSV's exist

        fprintf('All Batches and Kit:%s, Channel: %s\n',kit_name,channel_name);
        for index = 1:3
            fprintf('Batch: %d, File:\n%s\n%s\n',index,filename{index});
        end

        fprintf('The following files exists...\n\n%s\n%s\n%s\n',filename{1},filename{2},filename{3});
        fprintf('Parsing and Plotting..\n');

        table_1 = readtable(filename{1},'PreserveVariableNames',true);
        table_2 = readtable(filename{2},'PreserveVariableNames',true);
        table_3 = readtable(filename{3},'PreserveVariableNames',true);



        if(and(and(height(table_1)>0, height(table_2)>0), height(table_3)>0))


            phenotype_table = [table_1;table_2;table_3];
            
            phenotype_table = sortrows(phenotype_table,'Grading','ascend');

            tt_all=phenotype_table.Properties.VariableNames';
            clear legend_char;
            x_index = 1:6;

            legend_char_all{1} = 'Rosin (Non Zero)';
            legend_char_all{2} = '\mu + 3\sigma';
            legend_char_all{3} = '\mu + 3\sigma Moderate';
            legend_char_all{4} = '\mu + 3\sigma Strong';
            legend_char_all{5} = 'Moments';
            legend_char_all{6} = 'Moments Tri First (Non Zero)';

            close all;



            %Improved data
            improved_threshold_1  = [phenotype_table.Improved_WSI_Cell_Rosin_non_zero];
            improved_threshold_2  = [phenotype_table.Improved_WSI_Cell_Mu_3sigma];
            improved_threshold_3  = [phenotype_table.Improved_WSI_Cell_Mu_3sigma_Moderate];
            improved_threshold_4  = [phenotype_table.Improved_WSI_Cell_Mu_3sigma_Strong];
            improved_threshold_5  = [phenotype_table.Improved_WSI_Cell_Moments];
            improved_threshold_6  = [phenotype_table.Improved_WSI_Cell_Moments_Tri_First_non_zero];
            
%             improved_percentage_1  = [phenotype_table.Improved_WSI_Cell_Percentage_Rosin_non_zero];
%             improved_percentage_2  = [phenotype_table.Improved_WSI_Cell_Percentage_Mu_3sigma];
%             improved_percentage_3  = [phenotype_table.Improved_WSI_Cell_Percentage_Mu_3sigma_Moderate];
%             improved_percentage_4  = [phenotype_table.Improved_WSI_Cell_Percentage_Mu_3sigma_Strong];
%             improved_percentage_5  = [phenotype_table.Improved_WSI_Cell_Percentage_Moments];
%             improved_percentage_6  = [phenotype_table.Improved_WSI_Cell_Percentage_Moments_Tri_First_non_zero];
            

            improved_density_1  = [phenotype_table.Improved_WSI_Cell_Density_Rosin_non_zero];
            improved_density_2  = [phenotype_table.Improved_WSI_Cell_Density_Mu_3sigma];
            improved_density_3  = [phenotype_table.Improved_WSI_Cell_Density_Mu_3sigma_Moderate];
            improved_density_4  = [phenotype_table.Improved_WSI_Cell_Density_Mu_3sigma_Strong];
            improved_density_5  = [phenotype_table.Improved_WSI_Cell_Density_Moments];
            improved_density_6  = [phenotype_table.Improved_WSI_Cell_Density_Moments_Tri_First_non_zero];
            
            filename_scatter_plot  = strcat(output_plot_name,'_Threshold_rosin_non_zero_vs_mu_sigma');
            analyse_correlation(improved_threshold_1,improved_threshold_2,strcat('Threshold',32,legend_char_all{1}), legend_char_all{2}, filename_scatter_plot,false);
            
            filename_scatter_plot  = strcat(output_plot_name,'_Threshold_rosin_non_zero_vs_mu_sigma_moderate');
            analyse_correlation(improved_threshold_1,improved_threshold_3,strcat('Threshold',32,legend_char_all{1}), legend_char_all{3}, filename_scatter_plot,false);
            
            filename_scatter_plot  = strcat(output_plot_name,'_Threshold_rosin_non_zero_vs_mu_sigma_strong');
            analyse_correlation(improved_threshold_1,improved_threshold_4,strcat('Threshold',32,legend_char_all{1}), legend_char_all{4}, filename_scatter_plot,false);
            
            
            filename_scatter_plot  = strcat(output_plot_name,'_Threshold_rosin_non_zero_vs_moments');
            analyse_correlation(improved_threshold_1,improved_threshold_5,strcat('Threshold',32,legend_char_all{1}), legend_char_all{5}, filename_scatter_plot,false);
            
            filename_scatter_plot  = strcat(output_plot_name,'_Threshold_rosin_non_zero_vs_moments_tri_first_non_zero');
            analyse_correlation(improved_threshold_1,improved_threshold_6,strcat('Threshold',32,legend_char_all{1}), legend_char_all{6}, filename_scatter_plot,false);
            
            
            filename_scatter_plot  = strcat(output_plot_name,'_Cell_Density_rosin_non_zero_vs_mu_sigma');
            analyse_correlation(improved_density_1,improved_density_2,strcat('Cell Density',32,legend_char_all{1}), legend_char_all{2}, filename_scatter_plot,false);
            
            filename_scatter_plot  = strcat(output_plot_name,'_Cell_Density_rosin_non_zero_vs_mu_sigma_moderate');
            analyse_correlation(improved_density_1,improved_density_3,strcat('Cell Density',32,legend_char_all{1}), legend_char_all{3}, filename_scatter_plot,false);
            
            filename_scatter_plot  = strcat(output_plot_name,'_Cell_Density_rosin_non_zero_vs_mu_sigma_strong');
            analyse_correlation(improved_density_1,improved_density_4,strcat('Cell Density',32,legend_char_all{1}), legend_char_all{4}, filename_scatter_plot,false);
            
            
            filename_scatter_plot  = strcat(output_plot_name,'_Cell_Density_rosin_non_zero_vs_moments');
            analyse_correlation(improved_density_1,improved_density_5,strcat('Cell Density',32,legend_char_all{1}), legend_char_all{5}, filename_scatter_plot,false);
            
            filename_scatter_plot  = strcat(output_plot_name,'_Cell_Density_rosin_non_zero_vs_moments_tri_first_non_zero');
            analyse_correlation(improved_density_1,improved_density_6,strcat('Cell Density',32,legend_char_all{1}), legend_char_all{6}, filename_scatter_plot,false);            
            close all;            
        end
        fprintf('Done..\n');
    else
        fprintf('One or all of following files do not exist\n%s\n%s\n%s\n',filename{1},filename{2},filename{3});
    end
end