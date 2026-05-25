%Function to parse and plot the saved histogram data CSV and save the
%statistics for GMM
%INPUT
% histogram_data_path: path to all CSVs
%OUTPUT
% Updated file are saved in the same path
% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020


function analyse_object_detection_data_merged_thresholds(histogram_data_path)

    if(isfolder(histogram_data_path))

        %Mean
        %PDL1
        channel_name{1} = 'CD8';
        channel_name{2} = 'CD68';
        channel_name{3} = 'PDL1';
        channel_name{4} = 'panCK';

        for channel_index = 1:4
            filename{1} = strcat(histogram_data_path,'Consolidated_cell_mean_data_PDL1_',channel_name{channel_index},'_batch_1_improved_binary_merged_mean_parsed.csv');
            filename{2} = strcat(histogram_data_path,'Consolidated_cell_mean_data_PDL1_',channel_name{channel_index},'_batch_2_improved_binary_merged_mean_parsed.csv');
            filename{3} = strcat(histogram_data_path,'Consolidated_cell_mean_data_PDL1_',channel_name{channel_index},'_batch_3_improved_binary_merged_mean_parsed.csv');


            output_plot_name =  strcat(histogram_data_path,'/_plots/Plot_correlation_cell_mean_data_PDL1_',channel_name{channel_index},'_batch_all');
            analyse_object_detection_data_kit_merged_thresholds('PDL1',filename,channel_name{channel_index},output_plot_name,'Mean');
        end

        %PD1
        channel_name{1} = 'CD45RO';
        channel_name{2} = 'PD1';
        channel_name{3} = 'CD3';
        channel_name{4} = 'panCK';
        for channel_index = 1:4
            filename{1} = strcat(histogram_data_path,'Consolidated_cell_mean_data_PD1_',channel_name{channel_index},'_batch_1_improved_binary_merged_mean_parsed.csv');
            filename{2} = strcat(histogram_data_path,'Consolidated_cell_mean_data_PD1_',channel_name{channel_index},'_batch_2_improved_binary_merged_mean_parsed.csv');
            filename{3} = strcat(histogram_data_path,'Consolidated_cell_mean_data_PD1_',channel_name{channel_index},'_batch_3_improved_binary_merged_mean_parsed.csv');


            output_plot_name =  strcat(histogram_data_path,'/_plots/Plot_correlation_cell_mean_data_PD1_',channel_name{channel_index},'_batch_all');
            analyse_object_detection_data_kit_merged_thresholds('PD1',filename,channel_name{channel_index},output_plot_name,'Mean');
        end


        %Tact
        channel_name{1} = 'Ki67';
        channel_name{2} = 'GranzymeB';
        channel_name{3} = 'CD3';
        channel_name{4} = 'panCK';

        for channel_index = 1:4
            filename{1} = strcat(histogram_data_path,'Consolidated_cell_mean_data_Tact_',channel_name{channel_index},'_batch_1_improved_binary_merged_mean_parsed.csv');
            filename{2} = strcat(histogram_data_path,'Consolidated_cell_mean_data_Tact_',channel_name{channel_index},'_batch_2_improved_binary_merged_mean_parsed.csv');
            filename{3} = strcat(histogram_data_path,'Consolidated_cell_mean_data_Tact_',channel_name{channel_index},'_batch_3_improved_binary_merged_mean_parsed.csv');


            output_plot_name =  strcat(histogram_data_path,'/_plots/Plot_correlation_cell_mean_data_PD1_',channel_name{channel_index},'_batch_all');
            analyse_object_detection_data_kit_merged_thresholds('PD1',filename,channel_name{channel_index},output_plot_name,'Mean');
        end

    end
end