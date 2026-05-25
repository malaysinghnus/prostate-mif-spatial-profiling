%Function to parse and plot the saved histogram data CSV and save the
%statistics for GMM
%INPUT
% histogram_data_path: path to all CSVs
%OUTPUT
% Updated file are saved in the same path
% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020


function parse_plot_object_detection_data_GMM(histogram_data_path)

    if(isfolder(histogram_data_path))
        for batch_id =1:3
            %Mean
            %PDL1
            filename{1} = strcat(histogram_data_path,'Consolidated_cell_top_pixel_data_PDL1_CD8_batch_',num2str(batch_id,'%d'),'_mean_parsed.csv');
            filename{2} = strcat(histogram_data_path,'Consolidated_cell_top_pixel_data_PDL1_CD68_batch_',num2str(batch_id,'%d'),'_mean_parsed.csv');
            filename{3} = strcat(histogram_data_path,'Consolidated_cell_top_pixel_data_PDL1_PDL1_batch_',num2str(batch_id,'%d'),'_mean_parsed.csv');
            filename{4} = strcat(histogram_data_path,'Consolidated_cell_top_pixel_data_PDL1_panCK_batch_',num2str(batch_id,'%d'),'_mean_parsed.csv');
            channel_name{1} = 'CD8';
            channel_name{2} = 'CD68';
            channel_name{3} = 'PDL1';
            channel_name{4} = 'panCK';
            output_plot_name =  strcat(histogram_data_path,'GMM_mean_Consolidated_cell_top_pixel_data_PDL1_batch_',num2str(batch_id,'%d'));
            parse_plot_object_detection_data_kit_GMM(batch_id,'PDL1',filename,channel_name,output_plot_name,'Mean');
            
            
            
            %PD1
            filename{1} = strcat(histogram_data_path,'Consolidated_cell_top_pixel_data_PD1_CD45RO_batch_',num2str(batch_id,'%d'),'_mean_parsed.csv');
            filename{2} = strcat(histogram_data_path,'Consolidated_cell_top_pixel_data_PD1_PD1_batch_',num2str(batch_id,'%d'),'_mean_parsed.csv');
            filename{3} = strcat(histogram_data_path,'Consolidated_cell_top_pixel_data_PD1_CD3_batch_',num2str(batch_id,'%d'),'_mean_parsed.csv');
            filename{4} = strcat(histogram_data_path,'Consolidated_cell_top_pixel_data_PD1_panCK_batch_',num2str(batch_id,'%d'),'_mean_parsed.csv');
            channel_name{1} = 'CD45RO';
            channel_name{2} = 'PD1';
            channel_name{3} = 'CD3';
            channel_name{4} = 'panCK';
            output_plot_name =  strcat(histogram_data_path,'GMM_mean_Consolidated_cell_top_pixel_data_PD1_batch_',num2str(batch_id,'%d'));
            parse_plot_object_detection_data_kit_GMM(batch_id,'PD1',filename,channel_name,output_plot_name,'Mean');

            %Tact
            filename{1} = strcat(histogram_data_path,'Consolidated_cell_top_pixel_data_Tact_Ki67_batch_',num2str(batch_id,'%d'),'_mean_parsed.csv');
            filename{2} = strcat(histogram_data_path,'Consolidated_cell_top_pixel_data_Tact_GranzymeB_batch_',num2str(batch_id,'%d'),'_mean_parsed.csv');
            filename{3} = strcat(histogram_data_path,'Consolidated_cell_top_pixel_data_Tact_CD3_batch_',num2str(batch_id,'%d'),'_mean_parsed.csv');
            filename{4} = strcat(histogram_data_path,'Consolidated_cell_top_pixel_data_Tact_panCK_batch_',num2str(batch_id,'%d'),'_mean_parsed.csv');
            channel_name{1} = 'Ki67';
            channel_name{2} = 'GranzymeB';
            channel_name{3} = 'CD3';
            channel_name{4} = 'panCK';
            output_plot_name =  strcat(histogram_data_path,'GMM_mean_Consolidated_cell_top_pixel_data_Tact_batch_',num2str(batch_id,'%d'));
            parse_plot_object_detection_data_kit_GMM(batch_id,'Tact',filename,channel_name,output_plot_name,'Mean');



            %Median
            %PDL1
            filename{1} = strcat(histogram_data_path,'Consolidated_cell_top_pixel_data_PDL1_CD8_batch_',num2str(batch_id,'%d'),'_median_parsed.csv');
            filename{2} = strcat(histogram_data_path,'Consolidated_cell_top_pixel_data_PDL1_CD68_batch_',num2str(batch_id,'%d'),'_median_parsed.csv');
            filename{3} = strcat(histogram_data_path,'Consolidated_cell_top_pixel_data_PDL1_PDL1_batch_',num2str(batch_id,'%d'),'_median_parsed.csv');
            filename{4} = strcat(histogram_data_path,'Consolidated_cell_top_pixel_data_PDL1_panCK_batch_',num2str(batch_id,'%d'),'_median_parsed.csv');
            channel_name{1} = 'CD8';
            channel_name{2} = 'CD68';
            channel_name{3} = 'PDL1';
            channel_name{4} = 'panCK';
            output_plot_name =  strcat(histogram_data_path,'GMM_median_Consolidated_cell_top_pixel_data_PDL1_batch_',num2str(batch_id,'%d'));
            parse_plot_object_detection_data_kit_GMM(batch_id,'PDL1',filename,channel_name,output_plot_name,'Median');

            %PD1
            filename{1} = strcat(histogram_data_path,'Consolidated_cell_top_pixel_data_PD1_CD45RO_batch_',num2str(batch_id,'%d'),'_median_parsed.csv');
            filename{2} = strcat(histogram_data_path,'Consolidated_cell_top_pixel_data_PD1_PD1_batch_',num2str(batch_id,'%d'),'_median_parsed.csv');
            filename{3} = strcat(histogram_data_path,'Consolidated_cell_top_pixel_data_PD1_CD3_batch_',num2str(batch_id,'%d'),'_median_parsed.csv');
            filename{4} = strcat(histogram_data_path,'Consolidated_cell_top_pixel_data_PD1_panCK_batch_',num2str(batch_id,'%d'),'_median_parsed.csv');
            channel_name{1} = 'CD45RO';
            channel_name{2} = 'PD1';
            channel_name{3} = 'CD3';
            channel_name{4} = 'panCK';
            output_plot_name =  strcat(histogram_data_path,'GMM_median_Consolidated_cell_top_pixel_data_PD1_batch_',num2str(batch_id,'%d'));
            parse_plot_object_detection_data_kit_GMM(batch_id,'PD1',filename,channel_name,output_plot_name,'Median');

            %Tact
            filename{1} = strcat(histogram_data_path,'Consolidated_cell_top_pixel_data_Tact_Ki67_batch_',num2str(batch_id,'%d'),'_median_parsed.csv');
            filename{2} = strcat(histogram_data_path,'Consolidated_cell_top_pixel_data_Tact_GranzymeB_batch_',num2str(batch_id,'%d'),'_median_parsed.csv');
            filename{3} = strcat(histogram_data_path,'Consolidated_cell_top_pixel_data_Tact_CD3_batch_',num2str(batch_id,'%d'),'_median_parsed.csv');
            filename{4} = strcat(histogram_data_path,'Consolidated_cell_top_pixel_data_Tact_panCK_batch_',num2str(batch_id,'%d'),'_median_parsed.csv');
            channel_name{1} = 'Ki67';
            channel_name{2} = 'GranzymeB';
            channel_name{3} = 'CD3';
            channel_name{4} = 'panCK';
            output_plot_name =  strcat(histogram_data_path,'GMM_median_Consolidated_cell_top_pixel_data_Tact_batch_',num2str(batch_id,'%d'));
            parse_plot_object_detection_data_kit_GMM(batch_id,'Tact',filename,channel_name,output_plot_name,'Median');




            %Entropy
            %PDL1
            filename{1} = strcat(histogram_data_path,'Consolidated_cell_top_pixel_data_PDL1_CD8_batch_',num2str(batch_id,'%d'),'_entropy_parsed.csv');
            filename{2} = strcat(histogram_data_path,'Consolidated_cell_top_pixel_data_PDL1_CD68_batch_',num2str(batch_id,'%d'),'_entropy_parsed.csv');
            filename{3} = strcat(histogram_data_path,'Consolidated_cell_top_pixel_data_PDL1_PDL1_batch_',num2str(batch_id,'%d'),'_entropy_parsed.csv');
            filename{4} = strcat(histogram_data_path,'Consolidated_cell_top_pixel_data_PDL1_panCK_batch_',num2str(batch_id,'%d'),'_entropy_parsed.csv');
            channel_name{1} = 'CD8';
            channel_name{2} = 'CD68';
            channel_name{3} = 'PDL1';
            channel_name{4} = 'panCK';
            output_plot_name =  strcat(histogram_data_path,'GMM_entropy_Consolidated_cell_top_pixel_data_PDL1_batch_',num2str(batch_id,'%d'));
            parse_plot_object_detection_data_kit_GMM(batch_id,'PDL1',filename,channel_name,output_plot_name,'Entropy');

            %PD1
            filename{1} = strcat(histogram_data_path,'Consolidated_cell_top_pixel_data_PD1_CD45RO_batch_',num2str(batch_id,'%d'),'_entropy_parsed.csv');
            filename{2} = strcat(histogram_data_path,'Consolidated_cell_top_pixel_data_PD1_PD1_batch_',num2str(batch_id,'%d'),'_entropy_parsed.csv');
            filename{3} = strcat(histogram_data_path,'Consolidated_cell_top_pixel_data_PD1_CD3_batch_',num2str(batch_id,'%d'),'_entropy_parsed.csv');
            filename{4} = strcat(histogram_data_path,'Consolidated_cell_top_pixel_data_PD1_panCK_batch_',num2str(batch_id,'%d'),'_entropy_parsed.csv');
            channel_name{1} = 'CD45RO';
            channel_name{2} = 'PD1';
            channel_name{3} = 'CD3';
            channel_name{4} = 'panCK';
            output_plot_name =  strcat(histogram_data_path,'GMM_entropy_Consolidated_cell_top_pixel_data_PD1_batch_',num2str(batch_id,'%d'));
            parse_plot_object_detection_data_kit_GMM(batch_id,'PD1',filename,channel_name,output_plot_name,'Entropy');

            %Tact
            filename{1} = strcat(histogram_data_path,'Consolidated_cell_top_pixel_data_Tact_Ki67_batch_',num2str(batch_id,'%d'),'_entropy_parsed.csv');
            filename{2} = strcat(histogram_data_path,'Consolidated_cell_top_pixel_data_Tact_GranzymeB_batch_',num2str(batch_id,'%d'),'_entropy_parsed.csv');
            filename{3} = strcat(histogram_data_path,'Consolidated_cell_top_pixel_data_Tact_CD3_batch_',num2str(batch_id,'%d'),'_entropy_parsed.csv');
            filename{4} = strcat(histogram_data_path,'Consolidated_cell_top_pixel_data_Tact_panCK_batch_',num2str(batch_id,'%d'),'_entropy_parsed.csv');
            channel_name{1} = 'Ki67';
            channel_name{2} = 'GranzymeB';
            channel_name{3} = 'CD3';
            channel_name{4} = 'panCK';
            output_plot_name =  strcat(histogram_data_path,'GMM_entropy_Consolidated_cell_top_pixel_data_Tact_batch_',num2str(batch_id,'%d'));
            parse_plot_object_detection_data_kit_GMM(batch_id,'Tact',filename,channel_name,output_plot_name,'Entropy');


        end
    end
end