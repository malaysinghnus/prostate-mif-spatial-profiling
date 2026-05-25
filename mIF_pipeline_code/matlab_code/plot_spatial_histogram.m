%Function to plot spatial features histograms for given phenotype pair
%INPUT
% path_to_qptiff: path to QPTIFF
% slideID: Slide ID
% kit_name: Name of kit
% phenotype_spatial_pair_distance_metric_temp: Phenotype pair name for plot filename
% 
%OUTPUT
%Plot are saved to disk according to path_to_qptiff

%Uses plot_histogram_and_pdf()

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function plot_spatial_histogram(path_to_qptiff,slideID, kit_name, phenotype_spatial_pair_distance_metric_temp)
    
    phenotype_1_name= phenotype_spatial_pair_distance_metric_temp.phenotype_1_name;
    phenotype_2_name=phenotype_spatial_pair_distance_metric_temp.phenotype_2_name;
    file_prefix= [path_to_qptiff slideID '_spatial_' phenotype_2_name '_from_' phenotype_1_name];
    binwidth=1;

    switch lower(kit_name)
        case {'pd-l1','pdl1'}
            kit_name_print='PDL1';
        case {'pd-1','pd1'}
            kit_name_print='PD1';
        case {'t-act','tact'}
            kit_name_print='Tact';
        otherwise
            fprintf('Kit:%s not defined\n',kit_name);
    end

    %Min
    distance_data = (phenotype_spatial_pair_distance_metric_temp.pair_distance_min)*(497.25/1e3); %Pixel to Micron at 20x
    label_x = strcat('Minimum distance', 32, phenotype_2_name, 32, 'from', 32, phenotype_1_name, '(Micron)');
    label_x= strrep(label_x,'_',' ');    
    output_fig_file_prefix = [file_prefix '_min'];
    title_plot ={strcat(strrep(strrep(slideID,'_','-'),'-20x',''),':-',kit_name_print); label_x;};
    plot_histogram_and_pdf(distance_data,label_x,title_plot,output_fig_file_prefix,binwidth);

    %Max
    distance_data = (phenotype_spatial_pair_distance_metric_temp.pair_distance_max)*(497.25/1e3); %Pixel to Micron at 20x
    label_x = strcat('Maximum distance', 32, phenotype_2_name, 32, 'from', 32, phenotype_1_name, '(Micron)');
    label_x= strrep(label_x,'_',' ');
    output_fig_file_prefix = [file_prefix '_max'];
    title_plot ={strcat(strrep(strrep(slideID,'_','-'),'-20x',''),':-',kit_name_print); label_x;};
    plot_histogram_and_pdf(distance_data,label_x,title_plot,output_fig_file_prefix,binwidth);
    
    
    
    %Mean
    distance_data = (phenotype_spatial_pair_distance_metric_temp.pair_distance_mean)*(497.25/1e3); %Pixel to Micron at 20x
    label_x = strcat('Mean distance', 32, phenotype_2_name, 32, 'from', 32, phenotype_1_name, '(Micron)');
    label_x= strrep(label_x,'_',' ');
    output_fig_file_prefix = [file_prefix '_mean'];
    title_plot ={strcat(strrep(strrep(slideID,'_','-'),'-20x',''),':-',kit_name_print); label_x;};
    plot_histogram_and_pdf(distance_data,label_x,title_plot,output_fig_file_prefix,binwidth);
    
    
    
    %Median
    distance_data = (phenotype_spatial_pair_distance_metric_temp.pair_distance_median)*(497.25/1e3); %Pixel to Micron at 20x
    label_x = strcat('Median distance', 32, phenotype_2_name, 32, 'from', 32, phenotype_1_name, '(Micron)');
    label_x= strrep(label_x,'_',' ');
    output_fig_file_prefix = [file_prefix '_median'];
    title_plot ={strcat(strrep(strrep(slideID,'_','-'),'-20x',''),':-',kit_name_print); label_x;};
    plot_histogram_and_pdf(distance_data,label_x,title_plot,output_fig_file_prefix,binwidth);
    
    
    %Mode
    distance_data = (phenotype_spatial_pair_distance_metric_temp.pair_distance_mode)*(497.25/1e3); %Pixel to Micron at 20x
    label_x = strcat('Mode distance', 32, phenotype_2_name, 32, 'from', 32, phenotype_1_name, '(Micron)');
    label_x= strrep(label_x,'_',' ');
    output_fig_file_prefix = [file_prefix '_mode'];
    title_plot ={strcat(strrep(strrep(slideID,'_','-'),'-20x',''),':-',kit_name_print); label_x;};
    plot_histogram_and_pdf(distance_data,label_x,title_plot,output_fig_file_prefix,binwidth);
    
    
    %neighbour_size
    distance_data = phenotype_spatial_pair_distance_metric_temp.pair_distance_size;
    radius_str = num2str(phenotype_spatial_pair_distance_metric_temp.radius*(497.25/1e3),'%1.2f');
    label_x = strcat('Number of ', 32, phenotype_2_name, 32, 'cells within', 32, radius_str, 32,  '(Micron) of',32, phenotype_1_name);
    label_x= strrep(label_x,'_',' ');
    output_fig_file_prefix = [file_prefix '_neighbour_count'];
    title_plot ={strcat(strrep(strrep(slideID,'_','-'),'-20x',''),':-',kit_name_print); label_x;};
    plot_histogram_and_pdf(distance_data,label_x,title_plot,output_fig_file_prefix,binwidth);
    
    

end