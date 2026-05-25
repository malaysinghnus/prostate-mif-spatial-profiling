%Script to parse and plot dbscan clustering metrics for visualization
%according to patient grading

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

clear all;close all;clc;
tStart_all =tic;

%

tStart_parse=tic;
folder_path = 'D:\codes\Multiplex_Ultivue\20200921_dbscan_data\';
filename_slide ='D:\codes\Multiplex_Ultivue\_docs\Slide_ID_with_date_batch_1_3.csv'; %Permanent link batch 1 to 3

phenotype_table_slide = readtable(filename_slide,'PreserveVariableNames',true);
csv_file_list = dir([folder_path '*.csv']);
csv_file_grading_list = [];
grading_list=[];
uniq_phen_name_list=[];

for index = 1:length(csv_file_list)
    csv_file_name =  strcat(folder_path, csv_file_list(index).name);
    if(isfile(csv_file_name))
        slideID = extractBefore(csv_file_list(index).name,'_S');
        Grading=find_grading(phenotype_table_slide,slideID);
        csv_file_grading_list = [csv_file_grading_list;string(Grading)];
        phen_name = string(extractBefore(extractAfter(csv_file_name,'_dbscan_plot_'),'_metrics'));
        if(contains(csv_file_name,'PDL1'))
            kit_name = 'pd-l1';
            uniq_phen_name = strcat('PDL1_',phen_name);
        end
        if(contains(csv_file_name,'PD1'))
            kit_name = 'pd-1';
            uniq_phen_name = strcat('PD1_',phen_name);
        end
        if(contains(csv_file_name,'Tact'))
            kit_name = 't-act';
            uniq_phen_name = strcat('Tact_',phen_name);
        end
        
        uniq_phen_name_list = [string(uniq_phen_name);uniq_phen_name_list];
        grading_list= [string(Grading);grading_list];
        
        %         fprintf('File %s,\nslideID %s, Grading %s, Kit: %s, Phenotype: %s\n',csv_file_name, slideID,Grading,kit_name,phen_name);
        
        %         dbscan_metric = readtable(csv_file_name,'PreserveVariableNames',true);
        %         fprintf('Parsing CSV...\n');
        %         fprintf('Done.\n');
    end
end
uniq_phen_name_list = unique(uniq_phen_name_list);

grading_list = unique(grading_list);

[grading_colors,~]=colorGradient([0 1 1 ],[0 0 1],length(grading_list)-2);
grading_colors = [0 1 0 ; grading_colors;[1 0 0]]; %Adding Green as top most color and Red as the bottom color



tEnd_parse=toc(tStart_parse);
fprintf('Time taken to parse %d hours %d minutes and %2.2f seconds \n', floor(tEnd_parse/3600),floor(rem(tEnd_parse,3600)/60), rem(tEnd_parse,60));


tStart_plot =tic;

for phen_index=1:length(uniq_phen_name_list)
    full_phen=  uniq_phen_name_list(phen_index);
    phen_name = extractAfter(full_phen,'_');    
    kit_name_print = extractBefore(full_phen,'_');
    phen_name_str = strcat(kit_name_print,'_20x_dbscan_plot_',phen_name,'_metrics');
    
    output_folder =    strcat('C:\Users\malays\Desktop\temp_dbscan_plot_',kit_name_print,'\');
    if(~isfolder(output_folder))
        mkdir(output_folder);
    end
    if(contains(phen_name,'DAPI'))
        xlim_val = [0 310];
    else 
        xlim_val  = [0 1010];
    end
    
    
    
    output_plot_noise_file_name = strcat(output_folder,'Consolidated_Dbscan_plot_',phen_name ,  '_metrics_noise_fraction.jpg');
    close all;
        
    clear legend_char
    fig_noise = figure(1);
    
    
    legend_index=1;
    
    for grading_index  =1:length(grading_list)
        grading = string(grading_list(grading_index));
        
        for idx = 1:length(csv_file_list)
            csv_file_name =  strcat(folder_path, csv_file_list(idx).name);
            
            if(and(contains(csv_file_name,phen_name_str),  (grading ==     string(csv_file_grading_list(idx)))))
                
                slideID = string(extractBefore(csv_file_list(idx).name,'_S'));
                fprintf('Reading: %s\n',csv_file_name);
                DBScan_metric_table = readtable(csv_file_name,'PreserveVariableNames',true);
                noise_fraction = [DBScan_metric_table.Noise_Fraction];
                x_epsilon = [DBScan_metric_table.Epsilon];
                plot(x_epsilon,noise_fraction,'-o','Color',grading_colors(grading_index,:),'LineWidth',1,'MarkerSize',1); hold on; %Color according to grade
                legend_char{legend_index}=strrep(strcat(char(grading),32,char(slideID)),'_',' ');
                legend_index= legend_index+1;
                
            end
        end
    end
    title({strcat('DBSCAN Clustering',32,char(kit_name_print));strrep(phen_name,'_',' ')});
    ylabel('Noise Fraction');
    xlabel('Epsilon for DBScan');
    grid on;
    legend(legend_char,'Location','southoutside','FontSize',10,'NumColumns',5);
    xlim(xlim_val);
    set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
    print(fig_noise, '-djpeg',output_plot_noise_file_name, '-r400');
    
    output_plot_num_clusters_file_name = strcat(output_folder,'Consolidated_Dbscan_plot_',phen_name ,  '_metrics_num_clusters.jpg');
    
  
  fig_num_cluster   = figure(2);
    
    
    for grading_index  =1:length(grading_list)
        grading = string(grading_list(grading_index));
        
        for idx = 1:length(csv_file_list)
            csv_file_name =  strcat(folder_path, csv_file_list(idx).name);
            
            if(and(contains(csv_file_name,phen_name_str),  (grading ==     string(csv_file_grading_list(idx)))))
                
                slideID = string(extractBefore(csv_file_list(idx).name,'_S'));
                fprintf('Reading: %s\n',csv_file_name);
                DBScan_metric_table = readtable(csv_file_name,'PreserveVariableNames',true);
                num_cluster = [DBScan_metric_table.Num_Clusters];
                x_epsilon = [DBScan_metric_table.Epsilon];
                plot(x_epsilon,num_cluster,'-o','Color',grading_colors(grading_index,:),'LineWidth',1,'MarkerSize',1); hold on; %Color according to grade
            end
        end
    end
    title({strcat('DBSCAN Clustering',32,char(kit_name_print));strrep(phen_name,'_',' ')});
    ylabel('Number of Clusters');
    xlabel('Epsilon for DBScan');
    grid on;
    legend(legend_char,'Location','southoutside','FontSize',10,'NumColumns',5);
    xlim(xlim_val);
    set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
    print(fig_num_cluster , '-djpeg',output_plot_num_clusters_file_name, '-r400');
    
    
    
    
    output_plot_mean_cluster_size_file_name = strcat(output_folder,'Consolidated_Dbscan_plot_',phen_name ,  '_metrics_mean_cluster_size.jpg');   

    fig_mean_cluster   = figure(3);
    
    
    
    
    for grading_index  =1:length(grading_list)
        grading = string(grading_list(grading_index));
        
        for idx = 1:length(csv_file_list)
            csv_file_name =  strcat(folder_path, csv_file_list(idx).name);
            
            if(and(contains(csv_file_name,phen_name_str),  (grading ==     string(csv_file_grading_list(idx)))))
                
                slideID = string(extractBefore(csv_file_list(idx).name,'_S'));
                fprintf('Reading: %s\n',csv_file_name);
                DBScan_metric_table = readtable(csv_file_name,'PreserveVariableNames',true);
                mean_cluster_size = [DBScan_metric_table.Mean_Cluster_Size];
                x_epsilon = [DBScan_metric_table.Epsilon];
                plot(x_epsilon,mean_cluster_size,'-o','Color',grading_colors(grading_index,:),'LineWidth',1,'MarkerSize',1); hold on; %Color according to grade
            end
        end
    end
    title({strcat('DBSCAN Clustering',32,char(kit_name_print));strrep(phen_name,'_',' ')});
    ylabel('Mean Cluster Size');
    xlabel('Epsilon for DBScan');
    grid on;
    legend(legend_char,'Location','southoutside','FontSize',10,'NumColumns',5);
    xlim(xlim_val);
    set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
    print(fig_mean_cluster, '-djpeg',output_plot_mean_cluster_size_file_name, '-r400');
    
    
    
    output_plot_log_mean_cluster_size_file_name = strcat(output_folder,'Consolidated_Dbscan_plot_',phen_name ,  '_metrics_log_mean_cluster_size.jpg');   

    fig_log_mean_cluster   = figure(4);
    
    
    
    
    for grading_index  =1:length(grading_list)
        grading = string(grading_list(grading_index));
        
        for idx = 1:length(csv_file_list)
            csv_file_name =  strcat(folder_path, csv_file_list(idx).name);
            
            if(and(contains(csv_file_name,phen_name_str),  (grading ==     string(csv_file_grading_list(idx)))))
                
                slideID = string(extractBefore(csv_file_list(idx).name,'_S'));
                fprintf('Reading: %s\n',csv_file_name);
                DBScan_metric_table = readtable(csv_file_name,'PreserveVariableNames',true);
                log_mean_cluster_size = log([DBScan_metric_table.Mean_Cluster_Size]);
                x_epsilon = [DBScan_metric_table.Epsilon];
                plot(x_epsilon,log_mean_cluster_size,'-o','Color',grading_colors(grading_index,:),'LineWidth',1,'MarkerSize',1); hold on; %Color according to grade
            end
        end
    end
    title({strcat('DBSCAN Clustering',32,char(kit_name_print));strrep(phen_name,'_',' ')});
    ylabel('Log (Mean Cluster Size)');
    xlabel('Epsilon for DBScan');
    grid on;
    legend(legend_char,'Location','southoutside','FontSize',10,'NumColumns',5);
    xlim(xlim_val);
    set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
    print(fig_log_mean_cluster, '-djpeg',output_plot_log_mean_cluster_size_file_name, '-r400');
    
    
    
    close all;
    
end

tEnd_plot=toc(tStart_plot);
fprintf('Time taken to plot %d hours %d minutes and %2.2f seconds \n', floor(tEnd_plot/3600),floor(rem(tEnd_plot,3600)/60), rem(tEnd_plot,60));

