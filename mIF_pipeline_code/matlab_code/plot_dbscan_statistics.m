% Function to plot dbscan statistics
% INPUT
% X: Centroid data i.e. (x,y) coordinate list
% path_to_qptiff: Path to qptiff
% slideID: Slide ID
% phen_name: Phenotype name 
% nuclei_count: Nuclei Count in this phenotype
% OUTPUT
% All the plots are saved according to path_to_qptiff

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function plot_dbscan_statistics(X,path_to_qptiff,slideID,phen_name,nuclei_count)

    eps_list = find_epslion_list (path_to_qptiff,phen_name);
    if(~isempty(eps_list))
        dbscan_metric_names =["Epsilon","Num_Clusters","Noise_Fraction","Mean_Cluster_Size"];
        DBScan_metric_table = cell2table(cell(0,length(dbscan_metric_names)), 'VariableNames', dbscan_metric_names);

        for epsilon=eps_list

            if(epsilon>0.5)
                print_eps = num2str(epsilon,'%d');
                fprintf('DBSCAN\nEpsilon: %d, Channel: %s, Num:%d\n',epsilon, phen_name,nuclei_count);
            else
                print_eps = num2str(epsilon,'%1.2f');
                fprintf('DBSCAN\nEpsilon: %1.2f, Channel: %s, Num:%d\n',epsilon, phen_name,nuclei_count);
            end
            print_eps=strrep(strcat('_',print_eps),'.','_');

            input_mat_dbscan_name =  [path_to_qptiff  slideID '_dbscan_plot_',phen_name  print_eps '.mat'];
            load(input_mat_dbscan_name,'idx_dbscan');

            [num_clusters,noise_fraction,mean_cluster_size,cluster_size_list,legend_char] = compute_clustering_metric(idx_dbscan);
            save(input_mat_dbscan_name,'idx_dbscan','num_clusters','noise_fraction','mean_cluster_size','cluster_size_list','legend_char','-v7.3');


            row_metric{1}= epsilon;
            row_metric{2}= num_clusters;
            row_metric{3}=noise_fraction;
            row_metric{4}=mean_cluster_size;
            clear temp_table
            temp_table =cell2table(row_metric,'VariableNames',dbscan_metric_names);
            DBScan_metric_table = [DBScan_metric_table;temp_table];
            
            if(num_clusters>0)
                if(length(cluster_size_list)==1)
                    cluster_color_map = [1 0 0];  % Red for single cluster with no noise.
                else
                    cluster_color_map = [0 0 0 ; jet(num_clusters)];  % Black and then jet
                end                
            else
                cluster_color_map = [0 0 0 ];  % Black
            end

            marker_size=10;

            figure1 = figure(1);

            ax = axes();
            % Create the plot
            h=gscatter(X(:,1),X(:,2),idx_dbscan,cluster_color_map);
            set(gca,'YDir','reverse');

            if(epsilon>0.5)
                title({strcat('DBSCAN Clustering, Epsilon:',num2str(epsilon,'%d'));...
                    strcat('#Nuclei:',num2str(nuclei_count,'%d,'),32,'#Clusters:',num2str(num_clusters,'%d,'),32,'Noise fraction:',num2str(noise_fraction,'%1.2f,'),32,'Mean Cluster Size:',num2str(mean_cluster_size,'%1.2f'));...
                    strrep(phen_name,'_',' ')});
            else
                title({strcat('DBSCAN Clustering, Epsilon:',num2str(epsilon,'%1.2f'));...
                    strcat('#Nuclei:',num2str(nuclei_count,'%d,'),32,'#Clusters:',num2str(num_clusters,'%d,'),32,'Noise fraction:',num2str(noise_fraction,'%1.2f,'),32,'Mean Cluster Size:',num2str(mean_cluster_size,'%1.2f'));...
                    strrep(phen_name,'_',' ')});
            end
            daspect([1 1 1 ]); %Maintain aspect ratio in X Y Z axes
            if(num_clusters>0)
                if(num_clusters>100)
                    if(num_clusters>1000)
                        legend(legend_char,'Location','eastoutside','FontSize',6,'NumColumns',10);
                    else
                        legend(legend_char,'Location','eastoutside','FontSize',8,'NumColumns',8);
                    end
                else
                    legend(legend_char,'Location','eastoutside','FontSize',10,'NumColumns',4);
                end
            else
                legend(legend_char,'FontSize',10);
            end
            % copy the objects
            hCopy = copyobj(h, ax);
            % replace coordinates with NaN
            set(hCopy,'XData', NaN', 'YData', NaN)
            %Set Marker Size
            if(num_clusters>1)
                for legend_idx = 1:length(legend_char)
                    hCopy(legend_idx).MarkerSize = marker_size;
                end
            end
            
            if(length(cluster_size_list)==1)
                hCopy(1).MarkerSize = marker_size;
            end
            
            if(length(cluster_size_list)==2)
                hCopy(1).MarkerSize = marker_size;
                hCopy(2).MarkerSize = marker_size;
            end
            
            legend(hCopy) % Create legend using copied objects
            %         Enlarge figure to full screen.
            set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.

            output_fig_file_name = [path_to_qptiff  slideID '_dbscan_plot_',phen_name  print_eps '.jpg'];
            print(figure1, '-djpeg',output_fig_file_name, '-r400');



            close all;
        end
        
        
        DBScan_metric_table=sortrows(DBScan_metric_table,'Epsilon','ascend');
        output_csv_file_name =  [path_to_qptiff  slideID '_dbscan_plot_',phen_name   '_metrics.csv'];
        writetable(DBScan_metric_table, output_csv_file_name);

        fig_cluster = figure(2);
        x_index = [DBScan_metric_table.Epsilon];
        num_cluster = [DBScan_metric_table.Num_Clusters];
        plot(x_index,num_cluster,'-ko','LineWidth',1,'MarkerSize',2); hold on; %Black
%         title(strcat('DBSCAN Clustering, #Nuclei:',num2str(nuclei_count,'%d'),32,',',strrep(phen_name,'_',' ')));
        title({strcat('DBSCAN Clustering, #Nuclei:',num2str(nuclei_count,'%d'));strrep(phen_name,'_',' ')});
        ylabel('Number of Clusters');
        xlabel('Epsilon for DBScan');
        grid on;
        output_jpg_name = [path_to_qptiff  slideID '_dbscan_plot_',phen_name   '_metrics_num_clusters.jpg'];
        print(fig_cluster, '-djpeg',output_jpg_name, '-r400');

        fig_noise = figure(3);
        noise_fraction = [DBScan_metric_table.Noise_Fraction];
        plot(x_index,noise_fraction,'-ko','LineWidth',1,'MarkerSize',2); hold on; %Black
%         title(strcat('DBSCAN Clustering, #Nuclei:',num2str(nuclei_count,'%d'),32,',',strrep(phen_name,'_',' ')));
        title({strcat('DBSCAN Clustering, #Nuclei:',num2str(nuclei_count,'%d'));strrep(phen_name,'_',' ')});
        ylabel('Noise Fraction');
        xlabel('Epsilon for DBScan');
        grid on;
        output_jpg_name = [path_to_qptiff  slideID '_dbscan_plot_',phen_name   '_metrics_noise_fraction.jpg'];
        print(fig_noise, '-djpeg',output_jpg_name, '-r400');


        fig_cluster_size= figure(4);
        
        mean_cluster_size = [DBScan_metric_table.Mean_Cluster_Size];
        plot(x_index,mean_cluster_size,'-ko','LineWidth',1,'MarkerSize',2); hold on; %Black
%       title(strcat('DBSCAN Clustering, #Nuclei:',num2str(nuclei_count,'%d'),32,',',strrep(phen_name,'_',' ')));
        title({strcat('DBSCAN Clustering, #Nuclei:',num2str(nuclei_count,'%d'));strrep(phen_name,'_',' ')});
        ylabel('Mean Cluster Size');
        xlabel('Epsilon for DBScan');
        grid on;
        output_jpg_name = [path_to_qptiff  slideID '_dbscan_plot_',phen_name   '_metrics_mean_cluster_size.jpg'];
        print(fig_cluster_size, '-djpeg',output_jpg_name, '-r400');
        
        close all;
    end
end
