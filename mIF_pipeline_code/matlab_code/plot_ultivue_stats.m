% Function to Ultivue Statistics
% INPUT
% output_fig_file_name,
% consolidated_data,
% phenotype_table
% OUTPUT
% Plot is saved in the output_fig_file_name
%
% Steps:
% 1)Find the list mat files saved for phenotype detections
% 2) Read the file for idx
% 3) Return the variables.
%
% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020


function plot_ultivue_stats(output_fig_file_name,phenotype_data_table)


    for pair_id = 1:5

        fig_count_plot = figure(1);

        xtic_list = [phenotype_data_table.Method];

        column_name_1 = char(phenotype_data_table.Properties.VariableNames(pair_id+2));
        column_name_2 = char(phenotype_data_table.Properties.VariableNames(pair_id+7));
        if(~contains(column_name_1,'clusive'))
            title_name ='Negatives';
        else
            title_name =extractBefore(column_name_1,'Inclusive');
        end
        phenotype_name  = extractBefore(column_name_1,'_');
        title_plot = strrep(strcat(title_name, 32,'Detection Count'),'_',' ');
        y_data_1 = table2array(phenotype_data_table(:,pair_id+2));
        y_data_2= table2array(phenotype_data_table(:,pair_id+7));
        x_index = 1:length(y_data_1);
        %         plot(x_index,y_data);

        plot(x_index,y_data_1,'-ko','LineWidth',2,'MarkerSize',2); hold on; %Black
        plot(x_index,y_data_2,'-bo','LineWidth',2,'MarkerSize',2); %Blue



        title(title_plot,'FontSize',16);
        ylabel('Count','FontSize',16);
        xticks(x_index);
%         xticklabels(xtic_list);
                set(gca,'XTickLabel',xtic_list,'FontSize',9);
        xlabel('Phenotype Detection Method','FontSize',16);
        xtickangle(45);

        grid on;
        %         set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.

        legend_char{1}=strrep(column_name_1,'_',' ');
        legend_char{2}=strrep(column_name_2,'_',' ');

        legend(legend_char,'FontSize',16);

        output_jpg_name = strcat(output_fig_file_name,'_',phenotype_name,'_count.jpg');
        print(fig_count_plot, '-djpeg',output_jpg_name, '-r400');


        %         close all;

        fig_percentage_plot = figure(2);
        nuclei_count = (table2array(phenotype_data_table(1,2)))/100;
        y_data_1 = y_data_1/nuclei_count;
        y_data_2 = y_data_2/nuclei_count;
        plot(x_index,y_data_1,'-ko','LineWidth',2,'MarkerSize',2); hold on; %Black
        plot(x_index,y_data_2,'-bo','LineWidth',2,'MarkerSize',2); %Blue

        title_plot = strrep(strcat( title_name, 32,'Detection Percentage'),'_',' ');
        title(title_plot,'FontSize',16);
        ylabel('Percentage','FontSize',16);
        xticks(x_index);
%         xticklabels(xtic_list);
                 set(gca,'XTickLabel',xtic_list,'FontSize',9);
        xlabel('Phenotype Detection Method','FontSize',16);
        xtickangle(45);


        grid on;
        %         set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.

        legend(legend_char,'FontSize',16);
        output_jpg_name = strcat(output_fig_file_name,'_',phenotype_name,'_percentage.jpg');
        print(fig_percentage_plot, '-djpeg',output_jpg_name, '-r400');



        fig_count_plot = figure(3);

        xtic_list = [phenotype_data_table.Method];
        % xtic_list(2:length(xtic_list));

        title_plot = strrep(strcat(title_name, 32,'Detection Count'),'_',' ');
        y_data_1 = table2array(phenotype_data_table(2:length(xtic_list),pair_id+2));
        y_data_2= table2array(phenotype_data_table(2:length(xtic_list),pair_id+7));
        x_index = 1:length(y_data_1);
        %         plot(x_index,y_data);

        plot(x_index,y_data_1,'-ko','LineWidth',2,'MarkerSize',2); hold on; %Black
        plot(x_index,y_data_2,'-bo','LineWidth',2,'MarkerSize',2); %Blue



        title(title_plot,'FontSize',16);
        ylabel('Count','FontSize',16);
        xticks(x_index);
%         xticklabels(xtic_list(2:length(xtic_list)),'FontSize',10);
                set(gca,'XTickLabel',xtic_list(2:length(xtic_list)),'FontSize',9);
        xlabel('Phenotype Detection Method','FontSize',16);
        xtickangle(45);

        grid on;
        %         set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.

        legend_char{1}=strrep(column_name_1,'_',' ');
        legend_char{2}=strrep(column_name_2,'_',' ');

        legend(legend_char,'Location','eastoutside','FontSize',12);

        output_jpg_name = strcat(output_fig_file_name,'_',phenotype_name,'_automated_count.jpg');
        print(fig_count_plot, '-djpeg',output_jpg_name, '-r400');


        %         close all;

        fig_percentage_plot = figure(4);
        nuclei_count = (table2array(phenotype_data_table(1,2)))/100;
        y_data_1 = y_data_1/nuclei_count;
        y_data_2 = y_data_2/nuclei_count;
        plot(x_index,y_data_1,'-ko','LineWidth',2,'MarkerSize',2); hold on; %Black
        plot(x_index,y_data_2,'-bo','LineWidth',2,'MarkerSize',2); %Blue

        title_plot = strrep(strcat( title_name, 32,'Detection Percentage'),'_',' ');
        title(title_plot,'FontSize',16);
        ylabel('Percentage','FontSize',16);
        xticks(x_index);
%         xticklabels(xtic_list(2:length(xtic_list)),'FontSize',10);
                set(gca,'XTickLabel',xtic_list(2:length(xtic_list)),'FontSize',9);
        xlabel('Phenotype Detection Method','FontSize',16);
        xtickangle(45);


        grid on;
        %         set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.

        legend(legend_char,'Location','eastoutside','FontSize',12);
        output_jpg_name = strcat(output_fig_file_name,'_',phenotype_name,'_automated_percentage.jpg');
        print(fig_percentage_plot, '-djpeg',output_jpg_name, '-r400');




        close all;

    end
end

%         switch pair_id
%             case 1
%                 plot(x_index,y_data_1,'-go','LineWidth',2,'MarkerSize',1); hold on; %Green
%             case 2
%                 plot(x_index,y_data_1,'-y+','LineWidth',2,'MarkerSize',1);hold on; %Yellow
%             case 3
%                 plot(x_index,y_data_1,'-r*','LineWidth',2,'MarkerSize',1); hold on;%Red
%             case 4
%                 plot(x_index,y_data_1,'-cx','LineWidth',2,'MarkerSize',1); hold on;%Cyan
%         end
%
%
%         switch pair_id
%             case 1
%                 plot(x_index,y_data_2,':go','LineWidth',2,'MarkerSize',1); hold on; %Green
%             case 2
%                 plot(x_index,y_data_2,':y+','LineWidth',2,'MarkerSize',1);hold on; %Yellow
%             case 3
%                 plot(x_index,y_data_2,':r*','LineWidth',2,'MarkerSize',1); hold on;%Red
%             case 4
%                 plot(x_index,y_data_2,':cx','LineWidth',2,'MarkerSize',1); hold on;%Cyan
%         end