%Function to parse the saved histogram data CSV and save the statistics
%INPUT
% batch_id: batch id
%kit_name: Name of the kit
% filename: path to all CSV for this kit and batch
% channel_name: channel names
% output_plot_name: output plot name
%OUTPUT
% Updated file are saved in the same path
% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function parse_plot_object_detection_data_kit(batch_id,kit_name,filename,channel_name,output_plot_name)


    %Read CSV
    %Consolidate into one table
    %Plot from table
    
    if(and(and(isfile(filename{1}),isfile(filename{2})),and(isfile(filename{3}),isfile(filename{4})))) % Check if the CSV's exist
        
        fprintf('Batch:%d and  Kit:%s\n',batch_id,kit_name);
        for index = 1:4
            fprintf('Channel: %s, File:\n%s\n',channel_name{index},filename{index});
        end

        fprintf('The following files exists...\n%s\n%s\n%s\n%s\n\n',filename{1},filename{2},filename{3},filename{4});
        fprintf('Parsing and Plotting..\n');

        table_ch1 = readtable(filename{1},'PreserveVariableNames',true);
        table_ch2 = readtable(filename{2},'PreserveVariableNames',true);
        table_ch3 = readtable(filename{3},'PreserveVariableNames',true);
        table_ch4 = readtable(filename{4},'PreserveVariableNames',true);


        %Remove the last four rows from the parsed CSV
        table_ch1 = table_ch1(1:end-4,:);
        table_ch2 = table_ch2(1:end-4,:);
        table_ch3 = table_ch3(1:end-4,:);
        table_ch4 = table_ch4(1:end-4,:);

        phenotype_table= table(table_ch1.Slide_ID,...
            table_ch1.WSI_Cell_Percentage_signal_less_eq_Moments,...
            table_ch2.WSI_Cell_Percentage_signal_less_eq_Moments,....
            table_ch3.WSI_Cell_Percentage_signal_less_eq_Moments,...
            table_ch4.WSI_Cell_Percentage_signal_less_eq_Moments,...
            table_ch1.Improved_WSI_Cell_Percentage_signal_less_eq_Moments,...
            table_ch2.Improved_WSI_Cell_Percentage_signal_less_eq_Moments,....
            table_ch3.Improved_WSI_Cell_Percentage_signal_less_eq_Moments,...
            table_ch4.Improved_WSI_Cell_Percentage_signal_less_eq_Moments,...
            table_ch1.WSI_Cell_Percentage_signal_less_eq_Otsu,...
            table_ch2.WSI_Cell_Percentage_signal_less_eq_Otsu,....
            table_ch3.WSI_Cell_Percentage_signal_less_eq_Otsu,...
            table_ch4.WSI_Cell_Percentage_signal_less_eq_Otsu,...
            table_ch1.Improved_WSI_Cell_Percentage_signal_less_eq_Otsu,...
            table_ch2.Improved_WSI_Cell_Percentage_signal_less_eq_Otsu,....
            table_ch3.Improved_WSI_Cell_Percentage_signal_less_eq_Otsu,...
            table_ch4.Improved_WSI_Cell_Percentage_signal_less_eq_Otsu,...
            table_ch1.WSI_Cell_Percentage_signal_less_eq_Manual,...
            table_ch2.WSI_Cell_Percentage_signal_less_eq_Manual,....
            table_ch3.WSI_Cell_Percentage_signal_less_eq_Manual,...
            table_ch4.WSI_Cell_Percentage_signal_less_eq_Manual,...
            table_ch1.WSI_Cell_Manual,...
            table_ch2.WSI_Cell_Manual,...
            table_ch3.WSI_Cell_Manual,...
            table_ch4.WSI_Cell_Manual,...
            table_ch1.WSI_Cell_Otsu,...
            table_ch2.WSI_Cell_Otsu,...
            table_ch3.WSI_Cell_Otsu,...
            table_ch4.WSI_Cell_Otsu,...
            table_ch1.WSI_Cell_Moments,...
            table_ch2.WSI_Cell_Moments,...
            table_ch3.WSI_Cell_Moments,...
            table_ch4.WSI_Cell_Moments,...
            table_ch1.Improved_WSI_Cell_Otsu,...
            table_ch2.Improved_WSI_Cell_Otsu,...
            table_ch3.Improved_WSI_Cell_Otsu,...
            table_ch4.Improved_WSI_Cell_Otsu,...
            table_ch1.Improved_WSI_Cell_Moments,...
            table_ch2.Improved_WSI_Cell_Moments,...
            table_ch3.Improved_WSI_Cell_Moments,...
            table_ch4.Improved_WSI_Cell_Moments,...
            'VariableNames',{'Slide_ID',...
            'WSI_Cell_Percentage_signal_less_eq_Moments_1',...
            'WSI_Cell_Percentage_signal_less_eq_Moments_2',...
            'WSI_Cell_Percentage_signal_less_eq_Moments_3',  ...
            'WSI_Cell_Percentage_signal_less_eq_Moments_4',...
            'Improved_WSI_Cell_Percentage_signal_less_eq_Moments_1',...
            'Improved_WSI_Cell_Percentage_signal_less_eq_Moments_2',...
            'Improved_WSI_Cell_Percentage_signal_less_eq_Moments_3',...
            'Improved_WSI_Cell_Percentage_signal_less_eq_Moments_4',...
            'WSI_Cell_Percentage_signal_less_eq_Otsu_1',...
            'WSI_Cell_Percentage_signal_less_eq_Otsu_2',...
            'WSI_Cell_Percentage_signal_less_eq_Otsu_3',...
            'WSI_Cell_Percentage_signal_less_eq_Otsu_4',...
            'Improved_WSI_Cell_Percentage_signal_less_eq_Otsu_1',...
            'Improved_WSI_Cell_Percentage_signal_less_eq_Otsu_2',...
            'Improved_WSI_Cell_Percentage_signal_less_eq_Otsu_3',...
            'Improved_WSI_Cell_Percentage_signal_less_eq_Otsu_4',...
            'WSI_Cell_Percentage_signal_less_eq_Manual_1',...
            'WSI_Cell_Percentage_signal_less_eq_Manual_2',...
            'WSI_Cell_Percentage_signal_less_eq_Manual_3',...
            'WSI_Cell_Percentage_signal_less_eq_Manual_4',...
            'WSI_Cell_Manual_1',...
            'WSI_Cell_Manual_2',...
            'WSI_Cell_Manual_3',...
            'WSI_Cell_Manual_4',...
            'WSI_Cell_Otsu_1',...
            'WSI_Cell_Otsu_2',...
            'WSI_Cell_Otsu_3',...
            'WSI_Cell_Otsu_4',...
            'WSI_Cell_Moments_1',...
            'WSI_Cell_Moments_2',...
            'WSI_Cell_Moments_3',...
            'WSI_Cell_Moments_4',...
            'Improved_WSI_Cell_Otsu_1',...
            'Improved_WSI_Cell_Otsu_2',...
            'Improved_WSI_Cell_Otsu_3',...
            'Improved_WSI_Cell_Otsu_4',...
            'Improved_WSI_Cell_Moments_1',...
            'Improved_WSI_Cell_Moments_2',...
            'Improved_WSI_Cell_Moments_3',...
            'Improved_WSI_Cell_Moments_4'});



        %
        close all;

        phenotype_table =sortrows(phenotype_table,'WSI_Cell_Percentage_signal_less_eq_Moments_4','ascend');
        original_vec_1 = [phenotype_table.WSI_Cell_Percentage_signal_less_eq_Moments_1];
        original_vec_2 = [phenotype_table.WSI_Cell_Percentage_signal_less_eq_Moments_2];
        original_vec_3 = [phenotype_table.WSI_Cell_Percentage_signal_less_eq_Moments_3];
        original_vec_4 = [phenotype_table.WSI_Cell_Percentage_signal_less_eq_Moments_4];

        x_index = 1:length(original_vec_1);
        legend_char{1} = strcat(channel_name{1},':',32,'N=',num2str(length(original_vec_1),'%d'),',',32,'(',num2str(mean(original_vec_1),'%1.2f'),',',num2str(std(original_vec_1)/sqrt(length(original_vec_1)),'%1.2f'),')');
        legend_char{2} = strcat(channel_name{2},':',32,'N=',num2str(length(original_vec_2),'%d'),',',32,'(',num2str(mean(original_vec_2),'%1.2f'),',',num2str(std(original_vec_2)/sqrt(length(original_vec_2)),'%1.2f'),')');
        legend_char{3} = strcat(channel_name{3},':',32,'N=',num2str(length(original_vec_3),'%d'),',',32,'(',num2str(mean(original_vec_3),'%1.2f'),',',num2str(std(original_vec_3)/sqrt(length(original_vec_3)),'%1.2f'),')');
        legend_char{4} = strcat(channel_name{4},':',32,'N=',num2str(length(original_vec_4),'%d'),',',32,'(',num2str(mean(original_vec_4),'%1.2f'),',',num2str(std(original_vec_4)/sqrt(length(original_vec_4)),'%1.2f'),')');



        figure_original_moments = figure(1);
        plot(x_index, original_vec_1,'-go','MarkerSize',2,'LineWidth',2); hold on; %Green
        plot(x_index, original_vec_2,'-y+','MarkerSize',2,'LineWidth',2); %Yellow
        plot(x_index, original_vec_3,'-r*','MarkerSize',2,'LineWidth',2); %Red
        plot(x_index, original_vec_4,'-cv','MarkerSize',2,'LineWidth',2); %Cyan

        title({'Original: Percentage of all cells <= Moments';strcat('Batch ID: ',num2str(batch_id,'%d'),',',32, 'Kit:',32,kit_name)},'FontSize',8);
        xlabel('Images');
        ylabel('Percentage cell <= Moments');
        grid on ;
        hleg=legend(legend_char,'FontSize',6,'Location','southoutside');
        title(hleg, strcat(kit_name,32,'Channel: N,(Mean,Standard Error)'));
        xticks(x_index);
        if(length(x_index)>30)
            set(gca,'XTickLabel',x_index,'FontSize',3);
        else
            set(gca,'XTickLabel',x_index,'FontSize',5);
        end
        % set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
        print(figure_original_moments, '-djpeg',strcat(output_plot_name,'_parsed_moments_original.jpg'), '-r400');




        phenotype_table =sortrows(phenotype_table,'WSI_Cell_Moments_4','ascend');
        original_vec_1 = [phenotype_table.WSI_Cell_Moments_1];
        original_vec_2 = [phenotype_table.WSI_Cell_Moments_2];
        original_vec_3 = [phenotype_table.WSI_Cell_Moments_3];
        original_vec_4 = [phenotype_table.WSI_Cell_Moments_4];

        x_index = 1:length(original_vec_1);
        legend_char{1} = strcat(channel_name{1},':',32,'N=',num2str(length(original_vec_1),'%d'),',',32,'(',num2str(mean(original_vec_1),'%1.2f'),',',num2str(std(original_vec_1)/sqrt(length(original_vec_1)),'%1.2f'),')');
        legend_char{2} = strcat(channel_name{2},':',32,'N=',num2str(length(original_vec_2),'%d'),',',32,'(',num2str(mean(original_vec_2),'%1.2f'),',',num2str(std(original_vec_2)/sqrt(length(original_vec_2)),'%1.2f'),')');
        legend_char{3} = strcat(channel_name{3},':',32,'N=',num2str(length(original_vec_3),'%d'),',',32,'(',num2str(mean(original_vec_3),'%1.2f'),',',num2str(std(original_vec_3)/sqrt(length(original_vec_3)),'%1.2f'),')');
        legend_char{4} = strcat(channel_name{4},':',32,'N=',num2str(length(original_vec_4),'%d'),',',32,'(',num2str(mean(original_vec_4),'%1.2f'),',',num2str(std(original_vec_4)/sqrt(length(original_vec_4)),'%1.2f'),')');



        figure_original_moments = figure(2);
        plot(x_index, original_vec_1,'-go','MarkerSize',2,'LineWidth',2); hold on; %Green
        plot(x_index, original_vec_2,'-y+','MarkerSize',2,'LineWidth',2); %Yellow
        plot(x_index, original_vec_3,'-r*','MarkerSize',2,'LineWidth',2); %Red
        plot(x_index, original_vec_4,'-cv','MarkerSize',2,'LineWidth',2); %Cyan

        title({'Original: Moments Thresold';strcat('Batch ID: ',num2str(batch_id,'%d'),',',32, 'Kit:',32,kit_name)},'FontSize',8);
        xlabel('Images');
        ylabel('Moments Thresold');
        grid on ;
        hleg=legend(legend_char,'FontSize',6,'Location','southoutside');
        title(hleg, strcat(kit_name,32,'Channel: N,(Mean,Standard Error)'));
        xticks(x_index);
        if(length(x_index)>30)
            set(gca,'XTickLabel',x_index,'FontSize',3);
        else
            set(gca,'XTickLabel',x_index,'FontSize',5);
        end
        % set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
        print(figure_original_moments, '-djpeg',strcat(output_plot_name,'_parsed_threshold_moments_original.jpg'), '-r400');







        phenotype_table =sortrows(phenotype_table,'Improved_WSI_Cell_Percentage_signal_less_eq_Moments_4','ascend');

        improved_vec_1 = [phenotype_table.Improved_WSI_Cell_Percentage_signal_less_eq_Moments_1];
        improved_vec_2 = [phenotype_table.Improved_WSI_Cell_Percentage_signal_less_eq_Moments_2];
        improved_vec_3 = [phenotype_table.Improved_WSI_Cell_Percentage_signal_less_eq_Moments_3];
        improved_vec_4 = [phenotype_table.Improved_WSI_Cell_Percentage_signal_less_eq_Moments_4];
        x_index = 1:length(improved_vec_1);
        legend_char{1} = strcat(channel_name{1},':',32,'N=',num2str(length(improved_vec_1),'%d'),',',32,'(',num2str(mean(improved_vec_1),'%1.2f'),',',num2str(std(improved_vec_1)/sqrt(length(improved_vec_1)),'%1.2f'),')');
        legend_char{2} = strcat(channel_name{2},':',32,'N=',num2str(length(improved_vec_2),'%d'),',',32,'(',num2str(mean(improved_vec_2),'%1.2f'),',',num2str(std(improved_vec_2)/sqrt(length(improved_vec_2)),'%1.2f'),')');
        legend_char{3} = strcat(channel_name{3},':',32,'N=',num2str(length(improved_vec_3),'%d'),',',32,'(',num2str(mean(improved_vec_3),'%1.2f'),',',num2str(std(improved_vec_3)/sqrt(length(improved_vec_3)),'%1.2f'),')');
        legend_char{4} = strcat(channel_name{4},':',32,'N=',num2str(length(improved_vec_4),'%d'),',',32,'(',num2str(mean(improved_vec_4),'%1.2f'),',',num2str(std(improved_vec_4)/sqrt(length(improved_vec_4)),'%1.2f'),')');


        figure_improved_moments = figure(3);

        plot(x_index, improved_vec_1,'-go','MarkerSize',2,'LineWidth',2); hold on; %Green
        plot(x_index, improved_vec_2,'-y+','MarkerSize',2,'LineWidth',2); %Yellow
        plot(x_index, improved_vec_3,'-r*','MarkerSize',2,'LineWidth',2); %Red
        plot(x_index, improved_vec_4,'-cv','MarkerSize',2,'LineWidth',2); %Cyan

        title({'Improved: Percentage of all cells <= Moments';strcat('Batch ID: ',num2str(batch_id,'%d'),',',32, 'Kit:',32,kit_name)},'FontSize',8);
        xlabel('Images');
        ylabel('Percentage cell <= Moments');
        grid on ;
        hleg=legend(legend_char,'FontSize',6,'Location','southoutside');
        title(hleg, strcat(kit_name,32,'Channel: N,(Mean,Standard Error)'));
        xticks(x_index);
        if(length(x_index)>30)
            set(gca,'XTickLabel',x_index,'FontSize',3);
        else
            set(gca,'XTickLabel',x_index,'FontSize',5);
        end
        % set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
        print(figure_improved_moments, '-djpeg',strcat(output_plot_name,'_parsed_moments_improved.jpg'), '-r400');






        phenotype_table =sortrows(phenotype_table,'Improved_WSI_Cell_Moments_4','ascend');

        improved_vec_1 = [phenotype_table.Improved_WSI_Cell_Moments_1];
        improved_vec_2 = [phenotype_table.Improved_WSI_Cell_Moments_2];
        improved_vec_3 = [phenotype_table.Improved_WSI_Cell_Moments_3];
        improved_vec_4 = [phenotype_table.Improved_WSI_Cell_Moments_4];
        x_index = 1:length(improved_vec_1);
        legend_char{1} = strcat(channel_name{1},':',32,'N=',num2str(length(improved_vec_1),'%d'),',',32,'(',num2str(mean(improved_vec_1),'%1.2f'),',',num2str(std(improved_vec_1)/sqrt(length(improved_vec_1)),'%1.2f'),')');
        legend_char{2} = strcat(channel_name{2},':',32,'N=',num2str(length(improved_vec_2),'%d'),',',32,'(',num2str(mean(improved_vec_2),'%1.2f'),',',num2str(std(improved_vec_2)/sqrt(length(improved_vec_2)),'%1.2f'),')');
        legend_char{3} = strcat(channel_name{3},':',32,'N=',num2str(length(improved_vec_3),'%d'),',',32,'(',num2str(mean(improved_vec_3),'%1.2f'),',',num2str(std(improved_vec_3)/sqrt(length(improved_vec_3)),'%1.2f'),')');
        legend_char{4} = strcat(channel_name{4},':',32,'N=',num2str(length(improved_vec_4),'%d'),',',32,'(',num2str(mean(improved_vec_4),'%1.2f'),',',num2str(std(improved_vec_4)/sqrt(length(improved_vec_4)),'%1.2f'),')');


        figure_improved_moments = figure(4);

        plot(x_index, improved_vec_1,'-go','MarkerSize',2,'LineWidth',2); hold on; %Green
        plot(x_index, improved_vec_2,'-y+','MarkerSize',2,'LineWidth',2); %Yellow
        plot(x_index, improved_vec_3,'-r*','MarkerSize',2,'LineWidth',2); %Red
        plot(x_index, improved_vec_4,'-cv','MarkerSize',2,'LineWidth',2); %Cyan

        title({'Improved: Moments Threshold';strcat('Batch ID: ',num2str(batch_id,'%d'),',',32, 'Kit:',32,kit_name)},'FontSize',8);
        xlabel('Images');
        ylabel('Moments Threshold');
        grid on ;
        hleg=legend(legend_char,'FontSize',6,'Location','southoutside');
        title(hleg, strcat(kit_name,32,'Channel: N,(Mean,Standard Error)'));
        xticks(x_index);
        if(length(x_index)>30)
            set(gca,'XTickLabel',x_index,'FontSize',3);
        else
            set(gca,'XTickLabel',x_index,'FontSize',5);
        end
        % set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
        print(figure_improved_moments, '-djpeg',strcat(output_plot_name,'_parsed_threshold_moments_improved.jpg'), '-r400');





        phenotype_table =sortrows(phenotype_table,'WSI_Cell_Percentage_signal_less_eq_Otsu_4','ascend');
        original_vec_1 = [phenotype_table.WSI_Cell_Percentage_signal_less_eq_Otsu_1];
        original_vec_2 = [phenotype_table.WSI_Cell_Percentage_signal_less_eq_Otsu_2];
        original_vec_3 = [phenotype_table.WSI_Cell_Percentage_signal_less_eq_Otsu_3];
        original_vec_4 = [phenotype_table.WSI_Cell_Percentage_signal_less_eq_Otsu_4];



        x_index = 1:length(original_vec_1);
        legend_char{1} = strcat(channel_name{1},':',32,'N=',num2str(length(original_vec_1),'%d'),',',32,'(',num2str(mean(original_vec_1),'%1.2f'),',',num2str(std(original_vec_1)/sqrt(length(original_vec_1)),'%1.2f'),')');
        legend_char{2} = strcat(channel_name{2},':',32,'N=',num2str(length(original_vec_2),'%d'),',',32,'(',num2str(mean(original_vec_2),'%1.2f'),',',num2str(std(original_vec_2)/sqrt(length(original_vec_2)),'%1.2f'),')');
        legend_char{3} = strcat(channel_name{3},':',32,'N=',num2str(length(original_vec_3),'%d'),',',32,'(',num2str(mean(original_vec_3),'%1.2f'),',',num2str(std(original_vec_3)/sqrt(length(original_vec_3)),'%1.2f'),')');
        legend_char{4} = strcat(channel_name{4},':',32,'N=',num2str(length(original_vec_4),'%d'),',',32,'(',num2str(mean(original_vec_4),'%1.2f'),',',num2str(std(original_vec_4)/sqrt(length(original_vec_4)),'%1.2f'),')');


        figure_original_otsu = figure(5);
        plot(x_index, original_vec_1,'-go','MarkerSize',2,'LineWidth',2); hold on; %Green
        plot(x_index, original_vec_2,'-y+','MarkerSize',2,'LineWidth',2); %Yellow
        plot(x_index, original_vec_3,'-r*','MarkerSize',2,'LineWidth',2); %Red
        plot(x_index, original_vec_4,'-cv','MarkerSize',2,'LineWidth',2); %Cyan

        title({'Original: Percentage of all cells <= Otsu';strcat('Batch ID: ',num2str(batch_id,'%d'),',',32, 'Kit:',32,kit_name)},'FontSize',8);
        xlabel('Images');
        ylabel('Percentage cell <= Otsu');
        grid on ;
        hleg=legend(legend_char,'FontSize',6,'Location','southoutside');
        title(hleg, strcat(kit_name,32,'Channel: N,(Mean,Standard Error)'));
        xticks(x_index);
        if(length(x_index)>30)
            set(gca,'XTickLabel',x_index,'FontSize',3);
        else
            set(gca,'XTickLabel',x_index,'FontSize',5);
        end
        % set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.

        print(figure_original_otsu, '-djpeg',strcat(output_plot_name,'_parsed_otsu_original.jpg'), '-r400');


        phenotype_table =sortrows(phenotype_table,'WSI_Cell_Otsu_4','ascend');
        original_vec_1 = [phenotype_table.WSI_Cell_Otsu_1];
        original_vec_2 = [phenotype_table.WSI_Cell_Otsu_2];
        original_vec_3 = [phenotype_table.WSI_Cell_Otsu_3];
        original_vec_4 = [phenotype_table.WSI_Cell_Otsu_4];



        x_index = 1:length(original_vec_1);
        legend_char{1} = strcat(channel_name{1},':',32,'N=',num2str(length(original_vec_1),'%d'),',',32,'(',num2str(mean(original_vec_1),'%1.2f'),',',num2str(std(original_vec_1)/sqrt(length(original_vec_1)),'%1.2f'),')');
        legend_char{2} = strcat(channel_name{2},':',32,'N=',num2str(length(original_vec_2),'%d'),',',32,'(',num2str(mean(original_vec_2),'%1.2f'),',',num2str(std(original_vec_2)/sqrt(length(original_vec_2)),'%1.2f'),')');
        legend_char{3} = strcat(channel_name{3},':',32,'N=',num2str(length(original_vec_3),'%d'),',',32,'(',num2str(mean(original_vec_3),'%1.2f'),',',num2str(std(original_vec_3)/sqrt(length(original_vec_3)),'%1.2f'),')');
        legend_char{4} = strcat(channel_name{4},':',32,'N=',num2str(length(original_vec_4),'%d'),',',32,'(',num2str(mean(original_vec_4),'%1.2f'),',',num2str(std(original_vec_4)/sqrt(length(original_vec_4)),'%1.2f'),')');


        figure_original_otsu = figure(6);
        plot(x_index, original_vec_1,'-go','MarkerSize',2,'LineWidth',2); hold on; %Green
        plot(x_index, original_vec_2,'-y+','MarkerSize',2,'LineWidth',2); %Yellow
        plot(x_index, original_vec_3,'-r*','MarkerSize',2,'LineWidth',2); %Red
        plot(x_index, original_vec_4,'-cv','MarkerSize',2,'LineWidth',2); %Cyan

        title({'Original: Otsu Threshold';strcat('Batch ID: ',num2str(batch_id,'%d'),',',32, 'Kit:',32,kit_name)},'FontSize',8);
        xlabel('Images');
        ylabel('Otsu Threshold');
        grid on ;
        hleg=legend(legend_char,'FontSize',6,'Location','southoutside');
        title(hleg, strcat(kit_name,32,'Channel: N,(Mean,Standard Error)'));
        xticks(x_index);
        if(length(x_index)>30)
            set(gca,'XTickLabel',x_index,'FontSize',3);
        else
            set(gca,'XTickLabel',x_index,'FontSize',5);
        end
        % set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
        print(figure_original_otsu, '-djpeg',strcat(output_plot_name,'_parsed_threshold_otsu_original.jpg'), '-r400');



        phenotype_table =sortrows(phenotype_table,'Improved_WSI_Cell_Percentage_signal_less_eq_Otsu_4','ascend');
        improved_vec_1 = [phenotype_table.Improved_WSI_Cell_Percentage_signal_less_eq_Otsu_1];
        improved_vec_2 = [phenotype_table.Improved_WSI_Cell_Percentage_signal_less_eq_Otsu_2];
        improved_vec_3 = [phenotype_table.Improved_WSI_Cell_Percentage_signal_less_eq_Otsu_3];
        improved_vec_4 = [phenotype_table.Improved_WSI_Cell_Percentage_signal_less_eq_Otsu_4];


        x_index = 1:length(improved_vec_1);
        legend_char{1} = strcat(channel_name{1},':',32,'N=',num2str(length(improved_vec_1),'%d'),',',32,'(',num2str(mean(improved_vec_1),'%1.2f'),',',num2str(std(improved_vec_1)/sqrt(length(improved_vec_1)),'%1.2f'),')');
        legend_char{2} = strcat(channel_name{2},':',32,'N=',num2str(length(improved_vec_2),'%d'),',',32,'(',num2str(mean(improved_vec_2),'%1.2f'),',',num2str(std(improved_vec_2)/sqrt(length(improved_vec_2)),'%1.2f'),')');
        legend_char{3} = strcat(channel_name{3},':',32,'N=',num2str(length(improved_vec_3),'%d'),',',32,'(',num2str(mean(improved_vec_3),'%1.2f'),',',num2str(std(improved_vec_3)/sqrt(length(improved_vec_3)),'%1.2f'),')');
        legend_char{4} = strcat(channel_name{4},':',32,'N=',num2str(length(improved_vec_4),'%d'),',',32,'(',num2str(mean(improved_vec_4),'%1.2f'),',',num2str(std(improved_vec_4)/sqrt(length(improved_vec_4)),'%1.2f'),')');

        figure_improved_otsu = figure(7);
        plot(x_index, improved_vec_1,'-go','MarkerSize',2,'LineWidth',2); hold on; %Green
        plot(x_index, improved_vec_2,'-y+','MarkerSize',2,'LineWidth',2); %Yellow
        plot(x_index, improved_vec_3,'-r*','MarkerSize',2,'LineWidth',2); %Red
        plot(x_index, improved_vec_4,'-cv','MarkerSize',2,'LineWidth',2); %Cyan

        title({'Improved: Percentage of all cells <= Otsu';strcat('Batch ID: ',num2str(batch_id,'%d'),',',32, 'Kit:',32,kit_name)},'FontSize',8);
        xlabel('Images');
        ylabel('Percentage cell <= Otsu');
        grid on ;
        hleg=legend(legend_char,'FontSize',6,'Location','southoutside');
        title(hleg, strcat(kit_name,32,'Channel: N,(Mean,Standard Error)'));
        xticks(x_index);
        if(length(x_index)>30)
            set(gca,'XTickLabel',x_index,'FontSize',3);
        else
            set(gca,'XTickLabel',x_index,'FontSize',5);
        end
        % set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
        print(figure_improved_otsu, '-djpeg',strcat(output_plot_name,'_parsed_otsu_improved.jpg'), '-r400');


        phenotype_table =sortrows(phenotype_table,'Improved_WSI_Cell_Otsu_4','ascend');
        improved_vec_1 = [phenotype_table.Improved_WSI_Cell_Otsu_1];
        improved_vec_2 = [phenotype_table.Improved_WSI_Cell_Otsu_2];
        improved_vec_3 = [phenotype_table.Improved_WSI_Cell_Otsu_3];
        improved_vec_4 = [phenotype_table.Improved_WSI_Cell_Otsu_4];


        x_index = 1:length(improved_vec_1);
        legend_char{1} = strcat(channel_name{1},':',32,'N=',num2str(length(improved_vec_1),'%d'),',',32,'(',num2str(mean(improved_vec_1),'%1.2f'),',',num2str(std(improved_vec_1)/sqrt(length(improved_vec_1)),'%1.2f'),')');
        legend_char{2} = strcat(channel_name{2},':',32,'N=',num2str(length(improved_vec_2),'%d'),',',32,'(',num2str(mean(improved_vec_2),'%1.2f'),',',num2str(std(improved_vec_2)/sqrt(length(improved_vec_2)),'%1.2f'),')');
        legend_char{3} = strcat(channel_name{3},':',32,'N=',num2str(length(improved_vec_3),'%d'),',',32,'(',num2str(mean(improved_vec_3),'%1.2f'),',',num2str(std(improved_vec_3)/sqrt(length(improved_vec_3)),'%1.2f'),')');
        legend_char{4} = strcat(channel_name{4},':',32,'N=',num2str(length(improved_vec_4),'%d'),',',32,'(',num2str(mean(improved_vec_4),'%1.2f'),',',num2str(std(improved_vec_4)/sqrt(length(improved_vec_4)),'%1.2f'),')');

        figure_improved_otsu = figure(8);
        plot(x_index, improved_vec_1,'-go','MarkerSize',2,'LineWidth',2); hold on; %Green
        plot(x_index, improved_vec_2,'-y+','MarkerSize',2,'LineWidth',2); %Yellow
        plot(x_index, improved_vec_3,'-r*','MarkerSize',2,'LineWidth',2); %Red
        plot(x_index, improved_vec_4,'-cv','MarkerSize',2,'LineWidth',2); %Cyan

        title({'Improved:  Otsu Threshold';strcat('Batch ID: ',num2str(batch_id,'%d'),',',32, 'Kit:',32,kit_name)},'FontSize',8);
        xlabel('Images');
        ylabel('Otsu Threshold');
        grid on ;
        hleg=legend(legend_char,'FontSize',6,'Location','southoutside');
        title(hleg, strcat(kit_name,32,'Channel: N,(Mean,Standard Error)'));
        xticks(x_index);
        if(length(x_index)>30)
            set(gca,'XTickLabel',x_index,'FontSize',3);
        else
            set(gca,'XTickLabel',x_index,'FontSize',5);
        end
        % set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
        print(figure_improved_otsu, '-djpeg',strcat(output_plot_name,'_parsed_threshold_otsu_improved.jpg'), '-r400');


        phenotype_table =sortrows(phenotype_table,'WSI_Cell_Percentage_signal_less_eq_Manual_4','ascend');
        improved_vec_1 = [phenotype_table.WSI_Cell_Percentage_signal_less_eq_Manual_1];
        improved_vec_2 = [phenotype_table.WSI_Cell_Percentage_signal_less_eq_Manual_2];
        improved_vec_3 = [phenotype_table.WSI_Cell_Percentage_signal_less_eq_Manual_3];
        improved_vec_4 = [phenotype_table.WSI_Cell_Percentage_signal_less_eq_Manual_4];


        x_index = 1:length(improved_vec_1);
        legend_char{1} = strcat(channel_name{1},32,' at',32,num2str(phenotype_table.WSI_Cell_Manual_1(1),'%d'),',',32,'N=',num2str(length(improved_vec_1),'%d'),',',32,'(',num2str(mean(improved_vec_1),'%1.2f'),',',num2str(std(improved_vec_1)/sqrt(length(improved_vec_1)),'%1.2f'),')');
        legend_char{2} = strcat(channel_name{2},32,' at',32,num2str(phenotype_table.WSI_Cell_Manual_2(1),'%d'),',',32,'N=',num2str(length(improved_vec_2),'%d'),',',32,'(',num2str(mean(improved_vec_2),'%1.2f'),',',num2str(std(improved_vec_2)/sqrt(length(improved_vec_2)),'%1.2f'),')');
        legend_char{3} = strcat(channel_name{3},32,' at',32,num2str(phenotype_table.WSI_Cell_Manual_3(1),'%d'),',',32,'N=',num2str(length(improved_vec_3),'%d'),',',32,'(',num2str(mean(improved_vec_3),'%1.2f'),',',num2str(std(improved_vec_3)/sqrt(length(improved_vec_3)),'%1.2f'),')');
        legend_char{4} = strcat(channel_name{4},32,' at',32,num2str(phenotype_table.WSI_Cell_Manual_4(1),'%d'),',',32,'N=',num2str(length(improved_vec_4),'%d'),',',32,'(',num2str(mean(improved_vec_4),'%1.2f'),',',num2str(std(improved_vec_4)/sqrt(length(improved_vec_4)),'%1.2f'),')');

        figure_improved_otsu = figure(9);
        plot(x_index, improved_vec_1,'-go','MarkerSize',2,'LineWidth',2); hold on; %Green
        plot(x_index, improved_vec_2,'-y+','MarkerSize',2,'LineWidth',2); %Yellow
        plot(x_index, improved_vec_3,'-r*','MarkerSize',2,'LineWidth',2); %Red
        plot(x_index, improved_vec_4,'-cv','MarkerSize',2,'LineWidth',2); %Cyan

        title({'Original: Percentage of all cells <= Manual';strcat('Batch ID: ',num2str(batch_id,'%d'),',',32, 'Kit:',32,kit_name)},'FontSize',8);
        xlabel('Images');
        ylabel('Percentage cell <= Manual');
        grid on ;
        hleg=legend(legend_char,'FontSize',6,'Location','southoutside');
        title(hleg, strcat(kit_name,32,'Channel: N,(Mean,Standard Error)'));
        xticks(x_index);
        if(length(x_index)>30)
            set(gca,'XTickLabel',x_index,'FontSize',3);
        else
            set(gca,'XTickLabel',x_index,'FontSize',5);
        end
        % set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
        print(figure_improved_otsu, '-djpeg',strcat(output_plot_name,'_parsed_manual_original.jpg'), '-r400');

        close all;

    else
        fprintf('One or all of following files do not exist\n%s\n%s\n%s\n%s\n',filename{1},filename{2},filename{3},filename{4});
    end
end