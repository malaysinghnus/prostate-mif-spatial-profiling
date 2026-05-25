%Function to plot pvalue phenotype table
%INPUT
% pvalue_table: pvalue table for phenotype in given pair
% output_pvalue_plot_file_name: Output file name
%OUTPUT
%Plot are saved to disk according to output_pvalue_plot_file_name

%This function defines the pvalue plot design

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020


function plot_pvalue_based_graph (pvalue_table,output_pvalue_plot_file_name)


    %Reading marker table
    %     filename_phenotype_marker ='D:\codes\Multiplex_Ultivue\_docs\Kit_phenotype_flag.csv'; %Permanent link

    filename_phenotype_marker ='G:\Malay_Analysis_Prostate\_docs\Kit_phenotype_flag.csv'; %Permanent link
    if(~isfile(filename_phenotype_marker))
        filename_phenotype_marker ='D:\codes\Multiplex_Ultivue\_docs\Kit_phenotype_flag.csv'; %Permanent link
    end

    phenotype_table_color_marker = readtable(filename_phenotype_marker,'PreserveVariableNames',true);

    if(contains(table2array(pvalue_table(1,1)),'_of'))

        phen_list = extractBefore(pvalue_table.Phenotype,'_from');
        for i = 1:length(phen_list)
            phen_list{i} = char("PDL1_CD8_Exclusive");
        end
        %         pvalue_table.Phenotype_prefix =  phen_list;
        pvalue_table.Phenotype_prefix = cellstr(phen_list);
    else
        %Refining the pvalue_table for phenotype markers
        if(contains(table2array(pvalue_table(1,1)),'_density'))
            pvalue_table.Phenotype_prefix = extractBefore(pvalue_table.Phenotype,'_density');

        else

            if(contains(table2array(pvalue_table(1,1)),'_mean'))

                phen_list = extractBefore(pvalue_table.Phenotype,'_mean');

            end

            if(contains(table2array(pvalue_table(1,1)),'_median'))

                phen_list = extractBefore(pvalue_table.Phenotype,'_median');

            end

            if(contains(table2array(pvalue_table(1,1)),'_mode'))

                phen_list = extractBefore(pvalue_table.Phenotype,'_mode');

            end

            new_phen_list = phen_list;

            for i = 1:length(phen_list)

                phen_name = phen_list{i};
                phen_name_split = split(phen_name,"_");
                new_phen_name= char(join(phen_name_split(1:length(phen_name_split)-1),"_"));
                new_phen_list{i} = new_phen_name;

            end

            pvalue_table.Phenotype_prefix =  new_phen_list;

        end
    end

    pvalue_table = outerjoin(pvalue_table,phenotype_table_color_marker, 'Keys',{'Phenotype_prefix'},'MergeKeys',true);

    pvalue_table =sortrows(pvalue_table,'p_value','ascend'); %Sanity check

    name_list_all=pvalue_table.Properties.VariableNames;

    %parse the table

    row_index = (pvalue_table.Significance>0);
    K=sum(row_index(:));
    K_total = height(pvalue_table);

    color_flag_all = table2array(pvalue_table(:,13));

    K_ultivue_total = sum(color_flag_all(:));
    if(K>0)
        pvalue_table_refined = pvalue_table(row_index,:);

        pvalue_vec = table2array(pvalue_table_refined(:,2));

        meanval_1 = table2array(pvalue_table_refined(:,5));
        meanval_2 = table2array(pvalue_table_refined(:,9));

        err_val_1 = table2array(pvalue_table_refined(:,7));
        err_val_2 = table2array(pvalue_table_refined(:,11));

        x_tick_list =strrep(table2array(pvalue_table_refined(:,1)),'_density','');

        x_tick_list = strrep(x_tick_list,'_mean','');
        x_tick_list = strrep(x_tick_list,'_median','');
        x_tick_list = strrep(x_tick_list,'_mode','');

        x_tick_list = strrep(x_tick_list,'_Mean_of_Neighbour_Density','');
        x_tick_list = strrep(x_tick_list,'_Median_of_Neighbour_Density','');
        x_tick_list = strrep(x_tick_list,'_Mode_of_Neighbour_Density','');

        x_tick_list = strrep(x_tick_list,'_Mean_of_Nearest_Neighbour_Distance','');
        x_tick_list = strrep(x_tick_list,'_Median_of_Nearest_Neighbour_Distance','');
        x_tick_list = strrep(x_tick_list,'_Mode_of_Nearest_Neighbour_Distance','');

        x_tick_list = strrep(x_tick_list,'_Mean_of_Mean_Neighbour_Distance','');
        x_tick_list = strrep(x_tick_list,'_Median_of_Mean_Neighbour_Distance','');
        x_tick_list = strrep(x_tick_list,'_Mode_of_Mean_Neighbour_Distance','');



        color_flag = table2array(pvalue_table_refined(:,13));
        K_ultivue=0;
        xtick_labels = cell(1,length(x_tick_list));
        for i = 1:length(meanval_1)
            xtick_name = char(x_tick_list{i});
            switch(color_flag(i))
                case 1
                    xtick_labels{i} = strcat('\color{blue}',32,xtick_name);
                    K_ultivue=K_ultivue+1;
                case 0
                    if(~contains(xtick_name,'Inclusive'))
                        xtick_labels{i} = strcat('\color{red}',32,xtick_name);
                    else
                        xtick_labels{i} = strcat('\color{black}',32,xtick_name);
                    end
            end
        end
        x_tick_list = xtick_labels;

        yaxisname='';

        if(contains(table2array(pvalue_table_refined(1,1)),'_density'))
            yaxisname='Cell Density (#cells/mm^2)';
        end

        if(contains(table2array(pvalue_table_refined(1,1)),'_mean'))
            yaxisname='Mean of Mean Cell Intensity';
        end

        if(contains(table2array(pvalue_table_refined(1,1)),'_median'))
            yaxisname='Median of Mean Cell Intensity';
        end

        if(contains(table2array(pvalue_table_refined(1,1)),'_mode'))
            yaxisname='Mode of Mean Cell Intensity';
        end

        if(contains(table2array(pvalue_table_refined(1,1)),'Mean_of_Neighbour_Density'))
            yaxisname='Mean of Neighbour Cell Density (#cells/mm^2)';
        end

        if(contains(table2array(pvalue_table_refined(1,1)),'Median_of_Neighbour_Density'))
            yaxisname='Median of Neighbour Cell Density (#cells/mm^2)';
        end

        if(contains(table2array(pvalue_table_refined(1,1)),'Mode_of_Neighbour_Density'))
            yaxisname='Mode of Neighbour Cell Density (#cells/mm^2)';
        end

        if(contains(table2array(pvalue_table_refined(1,1)),'Mean_of_Nearest_Neighbour_Distance'))
            yaxisname='Mean of Nearest Neighbour Distance (Micron)';
        end

        name_1 = extractAfter(cell2mat(name_list_all(4)),'N_');
        name_2 = extractAfter(cell2mat(name_list_all(8)),'N_');


        if(~contains(name_1,'+'))
            name_1=strrep( name_1,'(','_');
            name_1=strrep( name_1,')','');
        end

        if(~contains(name_2,'+'))
            name_2=strrep( name_2,'(','_');
            name_2=strrep( name_2,')','');
        end

        name_1=strrep(name_1,'Gleason_grade_3_','G3_');
        name_1=strrep(name_1,'Gleason_grade_4_','G4_');
        name_1=strrep(name_1,'Gleason_grade_5_','G5_');

        name_2=strrep(name_2,'Gleason_grade_3_','G3_');
        name_2=strrep(name_2,'Gleason_grade_4_','G4_');
        name_2=strrep(name_2,'Gleason_grade_5_','G5_');


        legend_char{1} = strcat(name_1,32,'(N=',num2str(table2array(pvalue_table_refined(1,4)),'%d'),')');
        legend_char{2} = strcat(name_2,32,'(N=',num2str(table2array(pvalue_table_refined(1,8)),'%d'),')' );

        legend_char{1}=strrep(legend_char{1},'__','_');
        legend_char{1}=strrep(legend_char{1},'_',' ');

        legend_char{2}=strrep(legend_char{2},'__','_');
        legend_char{2}=strrep(legend_char{2},'_',' ');


        model_mean = [meanval_1,meanval_2];
        model_error = [err_val_1,err_val_2];

        %barplot
        fig_bar_chart =figure();

        bar(model_mean, 'grouped');
        xticks(1:length(x_tick_list));

        if(length(x_tick_list)>30)
            set(gca,'XTickLabel',strrep(x_tick_list,'_',' '),'FontSize',10);
        else
            set(gca,'XTickLabel',strrep(x_tick_list,'_',' '),'FontSize',14);
        end
        xtickangle(45);

        hold on
        % Find the number of groups and the number of bars in each group
        ngroups = size(model_mean, 1);
        nbars = size(model_mean, 2);
        % Calculate the width for each bar group
        groupwidth = min(0.8, nbars/(nbars + 1.5));
        % Set the position of each error bar in the centre of the main bar
        % Based on barweb.m by Bolu Ajiboye from MATLAB File Exchange
        for i = 1:nbars
            % Calculate center of each bar
            x = (1:ngroups) - groupwidth/2 + (2*i-1) * groupwidth / (2*nbars);
            errorbar(x, model_mean(:,i), zeros(size(model_error(:,i))), model_error(:,i), 'k', 'linestyle', 'none');
            %         errorbar(x, model_series(:,i),model_error(:,i), 'k', 'linestyle', 'none');
        end

        ylabel(yaxisname,'FontSize',16);
        %         title(strcat('T-test with p<0.05,K=',num2str(K,'%d'),':-',32, legend_char{1},32,'vs',32,legend_char{2}),'FontSize',16);
        title({strcat('T-test with p<0.05,K=',num2str(K,'%d'),'/',num2str(K_total,'%d'),32,'and',32,'Ultivue K=',num2str(K_ultivue,'%d'),'/',num2str(K_ultivue_total,'%d'));strcat(legend_char{1},32,'vs',32,legend_char{2})},'FontSize',16);
        legend(legend_char,'FontSize',12);
        % Enlarge figure to full screen.
        set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.

        output_fig_name = strcat(output_pvalue_plot_file_name,'_bar_plot.fig');
        output_jpg_name = strcat(output_pvalue_plot_file_name,'_bar_plot.jpg');
        %         saveas(fig_bar_chart, output_fig_name);
        print(fig_bar_chart, '-djpeg',output_jpg_name, '-r400');
        fprintf('Saving the pvalue table to \n%s\n%s\n',output_fig_name,output_jpg_name);
        close all;

        fig_line_plot =figure();
        errorbar(1:length(err_val_1),meanval_1,zeros(size(err_val_1)),err_val_1,'LineWidth',2); hold on;
        errorbar(1:length(err_val_2),meanval_2,zeros(size(err_val_2)),err_val_2,'LineWidth',2);
        xticks(1:length(x_tick_list));

        for j = 1:length(meanval_2)
            pos = 0.9*max(meanval_1(j),meanval_2(j));
            text(j,pos,sprintf('p=%1.3f',pvalue_vec(j)),'VerticalAlignment','middle','HorizontalAlignment','center','FontSize',12);
        end


        if(length(x_tick_list)>30)
            set(gca,'XTickLabel',strrep(x_tick_list,'_',' '),'FontSize',10);
        else
            set(gca,'XTickLabel',strrep(x_tick_list,'_',' '),'FontSize',14);
        end
        xtickangle(45);
        ylabel(yaxisname,'FontSize',16);
        %         title({strcat('T-test with p<0.05,K=',num2str(K,'%d'),32,'and',32,'Ultivue K=',num2str(K_ultivue,'%d'));strcat(legend_char{1},32,'vs',32,legend_char{2})},'FontSize',16);
        title({strcat('T-test with p<0.05,K=',num2str(K,'%d'),'/',num2str(K_total,'%d'),32,'and',32,'Ultivue K=',num2str(K_ultivue,'%d'),'/',num2str(K_ultivue_total,'%d'));strcat(legend_char{1},32,'vs',32,legend_char{2})},'FontSize',16);

        legend(legend_char,'FontSize',12);
        grid on;

        xlim([0.5,length(err_val_1)+0.5]);

        % Enlarge figure to full screen.
        set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
        output_fig_name = strcat(output_pvalue_plot_file_name,'_line_plot.fig');
        output_jpg_name = strcat(output_pvalue_plot_file_name,'_line_plot.jpg');
        %         saveas(fig_line_plot, output_fig_name);
        print(fig_line_plot, '-djpeg',output_jpg_name, '-r400');
        fprintf('Saving the pvalue table to \n%s\n%s\n',output_fig_name,output_jpg_name);
        close all;
    else
        fprintf('Skipping the pvalue plot for K=0\n. No Significant Phenotype for this pair..\n');
    end


    if(K>10)
        pvalue_table_refined = pvalue_table_refined(1:10,:);

        pvalue_vec = table2array(pvalue_table_refined(:,2));
        meanval_1 = table2array(pvalue_table_refined(:,5));
        meanval_2 = table2array(pvalue_table_refined(:,9));
        err_val_1 = table2array(pvalue_table_refined(:,7));
        err_val_2 = table2array(pvalue_table_refined(:,11));


        x_tick_list =strrep(table2array(pvalue_table_refined(:,1)),'_density','');

        x_tick_list = strrep(x_tick_list,'_mean','');
        x_tick_list = strrep(x_tick_list,'_median','');
        x_tick_list = strrep(x_tick_list,'_mode','');

        x_tick_list = strrep(x_tick_list,'_Mean_of_Neighbour_Density','');
        x_tick_list = strrep(x_tick_list,'_Median_of_Neighbour_Density','');
        x_tick_list = strrep(x_tick_list,'_Mode_of_Neighbour_Density','');

        x_tick_list = strrep(x_tick_list,'_Mean_of_Nearest_Neighbour_Distance','');
        x_tick_list = strrep(x_tick_list,'_Median_of_Nearest_Neighbour_Distance','');
        x_tick_list = strrep(x_tick_list,'_Mode_of_Nearest_Neighbour_Distance','');

        x_tick_list = strrep(x_tick_list,'_Mean_of_Mean_Neighbour_Distance','');
        x_tick_list = strrep(x_tick_list,'_Median_of_Mean_Neighbour_Distance','');
        x_tick_list = strrep(x_tick_list,'_Mode_of_Mean_Neighbour_Distance','');



        color_flag = table2array(pvalue_table_refined(:,13));
        xtick_labels = cell(1,length(x_tick_list));
        for i = 1:length(meanval_1)
            xtick_name = char(x_tick_list{i});
            switch(color_flag(i))
                case 1
                    xtick_labels{i} = strcat('\color{blue}',32,xtick_name);
                case 0
                    if(~contains(xtick_name,'Inclusive'))
                        xtick_labels{i} = strcat('\color{red}',32,xtick_name);
                    else
                        xtick_labels{i} = strcat('\color{black}',32,xtick_name);
                    end
            end
        end
        x_tick_list = xtick_labels;


        model_mean = [meanval_1,meanval_2];
        model_error = [err_val_1,err_val_2];

        %barplot
        fig_bar_chart =figure();
        bar(model_mean, 'grouped');
        xticks(1:length(x_tick_list));
        set(gca,'XTickLabel',strrep(x_tick_list,'_',' '),'FontSize',14);
        xtickangle(45);
        hold on
        % Find the number of groups and the number of bars in each group
        ngroups = size(model_mean, 1);
        nbars = size(model_mean, 2);
        % Calculate the width for each bar group
        groupwidth = min(0.8, nbars/(nbars + 1.5));
        % Set the position of each error bar in the centre of the main bar
        % Based on barweb.m by Bolu Ajiboye from MATLAB File Exchange
        for i = 1:nbars
            % Calculate center of each bar
            x = (1:ngroups) - groupwidth/2 + (2*i-1) * groupwidth / (2*nbars);
            errorbar(x, model_mean(:,i), zeros(size(model_error(:,i))), model_error(:,i), 'k', 'linestyle', 'none');
            %         errorbar(x, model_series(:,i),model_error(:,i), 'k', 'linestyle', 'none');
        end
        ylabel(yaxisname,'FontSize',16);
        %         title(strcat('Top Ten T-test with p<0.05,K=',num2str(K,'%d'),':-',32, legend_char{1},32,'vs',32,legend_char{2}),'FontSize',16);
        %         title({strcat('Top Ten T-test with p<0.05,K=',num2str(K,'%d'),32,'and',32,'Ultivue K=',num2str(K_ultivue,'%d'));strcat(legend_char{1},32,'vs',32,legend_char{2})},'FontSize',16);
        title({strcat('\color{red} Top Ten \color{black} T-test with p<0.05,K=',num2str(K,'%d'),'/',num2str(K_total,'%d'),32,'and',32,'Ultivue K=',num2str(K_ultivue,'%d'),'/',num2str(K_ultivue_total,'%d'));strcat(legend_char{1},32,'vs',32,legend_char{2})},'FontSize',16);

        legend(legend_char,'FontSize',12);

        % Enlarge figure to full screen.
        set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.

        output_fig_name = strcat(output_pvalue_plot_file_name,'_bar_plot_top_ten.fig');
        output_jpg_name = strcat(output_pvalue_plot_file_name,'_bar_plot_top_ten.jpg');
        %         saveas(fig_bar_chart, output_fig_name);
        print(fig_bar_chart, '-djpeg',output_jpg_name, '-r400');
        fprintf('Saving the pvalue table to \n%s\n%s\n',output_fig_name,output_jpg_name);
        close all;

        fig_line_plot =figure();
        errorbar(1:length(err_val_1),meanval_1,zeros(size(err_val_1)),err_val_1,'LineWidth',2); hold on;
        errorbar(1:length(err_val_2),meanval_2,zeros(size(err_val_2)),err_val_2,'LineWidth',2);
        xticks(1:length(x_tick_list));

        for j = 1:length(meanval_2)
            pos =max(meanval_1(j)+err_val_1(j),meanval_2(j)+err_val_2(j));
            text(j,pos,sprintf('p=%1.3f',pvalue_vec(j)),'VerticalAlignment','middle','HorizontalAlignment','center','FontSize',12);
        end


        set(gca,'XTickLabel',strrep(x_tick_list,'_',' '),'FontSize',14);
        xtickangle(45);
        ylabel(yaxisname,'FontSize',16);
        %         title(strcat('Top Ten T-test with p<0.05,K=',num2str(K,'%d'),':-',32, legend_char{1},32,'vs',32,legend_char{2}),'FontSize',16);
        %         title({strcat('Top Ten T-test with p<0.05,K=',num2str(K,'%d'),32,'and',32,'Ultivue K=',num2str(K_ultivue,'%d'));strcat(legend_char{1},32,'vs',32,legend_char{2})},'FontSize',16);
        title({strcat('\color{red} Top Ten \color{black} T-test with p<0.05,K=',num2str(K,'%d'),'/',num2str(K_total,'%d'),32,'and',32,'Ultivue K=',num2str(K_ultivue,'%d'),'/',num2str(K_ultivue_total,'%d'));strcat(legend_char{1},32,'vs',32,legend_char{2})},'FontSize',16);

        legend(legend_char,'FontSize',12);
        grid on;

        xlim([0.5,length(err_val_1)+0.5]);

        % Enlarge figure to full screen.
        set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.

        output_fig_name = strcat(output_pvalue_plot_file_name,'_line_plot_top_ten.fig');
        output_jpg_name = strcat(output_pvalue_plot_file_name,'_line_plot_top_ten.jpg');
        %         saveas(fig_line_plot, output_fig_name);
        print(fig_line_plot, '-djpeg',output_jpg_name, '-r400');
        fprintf('Saving the pvalue table to \n%s\n%s\n',output_fig_name,output_jpg_name);
        close all;
    end


end




