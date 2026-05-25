%Function to parse the input table and plot bar-plots across all classes.
%INPUT:
%input_folder: Path to csv file
%phenotype_table: Already loaded table from the csv file.
%column_index_list: Column index  list on which the t-test is to be done
%kit_name: Name of kit.

%OUTPUT
%All analysis plots are saved in input_folder  according to class name
%pairs



% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020


function parse_csv_and_condensed_trend_plot(input_folder,phenotype_table,column_index_list,kit_name,class_type,detection_method_name_title,significant_phenotype_table_all_use)

    clear class_name_list;
    %     class_name_list = sort(unique( [phenotype_table.Grading]));

    switch class_type
        case 'Grading (Gleason Score)'
            %             class_name_list = sort(unique( [phenotype_table.Grading]));
            class_name_list{1} = '6(3+3)';
            class_name_list{2} = '7(3+4)';
            class_name_list{3} = '7(4+3)';
            class_name_list{4} = '9(4+5)';
            %We skip others as their N<5;
        case 'HE Prediction'
            %             class_name_list = sort(unique( [phenotype_table.Grading]));
            class_name_list{1} = 'HE_Stroma';
            class_name_list{2} = 'HE_Normal';
            class_name_list{3} = 'HE_G3';
            class_name_list{4} = 'HE_G4';
            class_name_list{5} = 'HE_G5';

        case 'Metastasis'
            class_name_list{1} = 'No_Metastasis';
            class_name_list{2} = 'Metastasis';

        case 'Recurrence'
            class_name_list{1} = 'No_Local_recurrence';
            class_name_list{2} = 'Local_recurrence';

    end


    switch kit_name
        case 'All_kits_density'
            unit = 'Cell Density (#cells/mm^2)';

        case 'All_kits_spatial_mean_of_mean'
            unit = 'Mean of Mean Neighbour Distance (Micron)';

        case 'All_kits_spatial_mean_of_min'
            unit ='Mean of Nearest Neighbour Distance (Micron)';

        case 'All_kits_spatial_mean_of_neighbour_density_mm'
            unit = 'Mean of Neighbour Density (#cells/mm^2)';
    end

    threshold_type_header_legend = strcat(class_type,':',32,'N, (Mean, Standard Error)');
    %     threshold_type_header_legend = {class_type;'N, (Mean, Standard Error)'};


    for class_index_1 = 1:length(class_name_list)

        class_name_1= cell2mat(class_name_list(class_index_1));

        switch class_type
            case 'Grading (Gleason Score)'
                switch kit_name
                    case {'All_kits','All_kits_density','All_kits_mean','All_kits_median','All_kits_mode', ...
                            'All_kits_spatial_median_of_min','All_kits_spatial_mode_of_min',  'All_kits_spatial_mean_of_mean',...
                            'All_kits_spatial_mean_of_min','All_kits_spatial_mean_of_neighbour_density_mm','All_kits_spatial_median_of_neighbour_density_mm'}
                        rows_index = (string(cell2mat(phenotype_table.Grading)) == string(class_name_1));
                    case {'All_kits_merged', 'All_kits_merged_mean','All_kits_merged_median','All_kits_merged_mode' ,...
                            'All_kits_merged_spatial_median_of_min','All_kits_merged_spatial_mode_of_min',  'All_kits_merged_spatial_mean_of_mean',...
                            'All_kits_merged_spatial_mean_of_min','All_kits_merged_spatial_mean_of_neighbour_density_mm','All_kits_merged_spatial_median_of_neighbour_density_mm'}
                        rows_index = (string(phenotype_table.Grading) == string(class_name_1));
                end

            case 'HE Prediction'
                switch kit_name
                    case {'All_kits','All_kits_density','All_kits_mean','All_kits_median','All_kits_mode', ...
                            'All_kits_spatial_median_of_min','All_kits_spatial_mode_of_min',  'All_kits_spatial_mean_of_mean',...
                            'All_kits_spatial_mean_of_min','All_kits_spatial_mean_of_neighbour_density_mm','All_kits_spatial_median_of_neighbour_density_mm'}
                        rows_index = (string(phenotype_table.Grading) == string(class_name_1));
                    case {'All_kits_merged', 'All_kits_merged_mean','All_kits_merged_median','All_kits_merged_mode' ,...
                            'All_kits_merged_spatial_median_of_min','All_kits_merged_spatial_mode_of_min',  'All_kits_merged_spatial_mean_of_mean',...
                            'All_kits_merged_spatial_mean_of_min','All_kits_merged_spatial_mean_of_neighbour_density_mm','All_kits_merged_spatial_median_of_neighbour_density_mm'}

                        rows_index = (string(cell2mat(phenotype_table.Grading)) == string(class_name_1));
                end
            case 'Metastasis'

                if(contains(class_name_1,'No_Metastasis'))
                    rows_index = (string(cell2mat(phenotype_table.Metastasis)) == "N");
                else
                    rows_index = (string(cell2mat(phenotype_table.Metastasis)) == "Y");
                end


            case 'Recurrence'

                if(contains(class_name_1,'No_Local_recurrence'))
                    rows_index = (string(cell2mat(phenotype_table.Local_recurrence)) == "N");
                else
                    rows_index = (string(cell2mat(phenotype_table.Local_recurrence)) == "Y");
                end

        end
        features_table{class_index_1} = phenotype_table(rows_index,:);
    end

    switch class_type
        case {'Recurrence','Metastasis'}
            folder_root_plot = strcat(input_folder, kit_name,'_Metastasis_Recurrence');
        otherwise
            folder_root_plot = strcat(input_folder, kit_name);
    end


    if(~isfolder(folder_root_plot))
        mkdir(folder_root_plot);
    end

    for index=column_index_list
        column_name = char(phenotype_table.Properties.VariableNames(index));


        if(contains(column_name,'pair'))
            kit_name2 = extractBefore(column_name,'_phenotype_pair_id_');
            stat_name = extractAfter(extractAfter(column_name,'_phenotype_pair_id_'),'_');
            string_search = extractBefore(column_name,stat_name);
            string_search = string_search(1:end-1);
            [phenotype_pair_name_clist, phenotype_pair_placeholder_list] = get_phenotype_pair_names(kit_name2);
            spatial_pair_index = find(phenotype_pair_placeholder_list == string_search);
            column_name = strcat(kit_name2,'_',phenotype_pair_name_clist(spatial_pair_index),'_',stat_name);
            column_name =  strrep(column_name,'_positive','');
        end

        switch kit_name
            case 'All_kits_density'
                rows_index = (string(significant_phenotype_table_all_use.Phenotype_Name) == string(column_name));

            otherwise
                significant_phenotype_table_all_use.Phenotype_Name_trunc = extractBefore(significant_phenotype_table_all_use.Phenotype_Name,'_Mean_of');
                column_name_search = extractBefore(column_name,'_mean_of');
                rows_index = (string(significant_phenotype_table_all_use.Phenotype_Name_trunc) == string(column_name_search));
        end


        clear pvalue_pair_list ;
        pvalue_pair_list_counter = 0;
        if(sum(rows_index(:))>0)
            significant_phenotype_table = significant_phenotype_table_all_use(rows_index,:);
            name_list  = significant_phenotype_table.Properties.VariableNames;
            switch class_type
                case 'Grading (Gleason Score)'
                    %Go through 2:7
                    for col_index = 2:7
                        pvalue =table2array(significant_phenotype_table(1,col_index));
                        if(~isnan(pvalue))

                            pair_name = char(extractAfter(name_list(col_index),'Pvalue_'));
                            pair_name=  strrep(pair_name,')_',')_vs_');

                            pvalue_pair_list{pvalue_pair_list_counter+1} = strcat(pair_name,'_,_p=',num2str(pvalue,'%1.6f'));
                            pvalue_pair_list_counter = pvalue_pair_list_counter+1;
                        end
                    end
                case 'HE Prediction'
                    %Go through 8:end
                    for col_index = 8:17%width(significant_phenotype_table)-1
                        pvalue =table2array(significant_phenotype_table(1,col_index));
                        if(~isnan(pvalue))

                            pair_name = char(extractAfter(name_list(col_index),'Pvalue_'));
                            pair_name= strrep(pair_name,'3_H','3 vs H');
                            pair_name= strrep(pair_name,'4_H','4 vs H');
                            pair_name= strrep(pair_name,'5_H','5 vs H');
                            pair_name= strrep(pair_name,'l_H','l vs H');
                            pvalue_pair_list{pvalue_pair_list_counter+1} = strcat(pair_name,'_,_p=',num2str(pvalue,'%1.6f'));
                            pvalue_pair_list_counter = pvalue_pair_list_counter+1;
                        end
                    end

                case 'Recurrence'
                    %Go through 18
                    for col_index = [18]%width(significant_phenotype_table)-1
                        pvalue =table2array(significant_phenotype_table(1,col_index));
                        if(~isnan(pvalue))

                            pair_name = char(extractAfter(name_list(col_index),'Pvalue_'));

                            pair_name= strrep(pair_name,'e_N','e vs N');

                            pvalue_pair_list{pvalue_pair_list_counter+1} = strcat(pair_name,'_,_p=',num2str(pvalue,'%1.6f'));
                            pvalue_pair_list_counter = pvalue_pair_list_counter+1;
                        end
                    end

                case 'Metastasis'
                    %Go through 19
                    for col_index = [19]%width(significant_phenotype_table)-1
                        pvalue =table2array(significant_phenotype_table(1,col_index));
                        if(~isnan(pvalue))
                            pair_name = char(extractAfter(name_list(col_index),'Pvalue_'));
                            pair_name= strrep(pair_name,'s_N','s vs N');
                            pvalue_pair_list{pvalue_pair_list_counter+1} = strcat(pair_name,'_,_p=',num2str(pvalue,'%1.6f'));
                            pvalue_pair_list_counter = pvalue_pair_list_counter+1;
                        end
                    end
            end


            fprintf('Class: %s, Feature Type:%s,  Feature: %s .\n',class_type,unit, column_name);


            noofpat = [];
            meanval = [];
            stderr = [];
            box_data_x=[];
            median_vec = [];
            for class_index_1 = 1:length(class_name_list)
                class_data{class_index_1} =  table2array(rmmissing(features_table{class_index_1}(:,index)));
                noofpat = [noofpat, length(class_data{class_index_1}) ];
                meanval = [meanval, mean(class_data{class_index_1}) ];
                stderr = [stderr, std(class_data{class_index_1})/sqrt(length(class_data{class_index_1})) ];
                box_data_x = [box_data_x; class_data{class_index_1}];
                median_vec = [median_vec, median(class_data{class_index_1}) ];
            end

            meanval = diag(meanval);

            %Plotting bar plots for both classes


            class_name_list=strrep(class_name_list,'Gleason_grade_3_','G3_');
            class_name_list=strrep(class_name_list,'Gleason_grade_4_','G4_');
            class_name_list=strrep(class_name_list,'Gleason_grade_5_','G5_');
            class_name_list=strrep(class_name_list,'__','_');
            class_name_list=strrep(class_name_list,'_',' ');

            %         fig_bar_chart=figure(1);
            %         bar_plot = bar(meanval,'stack','LineWidth',1);
            %         set(bar_plot(1),'FaceColor','w','EdgeColor','k');
            %         set(bar_plot(2),'FaceColor',[0.5 0.5 0.5],'EdgeColor','k');
            %         set(gca,'XTickLabel',{class_name_1 class_name_2},'FontSize',12);
            %         set(gca,'XTickLabel',class_name_list','FontSize',9);
            %         if(length(class_name_list)>30)
            %             xtickangle(45);
            %         end
            box_data_g=[];
            legend_list = class_name_list';%class_name_list';
            clear legend_list_char;
            for j = 1:length(meanval)
                %             text(j,meanval(j,j)*0.7,sprintf('N=%d',noofpat(j)),'VerticalAlignment','middle','HorizontalAlignment','center','FontSize',9);
                %             text(j,meanval(j,j)*0.9,sprintf('N=%d\n(%.2f,%.2f)',noofpat(j), meanval(j,j),stderr(j)),'VerticalAlignment','middle','HorizontalAlignment','center','FontSize',12);

                legend_list_char{j}= strcat(cell2mat(legend_list(j)),',N=',num2str(noofpat(j),'%d'),',(', num2str(meanval(j,j),'%2.2f'),',', num2str(stderr(j),'%2.2f'),')');
                g_temp = repmat({cell2mat(legend_list(j))},noofpat(j),1);
                box_data_g = [box_data_g; g_temp];
            end
            font_size=11;
            font_size2=16;

            yaxisname = strrep(column_name,'_',' ');

            if(contains(yaxisname,'of'))
                font_size=8;
                font_size2=10;
            end
            yaxisname = check_pair_name(yaxisname);


            switch kit_name
                case 'All_kits_density'
                    yaxisname =strcat(extractBefore(yaxisname,' density'),32, 'Cell Density (#cells/mm^2)');
            end

            %         ylabel(yaxisname,'FontSize',font_size);
            %         xlabel(class_type);
            %         title({detection_method_name_title;sprintf('%s ',yaxisname)},'FontSize',14);
            %         hold on;
            %         errorbar(1:length(class_name_list),diag(meanval),zeros(size(stderr)),stderr,'k','linestyle','none'); hold on;

            y_val = diag(meanval);
            y_val = y_val(:)';
            y_val_max = y_val + stderr;
            y_val_min = y_val;
            x_min = 0;
            x_max = length(class_name_list)+1;
            y_min = 0.5*min(y_val_min);
            y_max = 1.05*max(y_val_max);
            if(int16(y_max)==int16(y_min) ) %all is zero
                y_max =max(y_max,y_min+0.01);
            end
            axes_lim=[double(x_min) double(x_max) double(y_min) double(y_max)];
            %             axis(axes_lim);
            % Enlarge figure to full screen.
            %         set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
            %         hleg=legend(legend_list_char);
            %         title(hleg, threshold_type_header_legend);
            %         legend(legend_list_char,'Location','southoutside','NumColumns',2,'FontSize',6);
            %         print(fig_bar_chart, '-djpeg',strcat(folder_root_plot,'\Barplot_phenotype_',column_name,'.jpg'), '-r400');

            %         fig_line_plot = figure(2);
            %         plot(1:length(class_name_list),diag(meanval),'-ko','LineWidth',2,'MarkerSize',2); hold on;
            %         errorbar(1:length(class_name_list),diag(meanval),zeros(size(stderr)),stderr,'k','LineWidth',2,'MarkerSize',2); hold on;
            %         for j = 1:length(meanval)
            %             text(j,meanval(j,j)*0.9,sprintf('N=%d\n(%.2f,%.2f)',noofpat(j), meanval(j,j),stderr(j)),'VerticalAlignment','middle','HorizontalAlignment','center','FontSize',12);
            %         end
            %         ylabel(yaxisname,'FontSize',font_size);
            %         xlabel(class_type);
            %         title({detection_method_name_title;sprintf('%s ',yaxisname)},'FontSize',14);
            %         xticks(1:length(class_name_list));
            %         set(gca,'XTickLabel',class_name_list','FontSize',9);
            %         if(length(class_name_list)>30)
            %             xtickangle(45);
            %         end
            %
            %         y_min = 0.75*min(y_val_min);
            %         if(int16(y_max)==int16(y_min) ) %all is zero
            %             y_max =max(y_max,y_min+0.01);
            %         end
            %         axes_lim=[double(0.7) double(length(class_name_list)+0.5) double(y_min) double(y_max)];
            %         axis(axes_lim);
            %         % Enlarge figure to full screen.
            %         set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
            %         legend(yaxisname);
            %         %          legend(yaxisname,'Location','southoutside','NumColumns',2,'FontSize',6);
            %         print(fig_line_plot, '-djpeg',strcat(folder_root_plot,'\Lineplot_phenotype_',column_name,'.jpg'), '-r400');
            %


            %             Now boxplot
            close all;
            figure_box_plot = figure(1);
            boxplot(box_data_x,box_data_g,'LabelOrientation','horizontal');         hold on;
            % Enlarge figure to full screen.
            set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
            set(findobj(gca,'Type','text'),'FontSize',16); %Label

            for j = 1:length(meanval)
                text(j,(stderr(j)+meanval(j,j))*1.1,sprintf('N=%d\n(%2.2f,%2.2f)',noofpat(j),meanval(j,j),stderr(j)),'VerticalAlignment','middle','HorizontalAlignment','center','FontSize',9);
            end

            % %             For scatterplot along with boxplots
            [C, ~, ic]= unique([box_data_g],'stable');


            % %             All groups in Scatterplot have same color
            %             scatter(ic,box_data_x,'filled','MarkerFaceAlpha',0.6','jitter','on','jitterAmount',0.15);


            jitterAmount = 0.15;
            jitterValuesX = 2*(rand(size(ic))-0.5)*jitterAmount;   % +/-jitterAmount max
            gscatter_colormap = 0.6*jet(max(ic(:)));

            ic_plot = ic+jitterValuesX;
            box_data_x_plot = box_data_x;
            idx_ultivue_appended =ic;
            gscatter_colormap_appended=gscatter_colormap;

            next_index = max(unique(ic));
            %     next_centroid = [NaN,NaN]; %NaN
            next_color = [1 1 1]; %white

            for extra_legend = 1:pvalue_pair_list_counter
                ic_plot = [ic_plot;NaN];
                box_data_x_plot = [box_data_x_plot;NaN];
                idx_ultivue_appended = [idx_ultivue_appended;next_index+extra_legend];
                gscatter_colormap_appended = [gscatter_colormap_appended;next_color];
                legend_list_char{length(meanval)+extra_legend} = strrep(pvalue_pair_list{extra_legend},'_',' ');
            end

            gscatter(ic_plot,box_data_x_plot,idx_ultivue_appended,gscatter_colormap_appended);

            %
            %             %Put extra points here  to put into the legend
            %             for extra_legend = 1:pvalue_pair_list_counter
            %                                 legend_list_char{length(meanval)+extra_legend} = strrep(pvalue_pair_list{extra_legend},'_',' ');
            %             end
            hold on;
            plot(1:length(class_name_list),diag(meanval),'-ko','LineWidth',2,'MarkerSize',2); hold on;
            %             errorbar(1:length(class_name_list),diag(meanval),zeros(size(stderr)),stderr,'k','LineWidth',2,'MarkerSize',2); hold on;
            errorbar(1:length(class_name_list),diag(meanval),stderr,stderr,'k','LineWidth',2,'MarkerSize',2); hold on;
            grid on;

            %             switch kit_name
            %                 case 'All_kits_density'
            %                     ylabel(yaxisname,'FontSize',font_size2);
            %                 otherwise
            %                     ylabel(unit,'FontSize',font_size2);
            %             end
            %             ylabel(yaxisname,'FontSize',font_size2);
            ylabel(unit,'FontSize',font_size2);

            xlabel(class_type);
            title({detection_method_name_title;sprintf('%s ',yaxisname)},'FontSize',font_size2-2);
            %         title(sprintf('%s ',yaxisname),'FontSize',font_size2-2);
            y_min = 0.9*min(box_data_x(:));
            if(~(y_min>0))
                y_min= -0.01;
            end

            y_max = 1.1*max(box_data_x(:));
            ylim([y_min,max(y_min+0.01,y_max)]);
            legend_list_char_b = legend_list_char;
            legend_list_char_b {length(legend_list_char_b)+1} = 'Mean';
            hleg=legend(legend_list_char_b,'Location','southoutside','NumColumns',4);
            title(hleg, threshold_type_header_legend);
            print(figure_box_plot, '-djpeg',strcat(folder_root_plot,'\Condensed_Boxplot_phenotype_',column_name,'.jpg'), '-r400');

            %             set(gca, 'YScale', 'log')
            %             ylabel(strcat(unit,': Logscale'),'FontSize',font_size2-2);
            %             print(figure_box_plot, '-djpeg',strcat(folder_root_plot,'\Condensed_log_Boxplot_phenotype_',column_name,'.jpg'), '-r400');
            %


            %Violin Plot
            %Now violinplot
            figure_violin_plot = figure(2);
            %             violinplot(box_data_x,box_data_g,'GroupOrder',class_name_list);         hold on;


            violins = violinplot(box_data_x,box_data_g,'GroupOrder',class_name_list);         hold on;

            %             h=gscatter(ic_plot,box_data_x_plot,idx_ultivue_appended,gscatter_colormap_appended);
            for violin_index = 1:length(violins)
                violins(violin_index).ScatterPlot.MarkerEdgeColor = gscatter_colormap(violin_index,:);
                violins(violin_index).ScatterPlot.MarkerFaceColor = gscatter_colormap(violin_index,:);
                violins(violin_index).ScatterPlot.MarkerFaceAlpha = 0.9;
                violins(violin_index).ScatterPlot.MarkerEdgeAlpha = 0.9;
            end
            NaN_appended=[];
            idx_appended=[];
            next_centroid = [NaN,NaN]; %NaN
            for violin_index = 1:max(idx_ultivue_appended(:))  %length(violins)
                NaN_appended = [NaN_appended;next_centroid ];
                idx_appended = [idx_appended;violin_index];
            end
            %For median line plot
            NaN_appended = [NaN_appended;next_centroid ];
            idx_appended = [idx_appended;violin_index+1];
            gscatter_colormap_appended = [gscatter_colormap_appended;[0 0 0] ];
            h=gscatter(NaN_appended(:,1),NaN_appended(:,2),idx_appended,gscatter_colormap_appended,'.',20);



            % Enlarge figure to full screen.
            set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
            set(findobj(gca,'Type','text'),'FontSize',16); %Label
            grid on;
            for j = 1:length(meanval)
                text(j,(stderr(j)+meanval(j,j))*1.1,sprintf('N=%d\n(%2.2f,%2.2f)',noofpat(j),meanval(j,j),stderr(j)),'VerticalAlignment','middle','HorizontalAlignment','center','FontSize',9);
            end
            hold on;
            plot(1:length(class_name_list),median_vec,'-ko','LineWidth',2,'MarkerSize',2); hold on;

            legend_list_char {length(legend_list_char)+1} = 'Median';

            ylabel(unit,'FontSize',font_size2);

            xlabel(class_type);
            title({detection_method_name_title;sprintf('%s ',yaxisname)},'FontSize',font_size2-2);
            %         title(sprintf('%s ',yaxisname),'FontSize',font_size2-2);
            y_min = 0.9*min(box_data_x(:));
            if(~(y_min>0))
                y_min= -0.01;
            end

            y_max = 1.1*max(box_data_x(:));
            ylim([y_min,max(y_min+0.01,y_max)]);

            hleg=legend(h,legend_list_char,'Location','southoutside','NumColumns',4);
            title(hleg, threshold_type_header_legend);
            print(figure_violin_plot, '-djpeg',strcat(folder_root_plot,'\Condensed_Violinplot_phenotype_',column_name,'.jpg'), '-r400');

            close all;
            fprintf('Class: %s, Feature Type:%s,  Feature: %s .\n',class_type,unit, column_name);
        else
            fprintf('Not Significant-->\nClass: %s, Feature Type:%s,  Feature: %s .\n\n',class_type,unit, column_name);
        end
    end
end