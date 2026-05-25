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


function parse_csv_and_trend_plot(input_folder,phenotype_table,column_index_list,kit_name,class_type,detection_method_name_title)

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

    for class_index_1 = 1:length(class_name_list)

        class_name_1= cell2mat(class_name_list(class_index_1));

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
        features_table{class_index_1} = phenotype_table(rows_index,:);
    end



    folder_root_plot = strcat(input_folder, kit_name);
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

        fprintf('Class: %s, Feature Type:%s,  Feature: %s .\n',class_type,unit, column_name);


        noofpat = [];
        meanval = [];
        stderr = [];
        box_data_x=[];
        for class_index_1 = 1:length(class_name_list)
            class_data{class_index_1} =  table2array(rmmissing(features_table{class_index_1}(:,index)));
            noofpat = [noofpat, length(class_data{class_index_1}) ];
            meanval = [meanval, mean(class_data{class_index_1}) ];
            stderr = [stderr, std(class_data{class_index_1})/sqrt(length(class_data{class_index_1})) ];
            box_data_x = [box_data_x; class_data{class_index_1}];
        end

        meanval = diag(meanval);

        %Plotting bar plots for both classes

        fig_bar_chart=figure();
        class_name_list=strrep(class_name_list,'Gleason_grade_3_','G3_');
        class_name_list=strrep(class_name_list,'Gleason_grade_4_','G4_');
        class_name_list=strrep(class_name_list,'Gleason_grade_5_','G5_');
        class_name_list=strrep(class_name_list,'__','_');
        class_name_list=strrep(class_name_list,'_',' ');

        bar_plot = bar(meanval,'stack','LineWidth',1);
        %         set(bar_plot(1),'FaceColor','w','EdgeColor','k');
        %         set(bar_plot(2),'FaceColor',[0.5 0.5 0.5],'EdgeColor','k');
        %         set(gca,'XTickLabel',{class_name_1 class_name_2},'FontSize',12);
        set(gca,'XTickLabel',class_name_list','FontSize',9);
        if(length(class_name_list)>30)
            xtickangle(45);
        end
        box_data_g=[];
        legend_list = class_name_list';%class_name_list';
        for j = 1:length(meanval)
%             text(j,meanval(j,j)*0.7,sprintf('N=%d',noofpat(j)),'VerticalAlignment','middle','HorizontalAlignment','center','FontSize',9);
            text(j,meanval(j,j)*0.9,sprintf('N=%d\n(%.2f,%.2f)',noofpat(j), meanval(j,j),stderr(j)),'VerticalAlignment','middle','HorizontalAlignment','center','FontSize',12);
            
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

        ylabel(yaxisname,'FontSize',font_size);
        xlabel(class_type);
        title({detection_method_name_title;sprintf('%s ',yaxisname)},'FontSize',14);
        hold on;
        errorbar(1:length(class_name_list),diag(meanval),zeros(size(stderr)),stderr,'k','linestyle','none'); hold on;
        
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
        axis(axes_lim);
        % Enlarge figure to full screen.
        set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
        hleg=legend(legend_list_char);
        title(hleg, threshold_type_header_legend);
%         legend(legend_list_char,'Location','southoutside','NumColumns',2,'FontSize',6);
        print(fig_bar_chart, '-djpeg',strcat(folder_root_plot,'\Barplot_phenotype_',column_name,'.jpg'), '-r400');

        fig_line_plot = figure(2);
        plot(1:length(class_name_list),diag(meanval),'-ko','LineWidth',2,'MarkerSize',2); hold on;
        errorbar(1:length(class_name_list),diag(meanval),zeros(size(stderr)),stderr,'k','LineWidth',2,'MarkerSize',2); hold on;
        for j = 1:length(meanval)
            text(j,meanval(j,j)*0.9,sprintf('N=%d\n(%.2f,%.2f)',noofpat(j), meanval(j,j),stderr(j)),'VerticalAlignment','middle','HorizontalAlignment','center','FontSize',12);
        end
        ylabel(yaxisname,'FontSize',font_size);
        xlabel(class_type);
        title({detection_method_name_title;sprintf('%s ',yaxisname)},'FontSize',14);
        xticks(1:length(class_name_list));
        set(gca,'XTickLabel',class_name_list','FontSize',9);
        if(length(class_name_list)>30)
            xtickangle(45);
        end

        y_min = 0.75*min(y_val_min);
        if(int16(y_max)==int16(y_min) ) %all is zero
            y_max =max(y_max,y_min+0.01);
        end
        axes_lim=[double(0.7) double(length(class_name_list)+0.5) double(y_min) double(y_max)];
        axis(axes_lim);
        % Enlarge figure to full screen.
        set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
        legend(yaxisname);
        %          legend(yaxisname,'Location','southoutside','NumColumns',2,'FontSize',6);
        print(fig_line_plot, '-djpeg',strcat(folder_root_plot,'\Lineplot_phenotype_',column_name,'.jpg'), '-r400');



        %Now boxplot
        figure_box_plot = figure(3);
        boxplot(box_data_x,box_data_g,'LabelOrientation','horizontal');         hold on;
        % Enlarge figure to full screen.
        set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
        set(findobj(gca,'Type','text'),'FontSize',16); %Label

        for j = 1:length(meanval)
            text(j,meanval(j,j)*1.1,sprintf('N=%d\n(%2.2f,%2.2f)',noofpat(j),meanval(j,j),stderr(j)),'VerticalAlignment','middle','HorizontalAlignment','center','FontSize',9);
        end

        %For scatterplot along with boxplots
        [C, ~, ic]= unique([box_data_g],'stable');
        scatter(ic,box_data_x,'filled','MarkerFaceAlpha',0.6','jitter','on','jitterAmount',0.15);

        grid on;
        ylabel(yaxisname,'FontSize',font_size2);
        xlabel(class_type);
        title({detection_method_name_title;sprintf('%s ',yaxisname)},'FontSize',font_size2-2);
        %         title(sprintf('%s ',yaxisname),'FontSize',font_size2-2);
        y_min = 0.7*min(box_data_x(:));
        y_max = 1.1*max(box_data_x(:));
        ylim([y_min,max(y_min+0.01,y_max)]);
   
        print(figure_box_plot, '-djpeg',strcat(folder_root_plot,'\Boxplot_phenotype_',column_name,'.jpg'), '-r400');
        close all;
        fprintf('Class: %s, Feature Type:%s,  Feature: %s .\n',class_type,unit, column_name);
    end
end