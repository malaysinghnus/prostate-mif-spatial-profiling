%Function to parse the input table and plot bar-plots across all classes.
%INPUT:
%input_folder: Path to csv file
%phenotype_table: Already loaded table from the csv file.
%column_index_list: Column index  list on which the t-test is to be done
%OUTPUT
%All analysis plots are saved in input_folder  according to class name pairs

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020


function plot_fig4_violins_tissue(plot_path,phenotype_table,column_index,xaxisname,yaxisname,title_name)


    tStart_all=tic;
    
    phenotype_table_temp = phenotype_table(:, [1,column_index]) ;
    phenotype_table_temp  = [phenotype_table_temp  table(phenotype_table.model, 'VariableNames', {'Grouping'}) ];
    phenotype_table_temp =sortrows(phenotype_table_temp,'Grouping','ascend');
    writetable(phenotype_table_temp,strrep(plot_path,'.jpg','_data.csv'));

   
    class_name_list = sort(unique( [phenotype_table.model]));
    class_name_list= class_name_list([5,4,1:3]);

    for class_index_1 = 1:length(class_name_list)
        class_name_1= class_name_list(class_index_1);
        rows_index = (string(phenotype_table.model) == string(class_name_1));
        features_table{class_index_1} = phenotype_table(rows_index,:);
    end
    
    
    column_name = char(phenotype_table.Properties.VariableNames(column_index));
    fprintf('Column Name: %s.\n',column_name);
    noofpat = [];
    meanval = [];
    median_vec = [];
    stderr = [];
    box_data_x=[];
    for class_index_1 = 1:length(class_name_list)
        class_data{class_index_1} =  table2array(rmmissing(features_table{class_index_1}(:,column_index)));
        noofpat = [noofpat, length(class_data{class_index_1}) ];
        meanval = [meanval, mean(class_data{class_index_1}) ];
        stderr = [stderr, std(class_data{class_index_1})/sqrt(length(class_data{class_index_1})) ];
        box_data_x = [box_data_x; class_data{class_index_1}];
        median_vec = [median_vec, median(class_data{class_index_1}) ];
    end
    
    meanval = diag(meanval);
    
    
    box_data_g=[];
    legend_list_c = string(class_name_list');

    legend_list{1} = 'Stroma';
    legend_list{2} = 'Normal';
    legend_list{3} = 'Gleason 3';
    legend_list{4} = 'Gleason 4';
    legend_list{5} = 'Gleason 5';
    clear legend_list_char
    for j = 1:length(meanval)
        text(j,meanval(j,j)*0.7,sprintf('N=%d',noofpat(j)),'VerticalAlignment','middle','HorizontalAlignment','center','FontSize',9);
        legend_list_char{j}= strcat(legend_list{j},',N=',num2str(noofpat(j),'%d'),',(', num2str(meanval(j,j),'%2.2f'),',', num2str(stderr(j),'%2.2f'),')');
        g_temp = string(repmat({legend_list_c(j)},noofpat(j),1));
        box_data_g = [box_data_g; g_temp];
    end
    
     
        
    %'VariableNames', Table_header);

    %For scatterplot along with boxplots
    [C, ~, ic]= unique([box_data_g],'stable');
%     jitterAmount = 0.15;
%     jitterValuesX = 2*(rand(size(ic))-0.5)*jitterAmount;   % +/-jitterAmount max
    gscatter_colormap = 0.6*jet(max(ic(:)));
    idx_ultivue_appended =ic;
    gscatter_colormap_appended=gscatter_colormap;
    close all;
    figure_violinplot = figure(4);
   
    violins = violinplot(box_data_x,box_data_g,'GroupOrder',class_name_list);         hold on;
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
    
    hold on;
    
    % Enlarge figure to full screen.
    set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
    set(findobj(gca,'Type','text'), 'FontSize',20); %Label
    for j = 1:length(meanval)
        text(j,meanval(j,j)*1.1,sprintf('N=%d\n(%2.2f,%2.2f)',noofpat(j),meanval(j,j),stderr(j)),'VerticalAlignment','middle','HorizontalAlignment','center','FontSize',9);
    end
    plot(1:length(class_name_list),median_vec,'-ko','LineWidth',2,'MarkerSize',2); hold on;
    
    legend_list_char {length(legend_list_char)+1} = 'Median';
    grid on;
    ylabel(yaxisname, 'FontSize',20);
    title(title_name, 'FontSize',20);
    xlabel(xaxisname, 'FontSize',20);
    hold on;
    y_min = 0.9*min(box_data_x(:));
    y_max = 1.05*max(box_data_x(:));
    ylim([y_min,max(y_min+0.01,y_max)]);

    legend_list = get(gca,'XTickLabel');
    legend_list{1} = 'Stroma';
    legend_list{2} = 'Normal';
    legend_list{3} = 'Gleason 3';
    legend_list{4} = 'Gleason 4';
    legend_list{5} = 'Gleason 5';
    set(gca,'XTickLabel',legend_list,'FontSize',18);


        a = get(gca,'YTickLabel');
    set(gca,'YTickLabel',a,'FontSize',18);


     hleg=legend(h,legend_list_char,'Location','southoutside','NumColumns',4, 'FontSize',20);
%     hleg=legend(h,legend_list_char,'Location','best', 'FontSize',20);
    title(hleg, strcat(xaxisname,':-',32,'N(Mean,Standard Error)'), 'FontSize',20);
    %         print(figure_violinplot, '-djpeg',strcat(folder_root_plot,'\Violinplot_',column_name,'_grouped.jpg'), '-r400');
    exportgraphics(figure_violinplot, plot_path);
    
    
    close all;
    
    
    tEnd = toc(tStart_all);
    fprintf('\nPlots done in %d hours %d minutes and %2.2f seconds\n', floor(tEnd/3600),floor(rem(tEnd,3600)/60), rem(tEnd,60));
end