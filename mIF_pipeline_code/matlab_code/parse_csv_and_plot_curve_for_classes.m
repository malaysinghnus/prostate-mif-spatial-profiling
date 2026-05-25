%Function to parse the input table and grading signature across input classes.
%INPUT:
%input_folder: Path to csv file
%phenotype_table: Already loaded table from the csv file.
%column_index_list: Column index  list on which the t-test is to be done
%kit_name: Name of kit.
%class_name_list: List of gradings we want to visualize
%suffix: Suffix for plot file name 
%kit_title: Kit title 
%color_flag: vector to identify phenotype type 

%OUTPUT
%All analysis plots are saved in input_folder  according to class name
%pairs

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function parse_csv_and_plot_curve_for_classes(input_folder,phenotype_table,column_index_list,kit_name,class_name_list,suffix,kit_title,color_flag)

    for class_index_1 = 1:length(class_name_list)
        class_name_1= class_name_list(class_index_1);
        rows_index = (string(cell2mat(phenotype_table.Grading)) == string(class_name_1));
        features_table{class_index_1} = phenotype_table(rows_index,:);
    end
    class_name_list{end+1}='All';
    features_table{end+1} = phenotype_table;


    folder_root = strcat(input_folder, kit_name);
    folder_root_plot = strcat(folder_root, filesep, 'class_plots');

    if(~isfolder(folder_root))
        mkdir(folder_root);
    end
    if(~isfolder(folder_root_plot))
        mkdir(folder_root_plot);
    end

    fig_curve=figure();
    %
    %     %     newDefaultColors = jet(length(class_name_list));
    %     [newDefaultColors,~]=colorGradient([0 1 1 ],[1 0 1],length(class_name_list)-2);
    %     newDefaultColors = [0 1 0 ; newDefaultColors;[1 0 0]]; %Adding Green as top most color and Red as the bottom color

    %     newDefaultColors = jet(length(class_name_list));
    [newDefaultColors,~]=colorGradient([0 1 1 ],[0 0 1],length(class_name_list)-3);
    newDefaultColors = [0 1 0 ; newDefaultColors;[1 0 0];[0 0 0]]; %Adding Green as top most color and Red,black as the bottom color
    set(gca, 'ColorOrder', newDefaultColors, 'NextPlot', 'replacechildren');


    meanval_all = [];
    stderr_all = [];

    for class_index_1 = 1:length(class_name_list)
        noofpat = [];
        meanval = [];
        stderr = [];
        for column_index=column_index_list
            column_name = char(phenotype_table.Properties.VariableNames(column_index));
            class_data{class_index_1} =  table2array(rmmissing(features_table{class_index_1}(:,column_index)));
            noofpat = [noofpat, length(class_data{class_index_1}) ];
            meanval = [meanval, mean(class_data{class_index_1}) ];
            meanval_all = [meanval_all, mean(class_data{class_index_1}) ];
            stderr = [stderr, std(class_data{class_index_1})/sqrt(length(class_data{class_index_1})) ];
            stderr_all = [stderr_all, std(class_data{class_index_1})/sqrt(length(class_data{class_index_1})) ];
        end
        %         meanval = diag(meanval);

        if(contains(class_name_list(class_index_1),'All'))
            errorbar(1:length(column_index_list),meanval,zeros(size(stderr)),stderr,'LineWidth',2,'LineStyle','-.','Marker','o'); hold on;
        else
            errorbar(1:length(column_index_list),meanval,zeros(size(stderr)),stderr,'LineWidth',1); hold on;
        end

        legend_list_char{class_index_1}= strcat(class_name_list(class_index_1),',N=',num2str(noofpat(class_index_1),'%d'));
    end

    name_list = features_table{class_index_1}.Properties.VariableNames;
    phenotype_list=name_list(column_index_list);
    xticks(1:length(phenotype_list));


    if(contains(phenotype_list{1},'_of_'))
        %Spatial features
        phenotype_list = replace_pair_id_with_name(phenotype_list); %pair id to actual name
        [fig_title, y_label,xtick_labels] = define_spatial_fig_properties(phenotype_list,kit_title,color_flag);

    else
        % Cell density and mean/mode/median of mean cell intensity
        % features
        [fig_title, y_label,xtick_labels] = define_standard_fig_properties(phenotype_list,kit_title,color_flag);

    end
    font_size =10;
    if(length(phenotype_list)>30)
        font_size =6;
        if(length(phenotype_list)>100)
            font_size =4;
        end
    end
    set(gca,'XTickLabel',xtick_labels,'FontSize',font_size);
    
    xtickangle(45);
    ylabel(y_label,'FontSize',8);
    title(fig_title,'FontSize',13);
    legend(legend_list_char,'FontSize',10);
    grid on;

    y_val = meanval_all;
    y_val = y_val(:)';
    y_val_max = y_val + stderr_all;
    y_val_min = y_val - stderr_all;
    x_min = 0;
    x_max = length(phenotype_list)+1;

    y_min = 0.7*min(y_val_min);
    y_max = max(y_min+0.01,1.05*max(y_val_max));

    if(~isnan(y_min)&& ~isnan(y_max))
        axes_lim=[double(x_min) double(x_max) double(y_min) double(y_max)];
        axis(axes_lim);
        %     legend(class_name_list,'Location','southoutside','NumColumns',2,'FontSize',6);

        % Enlarge figure to full screen.
        set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.

%         saveas(fig_curve, strcat(folder_root_plot,'\Grading_curves_phenotype',suffix,'.fig'));
        print(fig_curve, '-djpeg',strcat(folder_root_plot,'\Grading_curves_phenotype',suffix,'.jpg'), '-r400');
    end
    close all;
end
