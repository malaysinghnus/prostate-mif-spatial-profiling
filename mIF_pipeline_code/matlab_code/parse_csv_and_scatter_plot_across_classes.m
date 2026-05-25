%Function to parse the input table and plot scatter-plots across all classes.
%INPUT:
%input_folder: Path to csv file
%phenotype_table: Already loaded table from the csv file.
%column_index_list: Column index  list on which the t-test is to be done
%kit_name: Name of kit.
%annotation_name: Name of annotation

%OUTPUT
%All analysis plots are saved in input_folder according to class name
%pairs

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function parse_csv_and_scatter_plot_across_classes(input_folder,phenotype_table,column_index_list,kit_name,annotation_name)

    class_name_list = sort(unique( [phenotype_table.Grading]));


    %class_name_vector ={};
    for class_index_1 = 1:length(class_name_list)

        class_name_1= cell2mat(class_name_list(class_index_1));

        switch kit_name
            case 'All_kits'
                rows_index = (string(cell2mat(phenotype_table.Grading)) == string(class_name_1));
            case 'All_kits_merged'
                rows_index = (string(phenotype_table.Grading) == string(class_name_1));
        end
        features_table{class_index_1} = phenotype_table(rows_index,:);
        %         class_name_vector ={class_name_vector class_name_1};
    end
    class_name_list{end+1}='All';
    features_table{end+1} = phenotype_table;


    folder_root = strcat(input_folder, kit_name);
    folder_root_plot = strcat(folder_root, filesep, 'plots');

    mkdir(folder_root);
    mkdir(folder_root_plot);
    for index=column_index_list

        column_name = char(phenotype_table.Properties.VariableNames(index));


        noofpat = [];
        meanval = [];

        stderr = [];
       
        fig_scatter_plot=figure();
        for class_index_1 = 1:length(class_name_list)
            class_data{class_index_1} =  table2array(rmmissing(features_table{class_index_1}(:,index)));
            noofpat = [noofpat, length(class_data{class_index_1}) ];
            meanval = [meanval, mean(class_data{class_index_1}) ];
            stderr = [stderr, std(class_data{class_index_1})/sqrt(length(class_data{class_index_1})) ];
            Y = sort(class_data{class_index_1});
            X = class_index_1*ones(1,length(Y));
            h1=plot(X,Y,'LineStyle','none','Marker','o'); hold on;
            set(h1, 'markerfacecolor', get(h1, 'color'));
        end
        meanval=diag(meanval);
       
        class_name_list=strrep(class_name_list,'Gleason_grade_3_','G3_');
        class_name_list=strrep(class_name_list,'Gleason_grade_4_','G4_');
        class_name_list=strrep(class_name_list,'Gleason_grade_5_','G5_');
%         class_name_list=strrep(class_name_list,'(','_');
%         class_name_list=strrep(class_name_list,')','');
        class_name_list=strrep(class_name_list,'__','_');
        class_name_list=strrep(class_name_list,'_',' ');

        xlim([0.7,length(class_name_list)+0.3]);
       
        set(gca,'XTick',1:length(class_name_list), 'XTickLabel',class_name_list','FontSize',10);
%         xtickangle(45);

        legend_list = class_name_list';%class_name_list';
        for j = 1:length(meanval)
            legend_list_char{j}= strcat(cell2mat(legend_list(j)),',N=',num2str(noofpat(j),'%d'),',(', num2str(meanval(j,j),'%2.2f'),',', num2str(stderr(j),'%2.2f'),')');
        end

        yaxisname = strrep(column_name,'_',' ');
        ylabel(yaxisname);

        %     xlabel('Gleason Grading');

        annotation_name_use=strrep(annotation_name,'Gleason_grade_3_','G3_');
        annotation_name_use=strrep(annotation_name,'Gleason_grade_4_','G4_');
        annotation_name_use=strrep(annotation_name,'Gleason_grade_5_','G5_');
        
        title(sprintf('%s: %s',strrep(annotation_name_use,'_',' '),yaxisname),'FontSize',11);
        hold on;
        grid on;
    
%         y_val = diag(meanval);
%         y_val = y_val(:)';
%         y_val_max = y_val + stderr;
%         y_val_min = y_val - stderr;
%         x_min = 0;
%         x_max = length(class_name_list)+1;
%         y_min = 0.4*min(y_val_min);
%         y_max = 1.05*max(y_val_max);
%         if(int16(y_max)==int16(y_min) ) %all is zero
%             y_max =max(y_max,y_min+0.01);
%             axes_lim=[double(x_min) double(x_max) double(y_min) double(y_max)];
%             axis(axes_lim);
%         end %         axes_lim=[double(x_min) double(x_max) double(y_min) double(y_max)];
        %         axis(axes_lim);
        legend(legend_list_char,'Location','southoutside','NumColumns',2,'FontSize',6);
%         saveas(fig_scatter_plot, strcat(folder_root_plot,'\Scatterplot_phenotype_',annotation_name,'_',column_name,'.fig'));
        print(fig_scatter_plot, '-djpeg',strcat(folder_root_plot,'\Scatterplot_phenotype_',annotation_name,'_',column_name,'.jpg'), '-r400');
        close all;
    end
end
