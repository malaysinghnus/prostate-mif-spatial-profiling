%Function to parse the input table and plot bar-plots across all kits.
%INPUT:
%input_folder: Path to csv file
%phenotype_table: Already loaded table from the csv file.
%column_index_list: Column index  list on which the t-test is to be done
%channel_name: Channel Name.

%OUTPUT
%All analysis plots are saved in input_folder  according to class name
%pairs

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function parse_csv_and_bar_plot_across_kits(input_folder,phenotype_table,column_index_list_bar,channel_name)

    switch channel_name
        case 'CD3'
            kit_increment =1;
        case 'panCK'
            kit_increment =2;
    end

    %column_index_list
    class_name_list = sort(unique( [phenotype_table.Grading]));

    %     class_name_vector ={};
    for class_index = 1:length(class_name_list)

        class_name= cell2mat(class_name_list(class_index));
        rows_index = (string(cell2mat(phenotype_table.Grading)) == string(class_name));
        %         features_table{class_index_1} = rmmissing(phenotype_table(rows_index,:));
        features_table{class_index} = phenotype_table(rows_index,:);
        %         class_name_vector ={class_name_vector class_name_1};
    end
    %     class_name_list{end+1}='All';
    %     features_table{end+1} = phenotype_table;

    
    folder_root_plot = strcat(input_folder, channel_name);
    
    if(~isfolder(folder_root_plot))
        mkdir(folder_root_plot);
    end


    for class_index = 1:length(class_name_list)
        class_name= cell2mat(class_name_list(class_index));

        for index = column_index_list_bar

            column_name = char(phenotype_table.Properties.VariableNames(index));
            noofpat = [];
            meanval = [];
            stderr = [];

            for row_index =1:height(features_table{class_index})

                %                temp_data =  table2array(rmmissing(features_table{class_index_1}(row_index,index:index+kit_increment)));
                temp_data =  rmmissing([table2array(features_table{class_index}(row_index,index:index+kit_increment))]);




                noofpat = [noofpat, length(temp_data) ];
                meanval = [meanval, mean(temp_data) ];
                stderr = [stderr, std(temp_data)/sqrt(length(temp_data)) ];
            end


            meanval = diag(meanval);


            %Plotting bar plots for both classes
            %     set(0,'DefaultFigureVisible','Off'); %% default setting to not show
            %     the plots during processing. helps when we do many plots.
            fig_bar_chart=figure();

            bar_plot = bar(meanval,'stack','LineWidth',1);
            %         set(bar_plot(1),'FaceColor','w','EdgeColor','k');
            %         set(bar_plot(2),'FaceColor',[0.5 0.5 0.5],'EdgeColor','k');


            %         set(gca,'XTickLabel',{class_name_1 class_name_2},'FontSize',12);
            %             if(length(features_table{class_index}.Slide_ID)<6)
            xticks(1:length(features_table{class_index}.Slide_ID));
            set(gca,'XTickLabel',strrep(features_table{class_index}.Slide_ID,'_', ' '),'FontSize',10);
            xtickangle(45);


            %             end

            legend_list = strrep(features_table{class_index}.Slide_ID,'_', ' ');

            for j = 1:length(meanval)
                text(j,meanval(j,j)*0.7,sprintf('K=%d',noofpat(j)),'VerticalAlignment','middle','HorizontalAlignment','center','FontSize',9);
                %             text(j,meanval(j,j)*0.9,sprintf('N=%d,\n(%.2f,%.2f)',noofpat(j),...
                %                 meanval(j,j),stderr(j)),'VerticalAlignment','middle',...
                %                 'HorizontalAlignment','center','FontSize',8);
                %             text(j,meanval(j,j)*0.9,sprintf('N=%d',noofpat(j)),'VerticalAlignment','middle','HorizontalAlignment','center','FontSize',15);
                legend_list_char{j}= strcat(cell2mat(legend_list(j)),',K=',num2str(noofpat(j),'%d'),',(', num2str(meanval(j,j),'%2.2f'),',', num2str(stderr(j),'%2.2f'),')');
            end

            yaxisname = strcat(class_name,':',32,strrep(extractAfter(column_name,'_'),'_',' '));
            ylabel(yaxisname,'FontSize',10);

            %     xlabel('Gleason Grading');

            title(sprintf('%s ',strcat(yaxisname, 32, 'across kits')),'FontSize',11);
            hold on
            errorbar(1:length(features_table{class_index}.Slide_ID),diag(meanval),zeros(size(stderr)),stderr,'k','linestyle','none');

            y_val = diag(meanval);
            y_val = y_val(:)';
            y_val_max = y_val + stderr;
            y_val_min = y_val - stderr;
            x_min = 0;
            x_max = length(features_table{class_index}.Slide_ID)+1;
            y_min = 0.4*min(y_val_min);
            y_max = 1.05*max(y_val_max);
            if(and(and(int16(y_max)==int16(y_min),~isnan(y_max)),~isnan(y_min)) ) %all is zero
                y_max =max(y_max,y_min+0.01);
                axes_lim=[double(x_min) double(x_max) double(y_min) double(y_max)];
                axis(axes_lim);
            end

            legend(legend_list_char,'Location','southoutside','NumColumns',2,'FontSize',6);

            class_filename_1 = strrep(class_name,'(','_');
            class_filename_1 = strrep(class_filename_1,')','');
            class_filename_1 = strrep(class_filename_1,'+','_plus_');

            saveas(fig_bar_chart, strcat(folder_root_plot,'\Barplot_phenotype_',channel_name,'_',string(class_filename_1), '_',extractAfter(column_name,'_'), '.fig'));
            print(fig_bar_chart, '-djpeg',strcat(folder_root_plot,'\Barplot_phenotype_',channel_name,'_',string(class_filename_1),'_', extractAfter(column_name,'_'), '.jpg'), '-r400');
            close all;
            clear legend_list_char;
        end
    end


end
