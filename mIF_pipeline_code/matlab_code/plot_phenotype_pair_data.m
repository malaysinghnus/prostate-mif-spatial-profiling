%Function to plot phenotype pair data 
%INPUT
% data_cell_pair: Spatial data metric struct
% phenotype_pair_type_temp: Name of phenotype pair for saving plots
% kit_name: Name of kit
% output_folder: Output folder
%OUTPUT
%Plot are saved to disk according to output_folder and phenotype_pair_type_temp

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function plot_phenotype_pair_data(data_cell_pair,phenotype_pair_type_temp,kit_name,output_folder)

    grading_list = [];

    x0_min  = min(data_cell_pair{1}.min_values) ;
    xn_min  = max(data_cell_pair{1}.min_values) ;

    x0_mean = min(data_cell_pair{1}.mean_values) ;
    xn_mean = max(data_cell_pair{1}.mean_values) ;

    x0_size = min(data_cell_pair{1}.size_values) ;
    xn_size = max(data_cell_pair{1}.size_values) ;


    phenotype_1_name = data_cell_pair{1}.phenotype_1_name;
    phenotype_2_name = data_cell_pair{1}.phenotype_2_name;
    radius = data_cell_pair{1}.radius;  

    for row_index =1:length(data_cell_pair)
        grading_list = [grading_list;string(data_cell_pair{row_index}.Grading)];


        min_val_temp = [data_cell_pair{row_index}.min_values;x0_min;xn_min];
        min_val_temp  =min_val_temp(:);
        x0_min = min(min_val_temp);
        xn_min = max(min_val_temp);

        mean_val_temp = [data_cell_pair{row_index}.mean_values;x0_mean;xn_mean];
        mean_val_temp  =mean_val_temp(:);
        x0_mean = min(mean_val_temp);
        xn_mean = max(mean_val_temp);

        size_val_temp = [data_cell_pair{row_index}.size_values;x0_size;xn_size];
        size_val_temp  =size_val_temp(:);
        x0_size = min(size_val_temp);
        xn_size = max(size_val_temp);

    end

    x_range_min = x0_min:xn_min;
    x_range_mean = x0_mean:xn_mean;
    x_range_size = x0_size:xn_size;

    grading_list = unique(grading_list);

    [newDefaultColors,~]=colorGradient([0 1 1 ],[0 0 1],length(grading_list)-2);
    newDefaultColors = [0 1 0 ; newDefaultColors;[1 0 0]]; %Adding Green as top most color and Red as the bottom color

    switch lower(kit_name)
        case {'pd-l1','pdl1'}
            kit_name_print='PDL1';
        case {'pd-1','pd1'}
            kit_name_print='PD1';
        case {'t-act','tact'}
            kit_name_print='Tact';
        otherwise
            fprintf('Kit:%s not defined\n',kit_name);
    end


    %Min

    figure_min = figure(1);

    %go through the row according to grading

    legend_index=1;
    for grading_index  =1:length(grading_list)
        grading = grading_list(grading_index);
        for row_index = 1:length(data_cell_pair)
            if(grading ==     string(data_cell_pair{row_index}.Grading))
                y_data = data_cell_pair{row_index}.min_values;
                if(length(y_data)>10) %if(~isempty(y_data))                    
                    [f_temp,x_index] = ksdensity(y_data,x_range_min);
                    plot(x_index,f_temp,'-o','Color',newDefaultColors(grading_index,:),'LineWidth',1,'MarkerSize',1); hold on; %Color according to grade
                    legend_char{legend_index}=strrep(strcat(char(data_cell_pair{row_index}.Grading),32,char(data_cell_pair{row_index}.slideID)),'_',' ');
                    legend_index= legend_index+1;
                end
                
            end
        end
    end


    label_x = strcat('Minimum distance for',32,char(phenotype_pair_type_temp), 32, '(Micron)');
    label_x= strrep(label_x,'_',' ');
    title_plot ={kit_name_print; label_x;};


    % set(gca, 'ColorOrder', newDefaultColors, 'NextPlot', 'replacechildren');
    title(title_plot);
    ylabel('PDF');
    xlabel(label_x);
    grid on;
    legend(legend_char,'Location','southoutside','FontSize',10,'NumColumns',5);

    set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.

    output_jpg_name = strcat(output_folder,phenotype_pair_type_temp,'_min_pdf.jpg');
    print(figure_min, '-djpeg',output_jpg_name, '-r400');

    %Mean
    figure_mean = figure(2);
    for grading_index  =1:length(grading_list)
        grading = grading_list(grading_index);
        for row_index = 1:length(data_cell_pair)
            if(grading ==     string(data_cell_pair{row_index}.Grading))
                y_data = data_cell_pair{row_index}.mean_values;
                if(length(y_data)>10) %if(~isempty(y_data))
                    [f_temp,x_index] = ksdensity(y_data,x_range_mean);
                    plot(x_index,f_temp,'-o','Color',newDefaultColors(grading_index,:),'LineWidth',1,'MarkerSize',1); hold on; %Color according to grade
                end
                
            end
        end
    end


    label_x = strcat('Mean distance for',32,char(phenotype_pair_type_temp), 32, '(Micron)');
    label_x= strrep(label_x,'_',' ');
    title_plot ={kit_name_print; label_x;};


    % set(gca, 'ColorOrder', newDefaultColors, 'NextPlot', 'replacechildren');
    title(title_plot);
    ylabel('PDF');
    xlabel(label_x);
    grid on;
    legend(legend_char,'Location','southoutside','FontSize',10,'NumColumns',5);

    set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.

    output_jpg_name = strcat(output_folder,phenotype_pair_type_temp,'_mean_pdf.jpg');
    print(figure_mean, '-djpeg',output_jpg_name, '-r400');



    %Neighbour count
    figure_size = figure(3);
    for grading_index  =1:length(grading_list)
        grading = grading_list(grading_index);
        for row_index = 1:length(data_cell_pair)
            if(grading ==     string(data_cell_pair{row_index}.Grading))
                y_data = data_cell_pair{row_index}.size_values;
                if(length(y_data)>10) %if(~isempty(y_data))
                    [f_temp,x_index] = ksdensity(y_data,x_range_size);
                    plot(x_index,f_temp,'-o','Color',newDefaultColors(grading_index,:),'LineWidth',1,'MarkerSize',1); hold on; %Color according to grade
                end
            end
        end
    end
    radius_str = num2str(radius,'%1.2f');
    label_x = strcat('Number of ', 32, phenotype_2_name, 32, 'cells within', 32, radius_str, 32,  '(Micron) of',32, phenotype_1_name);

    % label_x = strcat('Mean distance for',32,char(phenotype_pair_type_temp), 32, '(Micron)');
    label_x= strrep(label_x,'_',' ');
    title_plot ={kit_name_print; label_x;};


    % set(gca, 'ColorOrder', newDefaultColors, 'NextPlot', 'replacechildren');
    title(title_plot);
    ylabel('PDF');
    xlabel(label_x);
    grid on;
    legend(legend_char,'Location','southoutside','FontSize',10,'NumColumns',5);

    set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.

    output_jpg_name = strcat(output_folder,phenotype_pair_type_temp,'_neighbour_count_pdf.jpg');
    print(figure_size, '-djpeg',output_jpg_name, '-r400');
    
    xlim([0 200]);
    output_jpg_name = strcat(output_folder,phenotype_pair_type_temp,'_neighbour_count_pdf_zoom.jpg');
    print(figure_size, '-djpeg',output_jpg_name, '-r400');

    close all;

end