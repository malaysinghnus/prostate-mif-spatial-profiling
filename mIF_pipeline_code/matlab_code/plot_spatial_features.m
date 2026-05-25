%Function to plot spatial features for given phenotype pair
%INPUT
% data_cell: Spatial feature meatics for given phenotype pair
% kit_name: Name of kit
% output_folder: Output folder for plot

%OUTPUT
%Plot are saved to disk according to output_folder

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function plot_spatial_features(data_cell,kit_name,output_folder)
    if(~isfolder(output_folder))
        mkdir(output_folder);
    end


    close all;
    tStart_plot=tic;
    fprintf('%s Rows: %d\n',kit_name, length(data_cell));
    phenotype_pair_type_list = [];


    for row_index =1:length(data_cell)
        phenotype_pair_type_list = [phenotype_pair_type_list;string(data_cell{row_index}.phenotype_pair_type)];
    end


    phenotype_pair_type_list = unique(phenotype_pair_type_list);

    for pair_index = 1:length(phenotype_pair_type_list)

        phenotype_pair_type_temp = phenotype_pair_type_list(pair_index);
%         if(contains(phenotype_pair_type_temp,"from_panCK_positive_Exclusive"))
%             fprintf('Processing %s\n',phenotype_pair_type_temp);

            row_index_temp=0;
            clear data_cell_pair;
            for row_index =1:length(data_cell)
                if(data_cell{row_index}.phenotype_pair_type == phenotype_pair_type_temp)
                    row_index_temp = row_index_temp+1;
                    data_cell_pair{row_index_temp}.min_values =data_cell{row_index}.min_values ;
                    data_cell_pair{row_index_temp}.mean_values =data_cell{row_index}.mean_values ;
                    data_cell_pair{row_index_temp}.size_values =data_cell{row_index}.size_values ;
                    data_cell_pair{row_index_temp}.slideID = data_cell{row_index}.slideID;
                    data_cell_pair{row_index_temp}.Grading =  data_cell{row_index}.Grading;
                    data_cell_pair{row_index_temp}.phenotype_pair_type = data_cell{row_index}.phenotype_pair_type;
                    data_cell_pair{row_index_temp}.phenotype_1_name  = data_cell{row_index}.phenotype_1_name;
                    data_cell_pair{row_index_temp}.phenotype_2_name  = data_cell{row_index}.phenotype_2_name;
                    data_cell_pair{row_index_temp}.radius  = data_cell{row_index}.radius;

                end
            end

            %Plot data for this phenotype pair
            plot_phenotype_pair_data(data_cell_pair,phenotype_pair_type_temp,kit_name,output_folder);
            row_index_temp=0;
            clear data_cell_pair;
%         else
%             fprintf('Skipping %s\n',phenotype_pair_type_temp);
%         end
%         

    end



    tEnd_plot=toc(tStart_plot);
    fprintf('Time taken to plot %d hours %d minutes and %2.2f seconds \n', floor(tEnd_plot/3600),floor(rem(tEnd_plot,3600)/60), rem(tEnd_plot,60));
end


%
% data_cell{row_index}.min_values;
% data_cell{row_index}.mean_values;
% data_cell{row_index}.size_values;
% data_cell{row_index}.slideID;
% data_cell{row_index}.Grading;
% data_cell{row_index}.phenotype_pair_type;
% data_cell{row_index}.phenotype_1_name;
% data_cell{row_index}.phenotype_2_name;