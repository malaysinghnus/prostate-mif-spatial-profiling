%Function to parse the saved histogram data CSV and save the statistics
%INPUT
% histogram_data_path: path to all CSVs
%OUTPUT
% Updated file are saved in the same path
% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function parse_to_consolidate_histogram_data(histogram_data_path)

    %Rectify the tables for batch ID
    filename_slide ='D:\codes\Multiplex_Ultivue\_docs\Slide_ID_with_date_batch_1_3.csv'; %Permanent link batch 1 to 3
    %     filename_slide ='G:\Malay_Analysis_Prostate\_docs\Slide_ID_with_date_batch_1_3.csv'; %Permanent link batch 1 to 3
    phenotype_table_slide = readtable(filename_slide,'PreserveVariableNames',true);

    list_dir = dir(histogram_data_path);
    for dir_index =3:length(list_dir)
        folder_path = strcat(histogram_data_path,filesep,list_dir(dir_index).name);
        if(isfolder(folder_path))

            list_csv = dir(folder_path);

            for index =3:length(list_csv)

                if(and(contains(list_csv(index).name,'csv'),and(~contains(list_csv(index).name,'parsed'),~contains(list_csv(index).name,'Thumbs'))))

                    input_filename = strcat(folder_path, filesep,list_csv(index).name);
                    
                    if(isfile(input_filename))

                        output_filename = strcat(extractBefore(input_filename,'.csv'),'_parsed.csv');

                        fprintf('Input:%s\n',input_filename);
                        fprintf('Output:%s\n',output_filename);

                        WSI_phenotype_table = readtable(input_filename,'PreserveVariableNames',true);
                        if(height(WSI_phenotype_table)>0)
                            %Clean up the CSV and save the parsed
                            WSI_phenotype_table.Slide_ID= extractBefore(WSI_phenotype_table.Slide_ID,'_S');

                            if(~(or(contains(list_dir(dir_index).name,'top'),contains(list_dir(dir_index).name,'improved'))))
                                batch_id = str2double(extractBefore(extractAfter(list_csv(index).name,'batch_'),'.csv'));
                                table_temp = outerjoin(phenotype_table_slide,WSI_phenotype_table, 'Keys',{'Slide_ID'},'MergeKeys',true);
                                rows_index = (table_temp.batch == batch_id);

                                WSI_phenotype_table = rmmissing(table_temp(rows_index,:));



                                WSI_phenotype_table = WSI_phenotype_table(:,[1,2,5:end]);

                                WSI_names=WSI_phenotype_table.Properties.VariableNames;

                                WSI_phenotype_table =sortrows(WSI_phenotype_table,'Grading','ascend');

                                clear temp_table mean_row median_row std_dev_row std_err_row

                                mean_row{1} ='Mean';
                                median_row{1} ='Median';
                                std_dev_row{1} ='Standard_Deviation';
                                std_err_row{1} ='Standard_Error_of_Mean';



                                mean_row{3} = batch_id;
                                median_row{3} = batch_id;
                                std_dev_row{3} = batch_id;
                                std_err_row{3} = batch_id;

                                mean_row{2} = 'Grading';
                                median_row{2} = 'Grading';
                                std_dev_row{2} ='Grading';
                                std_err_row{2} = 'Grading';

                                mean_row{4} = WSI_phenotype_table{1,4};
                                median_row{4} = WSI_phenotype_table{1,4};
                                std_dev_row{4} = WSI_phenotype_table{1,4};
                                std_err_row{4} = WSI_phenotype_table{1,4};


                                mean_row{5} = WSI_phenotype_table{1,5};
                                median_row{5} = WSI_phenotype_table{1,5};
                                std_dev_row{5} = WSI_phenotype_table{1,5};
                                std_err_row{5} = WSI_phenotype_table{1,5};

                                for column_index = 6:length(WSI_names)
                                    fprintf('At Column:%s\n',cell2mat(WSI_names(column_index)));
                                    column_data  = table2array( WSI_phenotype_table(:,column_index));
                                    mean_row{column_index} = mean(column_data);
                                    median_row{column_index} = median(column_data);
                                    std_dev_row{column_index} = std(column_data);
                                    std_err_row{column_index} = std(column_data)/sqrt(length(column_data));

                                end
                                clear temp_table
                                temp_table =cell2table(mean_row,'VariableNames',WSI_names);
                                WSI_phenotype_table=[WSI_phenotype_table;temp_table];
                                clear temp_table
                                temp_table =cell2table(median_row,'VariableNames',WSI_names);
                                WSI_phenotype_table=[WSI_phenotype_table;temp_table];
                                clear temp_table
                                temp_table =cell2table(std_dev_row,'VariableNames',WSI_names);
                                WSI_phenotype_table=[WSI_phenotype_table;temp_table];
                                clear temp_table
                                temp_table =cell2table(std_err_row,'VariableNames',WSI_names);
                                WSI_phenotype_table=[WSI_phenotype_table;temp_table];

                                writetable(WSI_phenotype_table,output_filename);
                                clear WSI_phenotype_table temp_table mean_row median_row std_dev_row std_err_row
                            else

                                batch_id = str2double(extractBefore(extractAfter(list_csv(index).name,'batch_'),'_'));
%                                 WSI_names=WSI_phenotype_table.Properties.VariableNames;
%                                 WSI_phenotype_table_t = fillmissing(WSI_phenotype_table,'constant',-1);
                                
                                table_temp = outerjoin(phenotype_table_slide,WSI_phenotype_table, 'Keys',{'Slide_ID'},'MergeKeys',true);
                                rows_index = (table_temp.batch == batch_id);
                                WSI_phenotype_table = rmmissing(table_temp(rows_index,:));
                                WSI_phenotype_table = WSI_phenotype_table(:,[1,2,5:end]);


                                WSI_phenotype_table =sortrows(WSI_phenotype_table,'Grading','ascend');
                                writetable(WSI_phenotype_table,output_filename);
                                clear WSI_phenotype_table temp_table mean_row median_row std_dev_row std_err_row
                            end
                        end
                    end
                end
            end
        end
    end
end