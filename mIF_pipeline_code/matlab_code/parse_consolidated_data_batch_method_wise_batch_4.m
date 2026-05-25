%Function to do parse all the consolidated data for all detection methods
%INPUT
% histogram_data_path: path to CSV files
%OUTPUT
% Data is saved to histogram_data_path folder

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function parse_consolidated_data_batch_method_wise_batch_4(histogram_data_path)

    tStart =tic;
    filename_slide_PDL1 ='C:\Users\malays_bii\Desktop\biopsy_results_20240320\_docs\Slide_ID_with_date_batch_recurrence_metastasis_S2_PDL1_4.csv';  %Permanent link batch 4
    filename_slide_PD1 ='C:\Users\malays_bii\Desktop\biopsy_results_20240320\_docs\Slide_ID_with_date_batch_recurrence_metastasis_S3_PD1_4.csv';  %Permanent link batch 4
    filename_slide_Tact ='C:\Users\malays_bii\Desktop\biopsy_results_20240320\_docs\Slide_ID_with_date_batch_recurrence_metastasis_S4_Tact_4.csv';  %Permanent link batch 4
    
    phenotype_table_slide_PDL1 = readtable(filename_slide_PDL1,'PreserveVariableNames',true);
    phenotype_table_slide_PD1 = readtable(filename_slide_PD1,'PreserveVariableNames',true);
    phenotype_table_slide_Tact = readtable(filename_slide_Tact,'PreserveVariableNames',true);

    DateStrings = {'2020-01-01'};
    current_time = datetime(DateStrings,'InputFormat','yyyy-MM-dd');


    list_dir = dir(histogram_data_path);
    for dir_index =3:length(list_dir)
        folder_path = strcat(histogram_data_path,filesep,list_dir(dir_index).name);
        if(isfolder(folder_path))

            list_batch = dir(folder_path);

            for index =3:length(list_batch)
                batch_path = strcat(folder_path,filesep,list_batch(index).name);
                if(isfolder(batch_path))

                    list_methods = dir(batch_path);
                    for method_index =3:length(list_methods)
                        method_path = strcat(batch_path,filesep,list_methods(method_index).name);
                        if(isfolder(method_path))
                            list_csv = dir(method_path);

                            for csv_index =3:length(list_csv)
                                if(and(contains(list_csv(csv_index).name,'csv'),and(~contains(list_csv(csv_index).name,'parsed'),~contains(list_csv(csv_index).name,'Thumbs'))))

                                    input_filename = strcat(method_path, filesep,list_csv(csv_index).name);

                                    if(isfile(input_filename))

                                        output_filename = strcat(extractBefore(input_filename,'.csv'),'_parsed.csv');
                                        output_header_filename = strcat(extractBefore(input_filename,'.csv'),'_parsed_header.csv');

                                        fprintf('Input: %s\n',input_filename);
                                        fprintf('Output: %s\n',output_filename);
                                        fprintf('Output Header: %s\n\n',output_header_filename);

                                        WSI_phenotype_table = readtable(input_filename,'PreserveVariableNames',true);
                                        if(height(WSI_phenotype_table)>0)


                                            %Clean up the CSV and save the parsed
                                            WSI_phenotype_table.Slide_ID= extractBefore(WSI_phenotype_table.biopsy_resection_number,'_S');

                                            if(contains(input_filename,'S2_PDL1'))
                                                table_temp = outerjoin(phenotype_table_slide_PDL1,WSI_phenotype_table, 'Keys',{'Slide_ID'},'MergeKeys',true);
                                            end

                                            if(contains(input_filename,'S3_PD1'))
                                                table_temp = outerjoin(phenotype_table_slide_PD1,WSI_phenotype_table, 'Keys',{'Slide_ID'},'MergeKeys',true);
                                            end
                                            if(contains(input_filename,'S4_Tact'))
                                                table_temp = outerjoin(phenotype_table_slide_Tact,WSI_phenotype_table, 'Keys',{'Slide_ID'},'MergeKeys',true);
                                            end

                                            
                                            batch_id = 3;
                                            if(contains(list_batch(index).name,'batch_3'))
                                                rows_index = (table_temp.batch == batch_id);
                                            else
                                                rows_index = ~(table_temp.batch == batch_id);
                                            end
                                            %                                             WSI_phenotype_table = rmmissing(table_temp(rows_index,:));

                                            WSI_phenotype_table = table_temp(rows_index,:);
                                            row_null_index = contains (WSI_phenotype_table.biopsy_resection_number,'20x');
                                            WSI_phenotype_table = WSI_phenotype_table(row_null_index,:);

                                            grading_null_index=WSI_phenotype_table.Grading =="";% here all the low quality images will be selected to discard
                                            WSI_phenotype_table = WSI_phenotype_table(~grading_null_index,:);

                                            WSI_phenotype_table = WSI_phenotype_table(:,[1,2,4:end]);


                                            WSI_phenotype_table.block_age_month =   split(between(WSI_phenotype_table.date_of_diagnosis,current_time,'month'),{'month'});
                                            WSI_phenotype_table.block_age_year =    split(between(WSI_phenotype_table.date_of_diagnosis,current_time,'year'),{'year'});
                                            WSI_phenotype_table.patient_age_year =  split(between(WSI_phenotype_table.dob,WSI_phenotype_table.date_of_diagnosis,'year'),{'year'});


                                            WSI_phenotype_table =sortrows(WSI_phenotype_table,'Grading','ascend');

                                            WSI_phenotype_table=movevars(WSI_phenotype_table,{'Grading';'date_of_diagnosis';'dob';'batch';'block_age_month';'block_age_year';'patient_age_year'},'After','Metastasis');
                                            WSI_phenotype_table=movevars(WSI_phenotype_table,{'Grading';'Local_recurrence';'Metastasis'},'After','Slide_ID');

                                            writetable(WSI_phenotype_table,output_filename);

                                            %Save Header CSV
                                            header_table =get_full_header_name(WSI_phenotype_table);                                                                                        
                                            writetable(header_table,output_header_filename);
                                            close all;
                                        end
                                    end
                                end
                            end
                        end
                    end
                end
            end
        end
    end
    tend = toc(tStart);
    fprintf('Time taken : %s\n',convert_tic_to_time(tend));

end