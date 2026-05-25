%Script to go through individual cell detections and indentify
%reasonableness using CSV information.
% 1) First Batch 1 and 2
% 2) Batch 3
%Each time we collate the information in separate folders to look into. We
%don't need a hundred slides and so on.

%Level up and show conscise and descriptive information.



%1) Read the CSV files
%2) Parse data


% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

clear all;clc;close all
batch_id =2;

DateStrings = {'2020-01-01'};
current_time = datetime(DateStrings,'InputFormat','yyyy-MM-dd');


tStart = tic;



switch batch_id
    case {1,2}
        fprintf("Batch ID: %d\n",batch_id);
        filename_slide ='D:\codes\Multiplex_Ultivue\_docs\Slide_ID_with_date.csv'; %Permanent link batch 1 and 2
        input_path_list = ["D:\codes\Multiplex_Ultivue\grading_wise_analysis\20200928\"]; %Exhaustive feature batch 1:2 with spatial features
    case 3
        fprintf("Batch ID: %d\n",batch_id);        
        filename_slide ='D:\codes\Multiplex_Ultivue\_docs\Slide_ID_with_date_batch_3.csv'; %Permanent link batch 3
        input_path_list = ["D:\codes\Multiplex_Ultivue\grading_wise_analysis\20200929\"]; %Exhaustive feature batch 3 with spatial features
    
    case -1
        fprintf("Batch ID: 1 to 3\n");
        filename_slide ='D:\codes\Multiplex_Ultivue\_docs\Slide_ID_with_date_batch_1_3.csv'; %Permanent link batch 1 to 3
        input_path_list = ["D:\codes\Multiplex_Ultivue\grading_wise_analysis\20200924\"]; %Exhaustive feature batch 1:3 with spatial features
    
    otherwise
        fprintf("Batch ID not defined. Exiting\n");
        return;
end





phenotype_table_slide = readtable(filename_slide,'PreserveVariableNames',true);



for path_index = 1:length(input_path_list)
    tStart_iter = tic;
    input_folder = input_path_list(path_index);
    fprintf('Qupath spatial feature %s\n',input_folder);
    
    
    filename_PD1 = strcat(input_folder,'PD1_phenotype_table_enhanced_20200820.csv');
    filename_PDL1 = strcat(input_folder,'PDL1_phenotype_table_enhanced_20200820.csv');
    filename_Tact = strcat(input_folder,'Tact_phenotype_table_enhanced_20200820.csv');
    
    phenotype_table_PD1 = readtable(filename_PD1,'PreserveVariableNames',true);
    phenotype_table_PDL1 = readtable(filename_PDL1,'PreserveVariableNames',true);
    phenotype_table_Tact = readtable(filename_Tact,'PreserveVariableNames',true);
    
    
    phenotype_table_PD1.Slide_ID= extractBefore(phenotype_table_PD1.biopsy_resection_number,'_S');
    phenotype_table_PDL1.Slide_ID= extractBefore(phenotype_table_PDL1.biopsy_resection_number,'_S');
    phenotype_table_Tact.Slide_ID= extractBefore(phenotype_table_Tact.biopsy_resection_number,'_S');
    
        
    phenotype_table_PDL1=movevars(phenotype_table_PDL1,'Slide_ID','After','biopsy_resection_number');
    phenotype_table_PD1=movevars(phenotype_table_PD1,'Slide_ID','After','biopsy_resection_number');
    phenotype_table_Tact=movevars(phenotype_table_Tact,'Slide_ID','After','biopsy_resection_number');
    
    %parse the table and list the outliers
    
    flag_type=true;
    
    filename_out_PDL1 = strcat(input_folder,'PDL1_phenotype_table_enhanced_20200820_Inclusive_checked.csv');
    filename_out_PD1 = strcat(input_folder,'PD1_phenotype_table_enhanced_20200820_Inclusive_checked.csv');
    filename_out_Tact = strcat(input_folder,'Tact_phenotype_table_enhanced_20200820_Inclusive_checked.csv');
    [marked_PDL1_Inclusive,total_PDL1_Inclusive] =parse_to_analyse_kit_data_single_detections(flag_type, phenotype_table_slide,filename_out_PDL1,phenotype_table_PDL1,'pd-l1');
    [marked_PD1_Inclusive,total_PD1_Inclusive]=parse_to_analyse_kit_data_single_detections(flag_type,phenotype_table_slide,filename_out_PD1,phenotype_table_PD1,'pd-1');
    [marked_Tact_Inclusive,total_Tact_Inclusive]=parse_to_analyse_kit_data_single_detections(flag_type,phenotype_table_slide,filename_out_Tact,phenotype_table_Tact,'t-act');
    
    

    flag_type=false;
    filename_out_PDL1 = strcat(input_folder,'PDL1_phenotype_table_enhanced_20200820_Exclusive_checked.csv');
    filename_out_PD1 = strcat(input_folder,'PD1_phenotype_table_enhanced_20200820_Exclusive_checked.csv');
    filename_out_Tact = strcat(input_folder,'Tact_phenotype_table_enhanced_20200820_Exclusive_checked.csv');
    [marked_PDL1_Exclusive,total_PDL1_Exclusive] =parse_to_analyse_kit_data_single_detections(flag_type, phenotype_table_slide,filename_out_PDL1,phenotype_table_PDL1,'pd-l1');
    [marked_PD1_Exclusive,total_PD1_Exclusive]=parse_to_analyse_kit_data_single_detections(flag_type,phenotype_table_slide,filename_out_PD1,phenotype_table_PD1,'pd-1');
    [marked_Tact_Exclusive,total_Tact_Exclusive]=parse_to_analyse_kit_data_single_detections(flag_type,phenotype_table_slide,filename_out_Tact,phenotype_table_Tact,'t-act');
    
    
    
    fprintf('Inclusive Marked ratio:\nPDL1:%d/%d, PD1: %d/%d, Tact: %d/%d\n', marked_PDL1_Inclusive, total_PDL1_Inclusive,marked_PD1_Inclusive, total_PD1_Inclusive,marked_Tact_Inclusive,total_Tact_Inclusive);
    fprintf('Exclusive Marked ratio:\nPDL1:%d/%d, PD1: %d/%d, Tact: %d/%d\n', marked_PDL1_Exclusive, total_PDL1_Exclusive,marked_PD1_Exclusive, total_PD1_Exclusive,marked_Tact_Exclusive,total_Tact_Exclusive);

    
    %     All parsing done
    close all;
    
    
    
    
    tEnd = toc(tStart_iter);
    fprintf('One set of Qupath feature analysis done for all images %d hours %d minutes and %2.2f seconds for slides.\n', floor(tEnd/3600),floor(rem(tEnd,3600)/60), rem(tEnd,60));
    close all;
    
end
tEnd = toc(tStart_iter);
fprintf('All Qupath feature analysis done for all images %d hours %d minutes and %2.2f seconds for slides.\n', floor(tEnd/3600),floor(rem(tEnd,3600)/60), rem(tEnd,60));