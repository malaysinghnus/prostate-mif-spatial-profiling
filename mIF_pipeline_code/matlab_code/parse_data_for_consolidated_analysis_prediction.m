%Function to do parse all the consolidated data for all detection methods
%INPUT
% histogram_data_path: path to CSV files
% output_path: consolidated data output path
% threshold_type: type of threshold to define folder names
%OUTPUT
% Data is saved to output_path folder

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020


function parse_data_for_consolidated_analysis_prediction(histogram_data_path,output_path,threshold_type,prediction_name)

    tStart = tic;

    filename_slide ='G:\Malay_Analysis_Prostate\_docs\Slide_ID_with_date_batch_recurrence_metastasis_1_3.csv';  %Permanent link batch 1 to 3
    if(~isfile(filename_slide))
        filename_slide ='D:\codes\Multiplex_Ultivue\_docs\Slide_ID_with_date_batch_recurrence_metastasis_1_3.csv'; %Permanent link batch 1 to 3
    end
    phenotype_table_slide = rmmissing(readtable(filename_slide,'PreserveVariableNames',true));
    DateStrings = {'2020-01-01'};
    current_time = datetime(DateStrings,'InputFormat','yyyy-MM-dd');


    switch lower(threshold_type)

        case 'rosin_non_zero'
            mat_suffix_date =  strcat('rosin_non_zero_',prediction_name,'_20201201_adaptive'); % Rosin non zero and tophat background removal.
            folder_name = 'TopHat_rosin_non_zero';

        case 'rosin_non_zero_200'
            mat_suffix_date =  strcat('rosin_non_zero_',prediction_name,'_20201201_200_adaptive'); % Rosin non zero and tophat background removal. radius = 200 pixel
            folder_name = 'TopHat_rosin_non_zero_200';

        case 'rosin_non_zero_400'
            mat_suffix_date =  strcat('rosin_non_zero_',prediction_name,'_20201201_400_adaptive'); % Rosin non zero and tophat background removal.  radius = 400 pixel
            folder_name = 'TopHat_rosin_non_zero_400';

        case 'rosin_non_zero_1200'
            mat_suffix_date =  strcat('rosin_non_zero_',prediction_name,'_20201201_1200_adaptive'); % Rosin non zero and tophat background removal.  radius = 1200 pixel
            folder_name = 'TopHat_rosin_non_zero_1200';

        case 'rosin_non_zero_1600'
            mat_suffix_date =  strcat('rosin_non_zero_',prediction_name,'_20201201_1600_adaptive'); % Rosin non zero and tophat background removal.  radius = 1600 pixel
            folder_name = 'TopHat_rosin_non_zero_1600';

        case 'mu_3sigma_moderate'
            mat_suffix_date = strcat('mu_3sigma_moderate_',prediction_name,'_20201201_adaptive'); % Mu +3 sigma  moderate and tophat background removal.
            folder_name = 'TopHat_mu_3sigma_moderate';

        case 'mu_3sigma_strong'
            mat_suffix_date =  strcat( 'mu_3sigma_strong_',prediction_name,'_20201201_adaptive'); % Mu +3 sigma  strong and tophat background removal.
            folder_name = 'TopHat_mu_3sigma_strong';

        case 'manual_gmm'
            mat_suffix_date = strcat(prediction_name, '_20200820_adaptive'); % Original Mesaurements
            folder_name = 'Manual_GMM';

        case 'manual_mean'
            mat_suffix_date = strcat(prediction_name, '_20220501_adaptive'); % Original Mesaurements
            folder_name = 'Manual_Mean';

        case 'moments'
            mat_suffix_date = strcat(prediction_name, '_20201201_adaptive'); % Moments and tophat background removal.
            folder_name = 'TopHat_moments';

        case 'mu_3sigma'
            mat_suffix_date = strcat('mu_3sigma_', prediction_name,'_20201201_adaptive'); % Mu +3 sigma and tophat background removal.
            folder_name = 'TopHat_mu_3sigma';

        case 'moments_tri_first_non_zero'
            mat_suffix_date = strcat('moments_tri_first_non_zero_',prediction_name, '_20201201_adaptive'); % Moments Trilevel First Non Zero and tophat background removal.
            folder_name = 'TopHat_moments_tri_first_non_zero';



        otherwise
            fprintf('Please input one of the following detection methods. Exiting.\n');
            fprintf('rosin_non_zero\n');
            fprintf('mu_3sigma_moderate\n');
            fprintf('mu_3sigma_strong\n');
            fprintf('manual_gmm\n');
            fprintf('moments\n');
            fprintf('mu_3sigma\n');
            fprintf('moments_tri_first_non_zero\n');


            return;
    end

    %PDL1
    PDL1_path_batch_1_2 = strcat(histogram_data_path,filesep,'S2_PDL1\batch_1_2\',folder_name,'\PDL1_phenotype_table_enhanced_',mat_suffix_date,'_parsed.csv');
    PDL1_path_batch_3 = strcat(histogram_data_path,filesep,'S2_PDL1\batch_3\',folder_name,'\PDL1_phenotype_table_enhanced_',mat_suffix_date,'_parsed.csv');
    PDL1_path_batch_all = strcat(output_path,filesep,'PDL1_phenotype_table_enhanced_',mat_suffix_date,'_parsed.csv');


    %PD1
    PD1_path_batch_1_2 = strcat(histogram_data_path,filesep,'S3_PD1\batch_1_2\',folder_name,'\PD1_phenotype_table_enhanced_',mat_suffix_date,'_parsed.csv');
    PD1_path_batch_3 = strcat(histogram_data_path,filesep,'S3_PD1\batch_3\',folder_name,'\PD1_phenotype_table_enhanced_',mat_suffix_date,'_parsed.csv');
    PD1_path_batch_all = strcat(output_path,filesep,'PD1_phenotype_table_enhanced_',mat_suffix_date,'_parsed.csv');


    %Tact
    Tact_path_batch_1_2 = strcat(histogram_data_path,filesep,'S4_Tact\batch_1_2\',folder_name,'\Tact_phenotype_table_enhanced_',mat_suffix_date,'_parsed.csv');
    Tact_path_batch_3 = strcat(histogram_data_path,filesep,'S4_Tact\batch_3\',folder_name,'\Tact_phenotype_table_enhanced_',mat_suffix_date,'_parsed.csv');
    Tact_path_batch_all = strcat(output_path,filesep,'Tact_phenotype_table_enhanced_',mat_suffix_date,'_parsed.csv');

    phenotype_table_PDL1_1_2 = readtable(PDL1_path_batch_1_2,'PreserveVariableNames',true);
    phenotype_table_PDL1_3 = readtable(PDL1_path_batch_3,'PreserveVariableNames',true);
    phenotype_table_PDL1_all =[phenotype_table_PDL1_1_2;phenotype_table_PDL1_3];
    phenotype_table_PDL1_all =sortrows(phenotype_table_PDL1_all,'Grading','ascend');
    writetable(phenotype_table_PDL1_all, PDL1_path_batch_all);%Temp Table for data check

    phenotype_table_PD1_1_2 = readtable(PD1_path_batch_1_2,'PreserveVariableNames',true);
    phenotype_table_PD1_3 = readtable(PD1_path_batch_3,'PreserveVariableNames',true);
    phenotype_table_PD1_all =[phenotype_table_PD1_1_2;phenotype_table_PD1_3];
    phenotype_table_PD1_all =sortrows(phenotype_table_PD1_all,'Grading','ascend');
    writetable(phenotype_table_PD1_all, PD1_path_batch_all);%Temp Table for data check

    phenotype_table_Tact_1_2 = readtable(Tact_path_batch_1_2,'PreserveVariableNames',true);
    phenotype_table_Tact_3 = readtable(Tact_path_batch_3,'PreserveVariableNames',true);
    phenotype_table_Tact_all =[phenotype_table_Tact_1_2;phenotype_table_Tact_3];
    phenotype_table_Tact_all =sortrows(phenotype_table_Tact_all,'Grading','ascend');
    writetable(phenotype_table_Tact_all, Tact_path_batch_all); %Temp Table for data check

    %PDL1
    PDL1_path_batch_1_2 = strcat(histogram_data_path,filesep,'S2_PDL1\batch_1_2\',folder_name,'\PDL1_phenotype_table_enhanced_',mat_suffix_date,'.csv');
    PDL1_path_batch_3 = strcat(histogram_data_path,filesep,'S2_PDL1\batch_3\',folder_name,'\PDL1_phenotype_table_enhanced_',mat_suffix_date,'.csv');

    %PD1
    PD1_path_batch_1_2 = strcat(histogram_data_path,filesep,'S3_PD1\batch_1_2\',folder_name,'\PD1_phenotype_table_enhanced_',mat_suffix_date,'.csv');
    PD1_path_batch_3 = strcat(histogram_data_path,filesep,'S3_PD1\batch_3\',folder_name,'\PD1_phenotype_table_enhanced_',mat_suffix_date,'.csv');

    %Tact
    Tact_path_batch_1_2 = strcat(histogram_data_path,filesep,'S4_Tact\batch_1_2\',folder_name,'\Tact_phenotype_table_enhanced_',mat_suffix_date,'.csv');
    Tact_path_batch_3 = strcat(histogram_data_path,filesep,'S4_Tact\batch_3\',folder_name,'\Tact_phenotype_table_enhanced_',mat_suffix_date,'.csv');

    path_batch_all = strcat(output_path,filesep,'All_kits_phenotype_table_',mat_suffix_date,'_parsed.csv');
    path_batch_all_header = strcat(output_path,filesep,'All_kits_phenotype_table_',mat_suffix_date,'_parsed_header.csv');


    phenotype_table_PDL1_1_2 = readtable(PDL1_path_batch_1_2,'PreserveVariableNames',true);
    phenotype_table_PDL1_3 = readtable(PDL1_path_batch_3,'PreserveVariableNames',true);
    phenotype_table_PDL1_all =[phenotype_table_PDL1_1_2;phenotype_table_PDL1_3];
    phenotype_table_PDL1_all.Slide_ID= extractBefore(phenotype_table_PDL1_all.biopsy_resection_number,'_S');

    rows_to_delete1 =or(phenotype_table_PDL1_all.Slide_ID == "17227_15_A21",phenotype_table_PDL1_all.Slide_ID == "P8720_A11");
    rows_to_delete2 =or(phenotype_table_PDL1_all.Slide_ID =="15298_18",phenotype_table_PDL1_all.Slide_ID =="P9396_A10");
    rows_to_delete3 =or(phenotype_table_PDL1_all.Slide_ID =="16544_18",phenotype_table_PDL1_all.Slide_ID =="17070_18");
    rows_to_delete4 =or(phenotype_table_PDL1_all.Slide_ID =="19213_16",phenotype_table_PDL1_all.Slide_ID =="15557_12_A15");
    rows_to_delete5 =or(phenotype_table_PDL1_all.Slide_ID =="20258_17_A23" ,phenotype_table_PDL1_all.Slide_ID =="P8194_A15");
    rows_to_delete6 =or(phenotype_table_PDL1_all.Slide_ID =="P9235_A8" ,    phenotype_table_PDL1_all.Slide_ID =="P9746_A13");
    rows_index = ~(or(or(or(or(or(rows_to_delete1,rows_to_delete2),rows_to_delete3),rows_to_delete4),rows_to_delete5),rows_to_delete6));

    phenotype_table_PDL1_all = phenotype_table_PDL1_all(rows_index,:);

    phenotype_table_PD1_1_2 = readtable(PD1_path_batch_1_2,'PreserveVariableNames',true);
    phenotype_table_PD1_3 = readtable(PD1_path_batch_3,'PreserveVariableNames',true);
    phenotype_table_PD1_all =[phenotype_table_PD1_1_2;phenotype_table_PD1_3];
    phenotype_table_PD1_all.Slide_ID= extractBefore(phenotype_table_PD1_all.biopsy_resection_number,'_S');


    rows_to_delete1 =or(phenotype_table_PD1_all.Slide_ID == "17227_15_A21",phenotype_table_PD1_all.Slide_ID == "P8720_A11");
    rows_to_delete2 =or(phenotype_table_PD1_all.Slide_ID =="15298_18",phenotype_table_PD1_all.Slide_ID =="P9396_A10");
    rows_to_delete3 =or(phenotype_table_PD1_all.Slide_ID =="16544_18",phenotype_table_PD1_all.Slide_ID =="17070_18");
    rows_to_delete4 =or(phenotype_table_PD1_all.Slide_ID =="19213_16",phenotype_table_PD1_all.Slide_ID =="15557_12_A15");
    rows_to_delete5 =or(phenotype_table_PD1_all.Slide_ID =="20258_17_A23" ,phenotype_table_PD1_all.Slide_ID =="P8194_A15");
    rows_to_delete6 =or(phenotype_table_PD1_all.Slide_ID =="P9235_A8" ,    phenotype_table_PD1_all.Slide_ID =="P8965_D4");
    rows_index = ~(or(or(or(or(or(rows_to_delete1,rows_to_delete2),rows_to_delete3),rows_to_delete4),rows_to_delete5),rows_to_delete6));

    phenotype_table_PD1_all = phenotype_table_PD1_all(rows_index,:);


    phenotype_table_Tact_1_2 = readtable(Tact_path_batch_1_2,'PreserveVariableNames',true);
    phenotype_table_Tact_3 = readtable(Tact_path_batch_3,'PreserveVariableNames',true);
    phenotype_table_Tact_all =[phenotype_table_Tact_1_2;phenotype_table_Tact_3];
    phenotype_table_Tact_all.Slide_ID= extractBefore(phenotype_table_Tact_all.biopsy_resection_number,'_S');

    rows_to_delete1 =or(phenotype_table_Tact_all.Slide_ID == "17227_15_A21",phenotype_table_Tact_all.Slide_ID == "P8720_A11");
    rows_to_delete2 =or(phenotype_table_Tact_all.Slide_ID =="15298_18",phenotype_table_Tact_all.Slide_ID =="P9396_A10");
    rows_to_delete3 =or(phenotype_table_Tact_all.Slide_ID =="16544_18",phenotype_table_Tact_all.Slide_ID =="17070_18");
    rows_to_delete4 =or(phenotype_table_Tact_all.Slide_ID =="19213_16",phenotype_table_Tact_all.Slide_ID =="15557_12_A15");
    rows_to_delete5 =or(phenotype_table_Tact_all.Slide_ID =="20258_17_A23" ,phenotype_table_Tact_all.Slide_ID =="P8194_A15");
    rows_to_delete6 =or(phenotype_table_Tact_all.Slide_ID =="P9235_A8" ,    phenotype_table_Tact_all.Slide_ID =="P9746_A13");
    rows_index = ~(or(or(or(or(or(rows_to_delete1,rows_to_delete2),rows_to_delete3),rows_to_delete4),rows_to_delete5),rows_to_delete6));

    phenotype_table_Tact_all = phenotype_table_Tact_all(rows_index,:);



    phenotype_table_all = outerjoin(phenotype_table_PDL1_all,phenotype_table_PD1_all, 'Keys',{'Slide_ID'},'MergeKeys',true);
    phenotype_table_all = outerjoin(phenotype_table_all,phenotype_table_Tact_all, 'Keys',{'Slide_ID'},'MergeKeys',true);
    phenotype_table_all = outerjoin(phenotype_table_all,phenotype_table_slide, 'Keys',{'Slide_ID'},'MergeKeys',true);

    row_null_index = contains (phenotype_table_all.biopsy_resection_number_phenotype_table_PDL1_all,'20x');
    phenotype_table_all = phenotype_table_all(row_null_index,:);


    phenotype_table_all.block_age_month =   split(between(phenotype_table_all.date_of_diagnosis,current_time,'month'),{'month'});
    phenotype_table_all.block_age_year =    split(between(phenotype_table_all.date_of_diagnosis,current_time,'year'),{'year'});
    phenotype_table_all.patient_age_year =  split(between(phenotype_table_all.dob,phenotype_table_all.date_of_diagnosis,'year'),{'year'});


    phenotype_table_all=movevars(phenotype_table_all,'Slide_ID','Before',1);
    phenotype_table_all=movevars(phenotype_table_all,{'Grading';'Local_recurrence';'Metastasis';'date_of_diagnosis';'dob';'batch';'block_age_month';'block_age_year';'patient_age_year'},'After','Slide_ID');

    phenotype_table_all =sortrows(phenotype_table_all,'Grading','ascend');
    writetable(phenotype_table_all, path_batch_all);

    %Save Header CSV
    header_table =get_full_header_name(phenotype_table_all);
    writetable(header_table,path_batch_all_header);
    tend = toc(tStart);    
    fprintf('Processed %s to:\n%s\nTime taken : %s\n',threshold_type,output_path,convert_tic_to_time(tend));
end