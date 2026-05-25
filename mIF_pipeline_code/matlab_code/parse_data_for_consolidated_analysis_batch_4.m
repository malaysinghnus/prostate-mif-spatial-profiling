%Function to do parse all the consolidated data for all detection methods
% Batch 4 : Biopsy dataset
%INPUT
% histogram_data_path: path to CSV files
% output_path: consolidated data output path
% threshold_type: type of threshold to define folder names
%OUTPUT
% Data is saved to output_path folder

% All rights reserved, Malay Singh, A*STAR, BII-CVPD 2024

function parse_data_for_consolidated_analysis_batch_4(histogram_data_path,output_path,threshold_type)

    tStart = tic;

    switch lower(threshold_type)
    
        case 'manual_gmm'
            mat_suffix_date = '20200820'; % Manual GMM on the original images.
            folder_name = 'Manual_GMM';
    
        case 'manual_mean'
            mat_suffix_date = '20220501'; % Manual Mean on the original images.
            folder_name = 'Manual_Mean';
    
        case 'moments'
            mat_suffix_date = '20201201'; % Moments and tophat background removal.
            folder_name = 'TopHat_moments';
    
        case 'rosin_non_zero'
            mat_suffix_date = 'rosin_non_zero_20201201'; % Rosin non zero and tophat background removal.
            folder_name = 'TopHat_rosin_non_zero';
    
        case 'rosin_non_zero_200'
            mat_suffix_date = 'rosin_non_zero_20201201_200'; % Rosin non zero and tophat background removal. radius = 200 pixel
            folder_name = 'TopHat_rosin_non_zero_200';
    
        case 'rosin_non_zero_400'
            mat_suffix_date = 'rosin_non_zero_20201201_400'; % Rosin non zero and tophat background removal. radius = 400 pixel
            folder_name = 'TopHat_rosin_non_zero_400';
    
        case 'rosin_non_zero_1200'
            mat_suffix_date = 'rosin_non_zero_20201201_1200'; % Rosin non zero and tophat background removal. radius = 1200 pixel
            folder_name = 'TopHat_rosin_non_zero_1200';
    
        case 'rosin_non_zero_1600'
            mat_suffix_date = 'rosin_non_zero_20201201_1600'; % Rosin non zero and tophat background removal. radius = 1600 pixel
            folder_name = 'TopHat_rosin_non_zero_1600';
    
        case 'mu_3sigma'
            mat_suffix_date = 'mu_3sigma_20201201'; % Mu +3 sigma and tophat background removal.
            folder_name = 'TopHat_mu_3sigma';
    
        case 'mu_3sigma_moderate'
            mat_suffix_date = 'mu_3sigma_moderate_20201201'; % Mu +3 sigma  moderate and tophat background removal.
            folder_name = 'TopHat_mu_3sigma_moderate';
    
        case 'mu_3sigma_strong'
            mat_suffix_date = 'mu_3sigma_strong_20201201'; % Mu +3 sigma  strong and tophat background removal.
            folder_name = 'TopHat_mu_3sigma_strong';
    
        case 'moments_tri_first_non_zero'
            mat_suffix_date = 'moments_tri_first_non_zero_20201201'; % Moments Trilevel First Non Zero and tophat background removal.
            folder_name = 'TopHat_moments_tri_first_non_zero';
    
        otherwise
            fprintf('Please input one of the following detection methods. Exiting.\n');
            fprintf('moments\n');
            fprintf('rosin_non_zero\n');
            fprintf('rosin_non_zero_200\n');
            fprintf('rosin_non_zero_400\n');
            fprintf('rosin_non_zero_1200\n');
            fprintf('rosin_non_zero_1600\n');
            fprintf('mu_3sigma\n');
            fprintf('mu_3sigma_moderate\n');
            fprintf('mu_3sigma_strong\n');
            fprintf('moments_tri_first_non_zero\n');
            return;
    end
    
    %PDL1    
    PDL1_path_batch_4 = strcat(histogram_data_path,filesep,'S2_PDL1\batch_4\',folder_name,'\PDL1_phenotype_table_enhanced_',mat_suffix_date,'_parsed.csv');
    
    %PD1
    PD1_path_batch_4 = strcat(histogram_data_path,filesep,'S3_PD1\batch_4\',folder_name,'\PD1_phenotype_table_enhanced_',mat_suffix_date,'_parsed.csv');
    
    %Tact
    Tact_path_batch_4 = strcat(histogram_data_path,filesep,'S4_Tact\batch_4\',folder_name,'\Tact_phenotype_table_enhanced_',mat_suffix_date,'_parsed.csv');


    path_batch_all = strcat(output_path,filesep,'All_kits_phenotype_table_',mat_suffix_date,'_parsed.csv');
    path_batch_all_header = strcat(output_path,filesep,'All_kits_phenotype_table_',mat_suffix_date,'_parsed_header.csv');
    
    phenotype_table_PDL1_all = readtable(PDL1_path_batch_4,'PreserveVariableNames',true);
       
    phenotype_table_PD1_all = readtable(PD1_path_batch_4,'PreserveVariableNames',true);
    
    phenotype_table_Tact_all = readtable(Tact_path_batch_4,'PreserveVariableNames',true);
            
    phenotype_table_all = outerjoin(phenotype_table_PDL1_all,phenotype_table_PD1_all, 'Keys',{'Slide_ID','Grading','Local_recurrence','Metastasis','Pathology_ID','date_of_diagnosis','dob','batch','block_age_month','block_age_year','patient_age_year'},'MergeKeys',true);
    phenotype_table_all = outerjoin(phenotype_table_all,phenotype_table_Tact_all, 'Keys',{'Slide_ID','Grading','Local_recurrence','Metastasis','Pathology_ID','date_of_diagnosis','dob','batch','block_age_month','block_age_year','patient_age_year'},'MergeKeys',true);
        
    phenotype_table_all=movevars(phenotype_table_all,'Slide_ID','Before',1);
    phenotype_table_all=movevars(phenotype_table_all,{'Grading';'Local_recurrence';'Metastasis';'date_of_diagnosis';'dob';'batch';'block_age_month';'block_age_year';'patient_age_year'},'After','Slide_ID');
    
    phenotype_table_all =sortrows(phenotype_table_all,'Grading','ascend');
    writetable(phenotype_table_all, path_batch_all);
    
    %Save Header CSV
    header_table =get_full_header_name(phenotype_table_all);
    writetable(header_table,path_batch_all_header);
    tend = toc(tStart);
    fprintf('Time taken : %s\n',convert_tic_to_time(tend));
end