%Function to parse the input table and analyze the distribution of phenotypes with respect to tissue block age and batch.
%INPUT:
%filename_scatter_plot: Path to output figure files
%phenotype_table_all: Already loaded table from the csv file.

%OUTPUT
%All analysis files are saved in input_folder  according to kit name and
%phenotype into filename_scatter_plot/xxx

%Steps
% 1) Extract phenotype columns from the table and define output file name
% 2) Call analyse_correlation_with_tissue_recurrence_analysis() to do and
% save the correlation analysis.
%3) It also calls analyse_grading_with_patient_age() for grading and
%patient age analysis.

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function parse_csv_and_analyse_tissue_recurrence(filename_scatter_plot,phenotype_table_all)
    close all;

%     T_data= rmmissing(phenotype_table_all);
%     phenotype_table_all= rmmissing(phenotype_table_all);

    not_fit_with_multiplier =false; % y = x+b;
    fprintf('Correlation with block recurrence across kits..\n');

    filename  = strcat(filename_scatter_plot,'panCK_Inclusive_percentage_PD1_Tact');
    analyse_correlation_with_tissue_recurrence_analysis(phenotype_table_all.PD1_panCK_Inclusive_percentage,phenotype_table_all.Tact_panCK_Inclusive_percentage, phenotype_table_all.date_of_diagnosis,....
        phenotype_table_all.dob,phenotype_table_all.Local_recurrence, phenotype_table_all.Metastasis, phenotype_table_all.patient_age_year, 'PD1 panCK-SOX10 Inclusive percentage', 'Tact panCK-SOX10 Inclusive percentage', filename, not_fit_with_multiplier);

    filename  = strcat(filename_scatter_plot,'panCK_Inclusive_percentage_PDL1_PD1');
    analyse_correlation_with_tissue_recurrence_analysis(phenotype_table_all.PDL1_panCK_Inclusive_percentage,phenotype_table_all.PD1_panCK_Inclusive_percentage, phenotype_table_all.date_of_diagnosis,.... 
        phenotype_table_all.dob,phenotype_table_all.Local_recurrence, phenotype_table_all.Metastasis,phenotype_table_all.patient_age_year,'PDL1 panCK-SOX10 Inclusive percentage', 'PD1 panCK-SOX10 Inclusive percentage', filename, not_fit_with_multiplier);

    filename  = strcat(filename_scatter_plot,'panCK_Inclusive_percentage_PDL1_Tact');
    analyse_correlation_with_tissue_recurrence_analysis(phenotype_table_all.PDL1_panCK_Inclusive_percentage,phenotype_table_all.Tact_panCK_Inclusive_percentage, phenotype_table_all.date_of_diagnosis,.... 
        phenotype_table_all.dob,phenotype_table_all.Local_recurrence, phenotype_table_all.Metastasis, phenotype_table_all.patient_age_year,'PDL1 panCK-SOX10 Inclusive percentage', 'Tact panCK-SOX10 Inclusive percentage', filename, not_fit_with_multiplier);


    filename  = strcat(filename_scatter_plot,'CD3_Inclusive_percentage_PD1_Tact');
    analyse_correlation_with_tissue_recurrence_analysis(phenotype_table_all.PD1_CD3_Inclusive_percentage,phenotype_table_all.Tact_CD3_Inclusive_percentage, phenotype_table_all.date_of_diagnosis,.... 
        phenotype_table_all.dob,phenotype_table_all.Local_recurrence, phenotype_table_all.Metastasis,phenotype_table_all.patient_age_year,'PD1 CD3 Inclusive percentage', 'Tact CD3 Inclusive percentage', filename, not_fit_with_multiplier);

    filename  = strcat(filename_scatter_plot,'panCK_Inclusive_density_PD1_Tact');
    analyse_correlation_with_tissue_recurrence_analysis(phenotype_table_all.PD1_panCK_Inclusive_density,phenotype_table_all.Tact_panCK_Inclusive_density, phenotype_table_all.date_of_diagnosis,.... 
        phenotype_table_all.dob,phenotype_table_all.Local_recurrence, phenotype_table_all.Metastasis, phenotype_table_all.patient_age_year, 'PD1 panCK-SOX10 Inclusive density', 'Tact panCK-SOX10 Inclusive density', filename, not_fit_with_multiplier);

    filename  = strcat(filename_scatter_plot,'panCK_Inclusive_density_PDL1_PD1');
    analyse_correlation_with_tissue_recurrence_analysis(phenotype_table_all.PDL1_panCK_Inclusive_density,phenotype_table_all.PD1_panCK_Inclusive_density, phenotype_table_all.date_of_diagnosis,.... 
        phenotype_table_all.dob,phenotype_table_all.Local_recurrence, phenotype_table_all.Metastasis,phenotype_table_all.patient_age_year,'PDL1 panCK-SOX10 Inclusive density', 'PD1 panCK-SOX10 Inclusive density', filename, not_fit_with_multiplier);

    filename  = strcat(filename_scatter_plot,'panCK_Inclusive_density_PDL1_Tact');
    analyse_correlation_with_tissue_recurrence_analysis(phenotype_table_all.PDL1_panCK_Inclusive_density,phenotype_table_all.Tact_panCK_Inclusive_density, phenotype_table_all.date_of_diagnosis,.... 
        phenotype_table_all.dob,phenotype_table_all.Local_recurrence, phenotype_table_all.Metastasis, phenotype_table_all.patient_age_year,'PDL1 panCK-SOX10 Inclusive density', 'Tact panCK-SOX10 Inclusive density', filename, not_fit_with_multiplier);


    filename  = strcat(filename_scatter_plot,'CD3_Inclusive_density_PD1_Tact');
    analyse_correlation_with_tissue_recurrence_analysis(phenotype_table_all.PD1_CD3_Inclusive_density,phenotype_table_all.Tact_CD3_Inclusive_density, phenotype_table_all.date_of_diagnosis,.... 
        phenotype_table_all.dob,phenotype_table_all.Local_recurrence, phenotype_table_all.Metastasis,phenotype_table_all.patient_age_year,'PD1 CD3 Inclusive density', 'Tact CD3 Inclusive density', filename, not_fit_with_multiplier);

    filename  = strcat(filename_scatter_plot,'panCK_Inclusive_count_PD1_Tact');
    analyse_correlation_with_tissue_recurrence_analysis(phenotype_table_all.PD1_panCK_Inclusive_count,phenotype_table_all.Tact_panCK_Inclusive_count, phenotype_table_all.date_of_diagnosis,.... 
        phenotype_table_all.dob,phenotype_table_all.Local_recurrence, phenotype_table_all.Metastasis, phenotype_table_all.patient_age_year, 'PD1 panCK-SOX10 Inclusive count', 'Tact panCK-SOX10 Inclusive count', filename, not_fit_with_multiplier);

    filename  = strcat(filename_scatter_plot,'panCK_Inclusive_count_PDL1_PD1');
    analyse_correlation_with_tissue_recurrence_analysis(phenotype_table_all.PDL1_panCK_Inclusive_count,phenotype_table_all.PD1_panCK_Inclusive_count, phenotype_table_all.date_of_diagnosis,.... 
        phenotype_table_all.dob,phenotype_table_all.Local_recurrence, phenotype_table_all.Metastasis,phenotype_table_all.patient_age_year,'PDL1 panCK-SOX10 Inclusive count', 'PD1 panCK-SOX10 Inclusive count', filename, not_fit_with_multiplier);

    filename  = strcat(filename_scatter_plot,'panCK_Inclusive_count_PDL1_Tact');
    analyse_correlation_with_tissue_recurrence_analysis(phenotype_table_all.PDL1_panCK_Inclusive_count,phenotype_table_all.Tact_panCK_Inclusive_count, phenotype_table_all.date_of_diagnosis,.... 
        phenotype_table_all.dob,phenotype_table_all.Local_recurrence, phenotype_table_all.Metastasis, phenotype_table_all.patient_age_year,'PDL1 panCK-SOX10 Inclusive count', 'Tact panCK-SOX10 Inclusive count', filename, not_fit_with_multiplier);


    filename  = strcat(filename_scatter_plot,'CD3_Inclusive_count_PD1_Tact');
    analyse_correlation_with_tissue_recurrence_analysis(phenotype_table_all.PD1_CD3_Inclusive_count,phenotype_table_all.Tact_CD3_Inclusive_count, phenotype_table_all.date_of_diagnosis,.... 
        phenotype_table_all.dob,phenotype_table_all.Local_recurrence, phenotype_table_all.Metastasis,phenotype_table_all.patient_age_year,'PD1 CD3 Inclusive count', 'Tact CD3 Inclusive count', filename, not_fit_with_multiplier);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    filename  = strcat(filename_scatter_plot,'panCK_Exclusive_percentage_PD1_Tact');
    analyse_correlation_with_tissue_recurrence_analysis(phenotype_table_all.PD1_panCK_Exclusive_percentage,phenotype_table_all.Tact_panCK_Exclusive_percentage, phenotype_table_all.date_of_diagnosis,.... 
        phenotype_table_all.dob,phenotype_table_all.Local_recurrence, phenotype_table_all.Metastasis, phenotype_table_all.patient_age_year, 'PD1 panCK-SOX10 Exclusive percentage', 'Tact Exclusive panCK-SOX10 percentage', filename, not_fit_with_multiplier);

    filename  = strcat(filename_scatter_plot,'panCK_Exclusive_percentage_PDL1_PD1');
    analyse_correlation_with_tissue_recurrence_analysis(phenotype_table_all.PDL1_panCK_Exclusive_percentage,phenotype_table_all.PD1_panCK_Exclusive_percentage, phenotype_table_all.date_of_diagnosis,.... 
        phenotype_table_all.dob,phenotype_table_all.Local_recurrence, phenotype_table_all.Metastasis,phenotype_table_all.patient_age_year,'PDL1 panCK-SOX10 Exclusive percentage', 'PD1 panCK-SOX10 Exclusive percentage', filename, not_fit_with_multiplier);

    filename  = strcat(filename_scatter_plot,'panCK_Exclusive_percentage_PDL1_Tact');
    analyse_correlation_with_tissue_recurrence_analysis(phenotype_table_all.PDL1_panCK_Exclusive_percentage,phenotype_table_all.Tact_panCK_Exclusive_percentage, phenotype_table_all.date_of_diagnosis,.... 
        phenotype_table_all.dob,phenotype_table_all.Local_recurrence, phenotype_table_all.Metastasis, phenotype_table_all.patient_age_year,'PDL1 panCK-SOX10 Exclusive percentage', 'Tact panCK-SOX10 Exclusive percentage', filename, not_fit_with_multiplier);


    filename  = strcat(filename_scatter_plot,'CD3_Exclusive_percentage_PD1_Tact');
    analyse_correlation_with_tissue_recurrence_analysis(phenotype_table_all.PD1_CD3_Exclusive_percentage,phenotype_table_all.Tact_CD3_Exclusive_percentage, phenotype_table_all.date_of_diagnosis,.... 
        phenotype_table_all.dob,phenotype_table_all.Local_recurrence, phenotype_table_all.Metastasis,phenotype_table_all.patient_age_year,'PD1 CD3 Exclusive percentage', 'Tact CD3 Exclusive percentage', filename, not_fit_with_multiplier);

    filename  = strcat(filename_scatter_plot,'panCK_Exclusive_density_PD1_Tact');
    analyse_correlation_with_tissue_recurrence_analysis(phenotype_table_all.PD1_panCK_Exclusive_density,phenotype_table_all.Tact_panCK_Exclusive_density, phenotype_table_all.date_of_diagnosis,.... 
        phenotype_table_all.dob,phenotype_table_all.Local_recurrence, phenotype_table_all.Metastasis, phenotype_table_all.patient_age_year, 'PD1 panCK-SOX10 Exclusive density', 'Tact panCK-SOX10 Exclusive density', filename, not_fit_with_multiplier);

    filename  = strcat(filename_scatter_plot,'panCK_Exclusive_density_PDL1_PD1');
    analyse_correlation_with_tissue_recurrence_analysis(phenotype_table_all.PDL1_panCK_Exclusive_density,phenotype_table_all.PD1_panCK_Exclusive_density, phenotype_table_all.date_of_diagnosis,.... 
        phenotype_table_all.dob,phenotype_table_all.Local_recurrence, phenotype_table_all.Metastasis,phenotype_table_all.patient_age_year,'PDL1 panCK-SOX10 Exclusive density', 'PD1 panCK-SOX10 Exclusive density', filename, not_fit_with_multiplier);

    filename  = strcat(filename_scatter_plot,'panCK_Exclusive_density_PDL1_Tact');
    analyse_correlation_with_tissue_recurrence_analysis(phenotype_table_all.PDL1_panCK_Exclusive_density,phenotype_table_all.Tact_panCK_Exclusive_density, phenotype_table_all.date_of_diagnosis,.... 
        phenotype_table_all.dob,phenotype_table_all.Local_recurrence, phenotype_table_all.Metastasis, phenotype_table_all.patient_age_year,'PDL1 panCK-SOX10 Exclusive density', 'Tact panCK-SOX10 Exclusive density', filename, not_fit_with_multiplier);


    filename  = strcat(filename_scatter_plot,'CD3_Exclusive_density_PD1_Tact');
    analyse_correlation_with_tissue_recurrence_analysis(phenotype_table_all.PD1_CD3_Exclusive_density,phenotype_table_all.Tact_CD3_Exclusive_density, phenotype_table_all.date_of_diagnosis,.... 
        phenotype_table_all.dob,phenotype_table_all.Local_recurrence, phenotype_table_all.Metastasis,phenotype_table_all.patient_age_year,'PD1 CD3 Exclusive density', 'Tact CD3 Exclusive density', filename, not_fit_with_multiplier);

    filename  = strcat(filename_scatter_plot,'panCK_Exclusive_count_PD1_Tact');
    analyse_correlation_with_tissue_recurrence_analysis(phenotype_table_all.PD1_panCK_Exclusive_count,phenotype_table_all.Tact_panCK_Exclusive_count, phenotype_table_all.date_of_diagnosis,.... 
        phenotype_table_all.dob,phenotype_table_all.Local_recurrence, phenotype_table_all.Metastasis, phenotype_table_all.patient_age_year, 'PD1 panCK-SOX10 Exclusive count', 'Tact panCK-SOX10 Exclusive count', filename, not_fit_with_multiplier);

    filename  = strcat(filename_scatter_plot,'panCK_Exclusive_count_PDL1_PD1');
    analyse_correlation_with_tissue_recurrence_analysis(phenotype_table_all.PDL1_panCK_Exclusive_count,phenotype_table_all.PD1_panCK_Exclusive_count, phenotype_table_all.date_of_diagnosis,.... 
        phenotype_table_all.dob,phenotype_table_all.Local_recurrence, phenotype_table_all.Metastasis,phenotype_table_all.patient_age_year,'PDL1 panCK-SOX10 Exclusive count', 'PD1 panCK-SOX10 Exclusive count', filename, not_fit_with_multiplier);

    filename  = strcat(filename_scatter_plot,'panCK_Exclusive_count_PDL1_Tact');
    analyse_correlation_with_tissue_recurrence_analysis(phenotype_table_all.PDL1_panCK_Exclusive_count,phenotype_table_all.Tact_panCK_Exclusive_count, phenotype_table_all.date_of_diagnosis,.... 
        phenotype_table_all.dob,phenotype_table_all.Local_recurrence, phenotype_table_all.Metastasis, phenotype_table_all.patient_age_year,'PDL1 panCK-SOX10 Exclusive count', 'Tact panCK-SOX10 Exclusive count', filename, not_fit_with_multiplier);


    filename  = strcat(filename_scatter_plot,'CD3_Exclusive_count_PD1_Tact');
    analyse_correlation_with_tissue_recurrence_analysis(phenotype_table_all.PD1_CD3_Exclusive_count,phenotype_table_all.Tact_CD3_Exclusive_count, phenotype_table_all.date_of_diagnosis,.... 
        phenotype_table_all.dob,phenotype_table_all.Local_recurrence, phenotype_table_all.Metastasis,phenotype_table_all.patient_age_year,'PD1 CD3 Exclusive count', 'Tact CD3 Exclusive count', filename, not_fit_with_multiplier);
    
    
    fit_with_multiplier  =true; % y = ax+b;
    fprintf('Correlation across tissue area and nuclei counts..\n');
    filename  = strcat(filename_scatter_plot,'PDL1_nuclei_count_tissue_area');
    analyse_correlation_with_tissue_recurrence_analysis(phenotype_table_all.PDL1_nuclei_count,phenotype_table_all.PDL1_total_tissue_area_in_mm,phenotype_table_all.date_of_diagnosis,.... 
        phenotype_table_all.dob,phenotype_table_all.Local_recurrence, phenotype_table_all.Metastasis,phenotype_table_all.patient_age_year, 'PDL1 Nuclei Count', 'PDL1 Tissue Area (mm)', filename, fit_with_multiplier);

    filename  = strcat(filename_scatter_plot,'PD1_nuclei_count_tissue_area');
    analyse_correlation_with_tissue_recurrence_analysis(phenotype_table_all.PD1_nuclei_count,phenotype_table_all.PD1_total_tissue_area_in_mm, phenotype_table_all.date_of_diagnosis,.... 
        phenotype_table_all.dob,phenotype_table_all.Local_recurrence, phenotype_table_all.Metastasis,phenotype_table_all.patient_age_year,'PD1 Nuclei Count', 'PD1 Tissue Area (mm)', filename, fit_with_multiplier);
     
    filename  = strcat(filename_scatter_plot,'Tact_nuclei_count_tissue_area');
    analyse_correlation_with_tissue_recurrence_analysis(phenotype_table_all.Tact_nuclei_count,phenotype_table_all.Tact_total_tissue_area_in_mm, phenotype_table_all.date_of_diagnosis,.... 
        phenotype_table_all.dob,phenotype_table_all.Local_recurrence, phenotype_table_all.Metastasis,phenotype_table_all.patient_age_year,'Tact Nuclei Count', 'Tact Tissue Area (mm)', filename, fit_with_multiplier);        
    
    close all;
end