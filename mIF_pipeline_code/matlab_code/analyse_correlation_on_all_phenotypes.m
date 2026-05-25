%Function to parse the input phenotype table  and do correlation analysis
%INPUT:
% filename_scatter_plot: Phenotype table
% phenotype_table_all: true then use y=ax+b  else use y=x+b for fitting.

%OUTPUT
%All analysis files are saved in input_folder  according to kit name and
%phenotype into filename_scatter_plot/xxx

%Steps
% 1) Extract phenotype columns and define output file name for various kits
% 2) Do correlation analysis by analyse_correlation()
% 3) Here we are mostly focusing on how the phenotype are relate within the
% kit and across kits. Percentage and density are closely related.
% A metric if found across mutliple kits then it should be very similar.
% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function analyse_correlation_on_all_phenotypes(filename_scatter_plot,phenotype_table_all)

%     phenotype_table_all= rmmissing(phenotype_table_all);
    

    not_fit_with_multiplier =false; % y = x+b;
    fprintf('Correlation across kits..\n');
    
    filename  = strcat(filename_scatter_plot,'CD3_Inclusive_count_PD1_Tact');
    analyse_correlation(phenotype_table_all.PD1_CD3_Inclusive_count,phenotype_table_all.Tact_CD3_Inclusive_count, 'PD1 CD3 Inclusive count', 'Tact CD3 Inclusive count', filename, not_fit_with_multiplier);

    filename  = strcat(filename_scatter_plot,'CD3_Inclusive_density_PD1_Tact');
    analyse_correlation(phenotype_table_all.PD1_CD3_Inclusive_density,phenotype_table_all.Tact_CD3_Inclusive_density, 'PD1 CD3 Inclusive density', 'Tact CD3 Inclusive density', filename, not_fit_with_multiplier);

    filename  = strcat(filename_scatter_plot,'CD3_Inclusive_percentage_PD1_Tact');
    analyse_correlation(phenotype_table_all.PD1_CD3_Inclusive_percentage,phenotype_table_all.Tact_CD3_Inclusive_percentage, 'PD1 CD3 Inclusive percentage', 'Tact CD3 Inclusive percentage', filename, not_fit_with_multiplier);

    filename  = strcat(filename_scatter_plot,'CD3_Exclusive_count_PD1_Tact');
    analyse_correlation(phenotype_table_all.PD1_CD3_Exclusive_count,phenotype_table_all.Tact_CD3_Exclusive_count, 'PD1 CD3 Exclusive count', 'Tact CD3 Exclusive count', filename, not_fit_with_multiplier);

    filename  = strcat(filename_scatter_plot,'CD3_Exclusive_density_PD1_Tact');
    analyse_correlation(phenotype_table_all.PD1_CD3_Exclusive_density,phenotype_table_all.Tact_CD3_Exclusive_density, 'PD1 CD3 Exclusive density', 'Tact CD3 Exclusive density', filename, not_fit_with_multiplier);

    filename  = strcat(filename_scatter_plot,'CD3_Exclusive_percentage_PD1_Tact');
    analyse_correlation(phenotype_table_all.PD1_CD3_Exclusive_percentage,phenotype_table_all.Tact_CD3_Exclusive_percentage, 'PD1 CD3 Exclusive percentage', 'Tact CD3 Exclusive percentage', filename, not_fit_with_multiplier);



    filename  = strcat(filename_scatter_plot,'panCK_Inclusive_count_PDL1_PD1');
    analyse_correlation(phenotype_table_all.PDL1_panCK_Inclusive_count,phenotype_table_all.PD1_panCK_Inclusive_count, 'PDL1 panCK-SOX10 Inclusive count', 'PD1 panCK-SOX10 Inclusive count', filename, not_fit_with_multiplier);

    filename  = strcat(filename_scatter_plot,'panCK_Inclusive_count_PDL1_Tact');
    analyse_correlation(phenotype_table_all.PDL1_panCK_Inclusive_count,phenotype_table_all.Tact_panCK_Inclusive_count, 'PDL1 panCK-SOX10 Inclusive count', 'Tact panCK-SOX10 Inclusive count', filename, not_fit_with_multiplier);

    filename  = strcat(filename_scatter_plot,'panCK_Inclusive_count_PD1_Tact');
    analyse_correlation(phenotype_table_all.PD1_panCK_Inclusive_count,phenotype_table_all.Tact_panCK_Inclusive_count, 'PD1 panCK-SOX10 Inclusive count' , 'Tact panCK-SOX10 Inclusive count', filename, not_fit_with_multiplier);

    filename  = strcat(filename_scatter_plot,'nuclei_count_PDL1_PD1');
    analyse_correlation(phenotype_table_all.PDL1_nuclei_count,phenotype_table_all.PD1_nuclei_count, 'PDL1 Nuclei count', 'PD1 Nuclei count', filename, not_fit_with_multiplier);

    filename  = strcat(filename_scatter_plot,'nuclei_count_PDL1_Tact');
    analyse_correlation(phenotype_table_all.PDL1_nuclei_count,phenotype_table_all.Tact_nuclei_count, 'PDL1 Nuclei count', 'Tact Nuclei count', filename, not_fit_with_multiplier);

    filename  = strcat(filename_scatter_plot,'nuclei_count_PD1_Tact');
    analyse_correlation(phenotype_table_all.PD1_nuclei_count,phenotype_table_all.Tact_nuclei_count, 'PD1 Nuclei count', 'Tact Nuclei count', filename, not_fit_with_multiplier);

    filename  = strcat(filename_scatter_plot,'panCK_Inclusive_density_PDL1_PD1');
    analyse_correlation(phenotype_table_all.PDL1_panCK_Inclusive_density,phenotype_table_all.PD1_panCK_Inclusive_density, 'PDL1 panCK-SOX10 Inclusive density', 'PD1 panCK-SOX10 Inclusive density', filename, not_fit_with_multiplier);

    filename  = strcat(filename_scatter_plot,'panCK_Inclusive_density_PDL1_Tact');
    analyse_correlation(phenotype_table_all.PDL1_panCK_Inclusive_density,phenotype_table_all.Tact_panCK_Inclusive_density, 'PDL1 panCK-SOX10 Inclusive density', 'Tact panCK-SOX10 Inclusive density', filename, not_fit_with_multiplier);

    filename  = strcat(filename_scatter_plot,'panCK_Inclusive_density_PD1_Tact');
    analyse_correlation(phenotype_table_all.PD1_panCK_Inclusive_density,phenotype_table_all.Tact_panCK_Inclusive_density, 'PD1 panCK-SOX10 Inclusive density', 'Tact panCK-SOX10 Inclusive density', filename, not_fit_with_multiplier);

    filename  = strcat(filename_scatter_plot,'panCK_Inclusive_percentage_PDL1_PD1');
    analyse_correlation(phenotype_table_all.PDL1_panCK_Inclusive_percentage,phenotype_table_all.PD1_panCK_Inclusive_percentage, 'PDL1 panCK-SOX10 Inclusive percentage', 'PD1 panCK-SOX10 Inclusive percentage', filename, not_fit_with_multiplier);

    filename  = strcat(filename_scatter_plot,'panCK_Inclusive_percentage_PDL1_Tact');
    analyse_correlation(phenotype_table_all.PDL1_panCK_Inclusive_percentage,phenotype_table_all.Tact_panCK_Inclusive_percentage, 'PDL1 panCK-SOX10 Inclusive percentage', 'Tact panCK-SOX10 Inclusive percentage', filename, not_fit_with_multiplier);

    filename  = strcat(filename_scatter_plot,'panCK_Inclusive_percentage_PD1_Tact');
    analyse_correlation(phenotype_table_all.PD1_panCK_Inclusive_percentage,phenotype_table_all.Tact_panCK_Inclusive_percentage, 'PD1 panCK-SOX10 Inclusive percentage', 'Tact panCK-SOX10 Inclusive percentage', filename, not_fit_with_multiplier);

    
    
    
    
    


    filename  = strcat(filename_scatter_plot,'panCK_Exclusive_count_PDL1_PD1');
    analyse_correlation(phenotype_table_all.PDL1_panCK_Exclusive_count,phenotype_table_all.PD1_panCK_Exclusive_count, 'PDL1 panCK-SOX10 Exclusive count', 'PD1 panCK-SOX10 Exclusive count', filename, not_fit_with_multiplier);

    filename  = strcat(filename_scatter_plot,'panCK_Exclusive_count_PDL1_Tact');
    analyse_correlation(phenotype_table_all.PDL1_panCK_Exclusive_count,phenotype_table_all.Tact_panCK_Exclusive_count, 'PDL1 panCK-SOX10 Exclusive count', 'Tact panCK-SOX10 Exclusive count', filename, not_fit_with_multiplier);

    filename  = strcat(filename_scatter_plot,'panCK_Exclusive_count_PD1_Tact');
    analyse_correlation(phenotype_table_all.PD1_panCK_Exclusive_count,phenotype_table_all.Tact_panCK_Exclusive_count, 'PD1 panCK-SOX10 Exclusive count' , 'Tact panCK-SOX10 Exclusive count', filename, not_fit_with_multiplier);

    
    filename  = strcat(filename_scatter_plot,'panCK_Exclusive_density_PDL1_PD1');
    analyse_correlation(phenotype_table_all.PDL1_panCK_Exclusive_density,phenotype_table_all.PD1_panCK_Exclusive_density, 'PDL1 panCK-SOX10 Exclusive density', 'PD1 panCK-SOX10 Exclusive density', filename, not_fit_with_multiplier);

    filename  = strcat(filename_scatter_plot,'panCK_Exclusive_density_PDL1_Tact');
    analyse_correlation(phenotype_table_all.PDL1_panCK_Exclusive_density,phenotype_table_all.Tact_panCK_Exclusive_density, 'PDL1 panCK-SOX10 Exclusive density', 'Tact panCK-SOX10 Exclusive density', filename, not_fit_with_multiplier);

    filename  = strcat(filename_scatter_plot,'panCK_Exclusive_density_PD1_Tact');
    analyse_correlation(phenotype_table_all.PD1_panCK_Exclusive_density,phenotype_table_all.Tact_panCK_Exclusive_density, 'PD1 panCK-SOX10 Exclusive density', 'Tact panCK-SOX10 Exclusive density', filename, not_fit_with_multiplier);

    filename  = strcat(filename_scatter_plot,'panCK_Exclusive_percentage_PDL1_PD1');
    analyse_correlation(phenotype_table_all.PDL1_panCK_Exclusive_percentage,phenotype_table_all.PD1_panCK_Exclusive_percentage, 'PDL1 panCK-SOX10 Exclusive percentage', 'PD1 panCK-SOX10 Exclusive percentage', filename, not_fit_with_multiplier);

    filename  = strcat(filename_scatter_plot,'panCK_Exclusive_percentage_PDL1_Tact');
    analyse_correlation(phenotype_table_all.PDL1_panCK_Exclusive_percentage,phenotype_table_all.Tact_panCK_Exclusive_percentage, 'PDL1 panCK-SOX10 Exclusive percentage', 'Tact panCK-SOX10 Exclusive percentage', filename, not_fit_with_multiplier);

    filename  = strcat(filename_scatter_plot,'panCK_Exclusive_percentage_PD1_Tact');
    analyse_correlation(phenotype_table_all.PD1_panCK_Exclusive_percentage,phenotype_table_all.Tact_panCK_Exclusive_percentage, 'PD1 panCK-SOX10 Exclusive percentage', 'Tact panCK-SOX10 Exclusive percentage', filename, not_fit_with_multiplier);

    
    fit_with_multiplier =true; % y = ax+b;

%     fprintf('Correlation across percentage and density in each phenotype..\n');
%     filename  = strcat(filename_scatter_plot,'PDL1_CD8');
%     analyse_correlation(phenotype_table_all.PDL1_CD8_density,phenotype_table_all.PDL1_CD8_percentage, 'PDL1 CD8 Density', 'PDL1 CD8 Percentage', filename, fit_with_multiplier);
% 
%     filename  = strcat(filename_scatter_plot,'PDL1_CD68');
%     analyse_correlation(phenotype_table_all.PDL1_CD68_density,phenotype_table_all.PDL1_CD68_percentage, 'PDL1 CD68 Density', 'PDL1 CD68 Percentage', filename, fit_with_multiplier);
% 
%     filename  = strcat(filename_scatter_plot,'PDL1_PDL1');
%     analyse_correlation(phenotype_table_all.PDL1_PDL1_density,phenotype_table_all.PDL1_PDL1_percentage, 'PDL1 PDL1 Density', 'PDL1 PDL1 Percentage', filename, fit_with_multiplier);
% 
%     filename  = strcat(filename_scatter_plot,'PDL1_panCK');
%     analyse_correlation(phenotype_table_all.PDL1_panCK_density,phenotype_table_all.PDL1_panCK_percentage, 'PDL1 panCK-SOX10 Density', 'PDL1 panCK-SOX10 Percentage', filename, fit_with_multiplier);
% 
% 
%     filename  = strcat(filename_scatter_plot,'PDL1_Pro_Tumor_Macrophage');
%     analyse_correlation(phenotype_table_all.PDL1_Pro_tumor_Macrophage_density,phenotype_table_all.PDL1_Pro_tumor_Macrophage_percentage, 'PDL1 Pro-tumor Macrophage Density', 'PDL1 Pro-tumor Macrophage Percentage', filename, fit_with_multiplier);
% 
%     filename  = strcat(filename_scatter_plot,'PDL1_Immune_Evading_Carcinoma');
%     analyse_correlation(phenotype_table_all.PDL1_Immune_Evading_Carcinoma_density,phenotype_table_all.PDL1_Immune_Evading_Carcinoma_percentage, 'PDL1 Immune Evading Carcinoma Density', 'PDL1 Immune Evading Carcinoma Percentage', filename, fit_with_multiplier);
% 
%     filename  = strcat(filename_scatter_plot,'PD1_CD45RO');
%     analyse_correlation(phenotype_table_all.PD1_CD45RO_density,phenotype_table_all.PD1_CD45RO_percentage, 'PD1 CD45RO Density', 'PD1 CD45RO Percentage', filename, fit_with_multiplier);
% 
% 
%     filename  = strcat(filename_scatter_plot,'PD1_PD1');
%     analyse_correlation(phenotype_table_all.PD1_PD1_density,phenotype_table_all.PD1_PD1_percentage, 'PD1 PD1 Density', 'PD1 PD1 Percentage', filename, fit_with_multiplier);
% 
% 
%     filename  = strcat(filename_scatter_plot,'PD1_CD3');
%     analyse_correlation(phenotype_table_all.PD1_CD3_density,phenotype_table_all.PD1_CD3_percentage, 'PD1 CD3 Density', 'PD1 CD3 Percentage', filename, fit_with_multiplier);
% 
% 
%     filename  = strcat(filename_scatter_plot,'PD1_panCK');
%     analyse_correlation(phenotype_table_all.PD1_panCK_density,phenotype_table_all.PD1_panCK_percentage, 'PD1 panCK-SOX10 Density', 'PD1 panCK-SOX10 Percentage', filename, fit_with_multiplier);
% 
% 
%     filename  = strcat(filename_scatter_plot,'PD1_Memory_T_Cells');
%     analyse_correlation(phenotype_table_all.PD1_Memory_T_Cells_density,phenotype_table_all.PD1_Memory_T_Cells_percentage, 'PD1 Memory T Cells Density', 'PD1 Memory T Cells Percentage', filename, fit_with_multiplier);
% 
% 
%     filename  = strcat(filename_scatter_plot,'PD1_Exhausted_Memory_Cells');
%     analyse_correlation(phenotype_table_all.PD1_Exhausted_Memory_Cells_density,phenotype_table_all.PD1_Exhausted_Memory_Cells_percentage, 'PD1 Exhausted Memory Cells Density', 'PD1 Exhausted Memory Cells Percentage', filename, fit_with_multiplier);
% 
%     filename  = strcat(filename_scatter_plot,'PD1_Exhausted_T_Cells');
%     analyse_correlation(phenotype_table_all.PD1_Exhausted_T_Cells_density,phenotype_table_all.PD1_Exhausted_T_Cells_percentage, 'PD1 Exhausted T Cells Density', 'PD1 Exhausted T Cells Percentage', filename, fit_with_multiplier);
% 
%     filename  = strcat(filename_scatter_plot,'PD1_Exhausted_Memory_T_Cells');
%     analyse_correlation(phenotype_table_all.PD1_Exhausted_Memory_T_Cells_density,phenotype_table_all.PD1_Exhausted_Memory_T_Cells_percentage, 'PD1 Exhausted Memory T Cells Density', 'PD1 Exhausted Memory T Cells Percentage', filename, fit_with_multiplier);
% 
% 
%     filename  = strcat(filename_scatter_plot,'Tact_Ki67');
%     analyse_correlation(phenotype_table_all.Tact_Ki67_density,phenotype_table_all.Tact_Ki67_percentage, 'Tact Ki67 Density', 'Tact Ki67 Percentage', filename, fit_with_multiplier);
% 
%     filename  = strcat(filename_scatter_plot,'Tact_Granzyme_B');
%     analyse_correlation(phenotype_table_all.Tact_Granzyme_B_density,phenotype_table_all.Tact_Granzyme_B_percentage, 'Tact Granzyme B Density', 'Tact Granzyme B Percentage', filename, fit_with_multiplier);
% 
%     filename  = strcat(filename_scatter_plot,'Tact_CD3');
%     analyse_correlation(phenotype_table_all.Tact_CD3_density,phenotype_table_all.Tact_CD3_percentage, 'Tact CD3 Density', 'Tact CD3 Percentage', filename, fit_with_multiplier);
% 
% 
%     filename  = strcat(filename_scatter_plot,'Tact_panCK');
%     analyse_correlation(phenotype_table_all.Tact_panCK_density,phenotype_table_all.Tact_panCK_percentage, 'Tact panCK-SOX10 Density', 'Tact panCK-SOX10 Percentage', filename, fit_with_multiplier);
% 
% 
%     filename  = strcat(filename_scatter_plot,'Tact_Cytotoxic_T_Cells');
%     analyse_correlation(phenotype_table_all.Tact_Cytotoxic_T_Cells_density,phenotype_table_all.Tact_Cytotoxic_T_Cells_percentage, 'Tact Cytotoxic T Cells Density', 'Tact Cytotoxic T Cells Percentage', filename, fit_with_multiplier);
% 
%     filename  = strcat(filename_scatter_plot,'Tact_Activated_T_Cells');
%     analyse_correlation(phenotype_table_all.Tact_Activated_T_Cells_density,phenotype_table_all.Tact_Activated_T_Cells_percentage, 'Tact Activated T Cells Density', 'Tact Activated T Cells Percentage', filename, fit_with_multiplier);
% 
%     filename  = strcat(filename_scatter_plot,'Tact_Activated_Cytotoxic_Lymphocytes');
%     analyse_correlation(phenotype_table_all.Tact_Activated_Cytotoxic_Lymphocytes_density,phenotype_table_all.Tact_Activated_Cytotoxic_Lymphocytes_percentage, 'Tact Activated Cytotoxic Lymphocytes Density', 'Tact Activated Cytotoxic Lymphocytes Percentage', filename, fit_with_multiplier);
% 
%     filename  = strcat(filename_scatter_plot,'Tact_Activated_Cytotoxic_T_Cells');
%     analyse_correlation(phenotype_table_all.Tact_Activated_Cytotoxic_T_Cells_density,phenotype_table_all.Tact_Activated_Cytotoxic_T_Cells_percentage, 'Tact Activated Cytotoxic T Cells Density', 'Tact Activated Cytotoxic T Cells Percentage', filename, fit_with_multiplier);
% 
%     filename  = strcat(filename_scatter_plot,'Tact_Proliferative_Tumor_Index');
%     analyse_correlation(phenotype_table_all.Tact_Proliferative_Tumor_Index_density,phenotype_table_all.Tact_Proliferative_Tumor_Index_percentage, 'Tact Proliferative Tumor Index Density', 'Tact Proliferative Tumor Index Percentage', filename, fit_with_multiplier);

      
    fprintf('Correlation across tissue area and nuclei counts..\n');
    filename  = strcat(filename_scatter_plot,'PDL1_nuclei_count_tissue_area');
    analyse_correlation(phenotype_table_all.PDL1_nuclei_count,phenotype_table_all.PDL1_total_tissue_area_in_mm, 'PDL1 Nuclei Count', 'PDL1 Tissue Area (mm)', filename, fit_with_multiplier);


    filename  = strcat(filename_scatter_plot,'PD1_nuclei_count_tissue_area');
    analyse_correlation(phenotype_table_all.PD1_nuclei_count,phenotype_table_all.PD1_total_tissue_area_in_mm, 'PD1 Nuclei Count', 'PD1 Tissue Area (mm)', filename, fit_with_multiplier);
    
      
    filename  = strcat(filename_scatter_plot,'Tact_nuclei_count_tissue_area');
    analyse_correlation(phenotype_table_all.Tact_nuclei_count,phenotype_table_all.Tact_total_tissue_area_in_mm, 'Tact Nuclei Count', 'Tact Tissue Area (mm)', filename, fit_with_multiplier);

    
end