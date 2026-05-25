%Script to consolidate qupath features after computing qupath features into
%individual mat files inside WSI
%Steps:
%1) Read the Mat file in the individual slide mat file.
%2) Read the qupath feature.
%3) Consolidate to one CSV and MAT files.


% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020
%This is a backup version

% clear all;clc;close all

tStart = tic;

folder_path = 'D:\codes\Multiplex_Ultivue\global_nuclei_mask_Nov_2019\';

path_list = dir(folder_path);


PDL1_names=["biopsy_resection_number","qptiff_name","kit_name", ...
    "PDL1_nuclei_count","PDL1_total_tissue_area_in_pixel","PDL1_total_tissue_area_in_mm",...
    "PDL1_DAPI_mean_vector_mean","PDL1_DAPI_mean_vector_std","PDL1_DAPI_mean_vector_std_err",...
    "PDL1_DAPI_mean_vector_min","PDL1_DAPI_mean_vector_max","PDL1_DAPI_mean_vector_median","PDL1_DAPI_mean_vector_mode",...
    "PDL1_CD8_mean_vector_mean","PDL1_CD8_mean_vector_std","PDL1_CD8_mean_vector_std_err",...
    "PDL1_CD8_mean_vector_min","PDL1_CD8_mean_vector_max","PDL1_CD8_mean_vector_median","PDL1_CD8_mean_vector_mode",...
    "PDL1_CD68_mean_vector_mean","PDL1_CD68_mean_vector_std","PDL1_CD68_mean_vector_std_err",...
    "PDL1_CD68_mean_vector_min","PDL1_CD68_mean_vector_max","PDL1_CD68_mean_vector_median","PDL1_CD68_mean_vector_mode",...
    "PDL1_PDL1_mean_vector_mean","PDL1_PDL1_mean_vector_std","PDL1_PDL1_mean_vector_std_err",...
    "PDL1_PDL1_mean_vector_min","PDL1_PDL1_mean_vector_max","PDL1_PDL1_mean_vector_median","PDL1_PDL1_mean_vector_std_mode",...
    "PDL1_panCK_mean_vector_mean","PDL1_panCK_mean_vector_std","PDL1_panCK_mean_vector_std_err",...
    "PDL1_panCK_mean_vector_min","PDL1_panCK_mean_vector_max","PDL1_panCK_mean_vector_median","PDL1_panCK_mean_vector_mode",...
    "PDL1_CD8_Inclusive_count", "PDL1_CD68_Inclusive_count", "PDL1_PDL1_Inclusive_count", "PDL1_panCK_Inclusive_count", "PDL1_CD8_CD68_Inclusive_count",...
    "PDL1_CD8_PDL1_Inclusive_count", "PDL1_CD8_panCK_Inclusive_count",...
    "PDL1_CD68_PDL1_Inclusive_count", "PDL1_CD68_panCK_Inclusive_count", "PDL1_PDL1_panCK_Inclusive_count", "PDL1_CD8_CD68_PDL1_Inclusive_count",...
    "PDL1_CD8_CD68_panCK_Inclusive_count", "PDL1_CD68_PDL1_panCK_Inclusive_count",...
    "PDL1_CD8_PDL1_panCK_Inclusive_count", "PDL1_CD8_CD68_PDL1_panCK_Inclusive_count", "PDL1_CD8_Exclusive_count" , "PDL1_CD68_Exclusive_count",....
    "PDL1_PDL1_Exclusive_count", "PDL1_panCK_Exclusive_count", "PDL1_CD8_CD68_Exclusive_count",...
    "PDL1_CD8_PDL1_Exclusive_count", "PDL1_CD8_panCK_Exclusive_count", "PDL1_CD68_PDL1_Exclusive_Pro_Tumor_Macrophage_count",...
    "PDL1_CD68_panCK_Exclusive_count","PDL1_PDL1_panCK_Exclusive_Immune_Evading_Carcinoma_count","PDL1_CD8_CD68_PDL1_Exclusive_count",....
    "PDL1_CD8_CD68_panCK_Exclusive_count", "PDL1_CD68_PDL1_panCK_Exclusive_count","PDL1_CD8_PDL1_panCK_Exclusive_count","PDL1_Negative_count",....
    "PDL1_CD8_Inclusive_density", "PDL1_CD68_Inclusive_density", "PDL1_PDL1_Inclusive_density", "PDL1_panCK_Inclusive_density", "PDL1_CD8_CD68_Inclusive_density",...
    "PDL1_CD8_PDL1_Inclusive_density", "PDL1_CD8_panCK_Inclusive_density",...
    "PDL1_CD68_PDL1_Inclusive_density", "PDL1_CD68_panCK_Inclusive_density", "PDL1_PDL1_panCK_Inclusive_density", "PDL1_CD8_CD68_PDL1_Inclusive_density",...
    "PDL1_CD8_CD68_panCK_Inclusive_density", "PDL1_CD68_PDL1_panCK_Inclusive_density",...
    "PDL1_CD8_PDL1_panCK_Inclusive_density", "PDL1_CD8_CD68_PDL1_panCK_Inclusive_density", "PDL1_CD8_Exclusive_density" , "PDL1_CD68_Exclusive_density",....
    "PDL1_PDL1_Exclusive_density", "PDL1_panCK_Exclusive_density", "PDL1_CD8_CD68_Exclusive_density",...
    "PDL1_CD8_PDL1_Exclusive_density", "PDL1_CD8_panCK_Exclusive_density", "PDL1_CD68_PDL1_Exclusive_Pro_Tumor_Macrophage_density",...
    "PDL1_CD68_panCK_Exclusive_density","PDL1_PDL1_panCK_Exclusive_Immune_Evading_Carcinoma_density","PDL1_CD8_CD68_PDL1_Exclusive_density",....
    "PDL1_CD8_CD68_panCK_Exclusive_density", "PDL1_CD68_PDL1_panCK_Exclusive_density","PDL1_CD8_PDL1_panCK_Exclusive_density","PDL1_Negative_density",....
    "PDL1_CD8_Inclusive_percentage", "PDL1_CD68_Inclusive_percentage", "PDL1_PDL1_Inclusive_percentage", "PDL1_panCK_Inclusive_percentage", "PDL1_CD8_CD68_Inclusive_percentage",...
    "PDL1_CD8_PDL1_Inclusive_percentage", "PDL1_CD8_panCK_Inclusive_percentage",...
    "PDL1_CD68_PDL1_Inclusive_percentage", "PDL1_CD68_panCK_Inclusive_percentage", "PDL1_PDL1_panCK_Inclusive_percentage", "PDL1_CD8_CD68_PDL1_Inclusive_percentage",...
    "PDL1_CD8_CD68_panCK_Inclusive_percentage", "PDL1_CD68_PDL1_panCK_Inclusive_percentage",...
    "PDL1_CD8_PDL1_panCK_Inclusive_percentage", "PDL1_CD8_CD68_PDL1_panCK_Inclusive_percentage", "PDL1_CD8_Exclusive_percentage" , "PDL1_CD68_Exclusive_percentage",....
    "PDL1_PDL1_Exclusive_percentage", "PDL1_panCK_Exclusive_percentage", "PDL1_CD8_CD68_Exclusive_percentage",...
    "PDL1_CD8_PDL1_Exclusive_percentage", "PDL1_CD8_panCK_Exclusive_percentage", "PDL1_CD68_PDL1_Exclusive_Pro_Tumor_Macrophage_percentage",...
    "PDL1_CD68_panCK_Exclusive_percentage","PDL1_PDL1_panCK_Exclusive_Immune_Evading_Carcinoma_percentage","PDL1_CD8_CD68_PDL1_Exclusive_percentage",....
    "PDL1_CD8_CD68_panCK_Exclusive_percentage", "PDL1_CD68_PDL1_panCK_Exclusive_percentage","PDL1_CD8_PDL1_panCK_Exclusive_percentage","PDL1_Negative_percentage"];
%
%     "PDL1_CD8_count","PDL1_CD68_count","PDL1_PDL1_count","PDL1_panCK_count","PDL1_Pro_tumor_Macrophage_count","PDL1_Immune_Evading_Carcinoma_count",...
%     "PDL1_CD8_density","PDL1_CD68_density","PDL1_PDL1_density","PDL1_panCK_density","PDL1_Pro_tumor_Macrophage_density","PDL1_Immune_Evading_Carcinoma_density",...
%     "PDL1_CD8_percentage","PDL1_CD68_percentage","PDL1_PDL1_percentage","PDL1_panCK_percentage","PDL1_Pro_tumor_Macrophage_percentage","PDL1_Immune_Evading_Carcinoma_percentage"];
%
% "PDL1_CD8","PDL1_CD68","PDL1_PDL1","PDL1_panCK","PDL1_Pro_tumor_Macrophage","PDL1_Immune_Evading_Carcinoma",...

PDL1_phenotype_table = cell2table(cell(0,length(PDL1_names)), 'VariableNames', PDL1_names);


PD1_names=["biopsy_resection_number","qptiff_name","kit_name", ...
    "PD1_nuclei_count","PD1_total_tissue_area_in_pixel","PD1_total_tissue_area_in_mm",...
    "PD1_DAPI_mean_vector_mean","PD1_DAPI_mean_vector_std","PD1_DAPI_mean_vector_std_err",...
    "PD1_DAPI_mean_vector_min","PD1_DAPI_mean_vector_max","PD1_DAPI_mean_vector_median","PD1_DAPI_mean_vector_mode"...
    "PD1_CD45RO_mean_vector_mean","PD1_CD45RO_mean_vector_std","PD1_CD45RO_mean_vector_std_err",...
    "PD1_CD45RO_mean_vector_min","PD1_CD45RO_mean_vector_max","PD1_CD45RO_mean_vector_median","PD1_CD45RO_mean_vector_mode",...
    "PD1_PD1_mean_vector_mean","PD1_PD1_mean_vector_std","PD1_PD1_mean_vector_std_err",...
    "PD1_PD1_mean_vector_min","PD1_PD1_mean_vector_max","PD1_PD1_mean_vector_median","PD1_PD1_mean_vector_mode",...
    "PD1_CD3_mean_vector_mean","PD1_CD3_mean_vector_std","PD1_CD3_mean_vector_std_err",...
    "PD1_CD3_mean_vector_min","PD1_CD3_mean_vector_max","PD1_CD3_mean_vector_median","PD1_CD3_mean_vector_mode",...
    "PD1_panCK_mean_vector_mean","PD1_panCK_mean_vector_std","PD1_panCK_mean_vector_std_err",...
    "PD1_panCK_mean_vector_min","PD1_panCK_mean_vector_max","PD1_panCK_mean_vector_median","PD1_panCK_mean_vector_mode",...
    "PD1_CD45RO_Inclusive_count", "PD1_PD1_Inclusive_count", "PD1_CD3_Inclusive_count", "PD1_panCK_Inclusive_count", "PD1_CD45RO_PD1_Inclusive_count",...
    "PD1_CD45RO_CD3_Inclusive_count", "PD1_CD45RO_panCK_Inclusive_count", "PD1_PD1_CD3_Inclusive_count", "PD1_PD1_panCK_Inclusive_count",...
    "PD1_CD3_panCK_Inclusive_count", "PD1_CD45RO_PD1_CD3_Inclusive_count", "PD1_CD45RO_PD1_panCK_Inclusive_count",...
    "PD1_PD1_CD3_panCK_Inclusive_count","PD1_CD45RO_CD3_panCK_Inclusive_count", "PD1_CD45RO_PD1_CD3_panCK_Inclusive_count", "PD1_CD45RO_Exclusive_count",....
    "PD1_PD1_Exclusive_count","PD1_CD3_Exclusive_count", "PD1_panCK_Exclusive_count", "PD1_CD45RO_PD1_Exclusive_Exhausted_Memory_Cell_count", ....
    "PD1_CD45RO_CD3_Exclusive_Memory_T_Cell_count", "PD1_CD45RO_panCK_Exclusive_count",...
    "PD1_PD1_CD3_Exclusive_Exhausted_T_Cell_count", "PD1_PD1_panCK_Exclusive_count", ....
    "PD1_CD3_panCK_Exclusive_count", "PD1_CD45RO_PD1_CD3_Exclusive_Exhausted_Memory_T_Cell_count", "PD1_CD45RO_PD1_panCK_Exclusive_count",...
    "PD1_PD1_CD3_panCK_Exclusive_count", "PD1_CD45RO_CD3_panCK_Exclusive_count","PD1_Negative_count",...
    "PD1_CD45RO_Inclusive_density", "PD1_PD1_Inclusive_density", "PD1_CD3_Inclusive_density", "PD1_panCK_Inclusive_density", "PD1_CD45RO_PD1_Inclusive_density",...
    "PD1_CD45RO_CD3_Inclusive_density", "PD1_CD45RO_panCK_Inclusive_density", "PD1_PD1_CD3_Inclusive_density", "PD1_PD1_panCK_Inclusive_density",...
    "PD1_CD3_panCK_Inclusive_density", "PD1_CD45RO_PD1_CD3_Inclusive_density", "PD1_CD45RO_PD1_panCK_Inclusive_density",...
    "PD1_PD1_CD3_panCK_Inclusive_density","PD1_CD45RO_CD3_panCK_Inclusive_density", "PD1_CD45RO_PD1_CD3_panCK_Inclusive_density", "PD1_CD45RO_Exclusive_density",....
    "PD1_PD1_Exclusive_density","PD1_CD3_Exclusive_density", "PD1_panCK_Exclusive_density", "PD1_CD45RO_PD1_Exclusive_Exhausted_Memory_Cell_density", ....
    "PD1_CD45RO_CD3_Exclusive_Memory_T_Cell_density", "PD1_CD45RO_panCK_Exclusive_density",...
    "PD1_PD1_CD3_Exclusive_Exhausted_T_Cell_density", "PD1_PD1_panCK_Exclusive_density", ....
    "PD1_CD3_panCK_Exclusive_density", "PD1_CD45RO_PD1_CD3_Exclusive_Exhausted_Memory_T_Cell_density", "PD1_CD45RO_PD1_panCK_Exclusive_density",...
    "PD1_PD1_CD3_panCK_Exclusive_density", "PD1_CD45RO_CD3_panCK_Exclusive_density","PD1_Negative_density",...
    "PD1_CD45RO_Inclusive_percentage", "PD1_PD1_Inclusive_percentage", "PD1_CD3_Inclusive_percentage", "PD1_panCK_Inclusive_percentage", "PD1_CD45RO_PD1_Inclusive_percentage",...
    "PD1_CD45RO_CD3_Inclusive_percentage", "PD1_CD45RO_panCK_Inclusive_percentage", "PD1_PD1_CD3_Inclusive_percentage", "PD1_PD1_panCK_Inclusive_percentage",...
    "PD1_CD3_panCK_Inclusive_percentage", "PD1_CD45RO_PD1_CD3_Inclusive_percentage", "PD1_CD45RO_PD1_panCK_Inclusive_percentage",...
    "PD1_PD1_CD3_panCK_Inclusive_percentage","PD1_CD45RO_CD3_panCK_Inclusive_percentage", "PD1_CD45RO_PD1_CD3_panCK_Inclusive_percentage", "PD1_CD45RO_Exclusive_percentage",....
    "PD1_PD1_Exclusive_percentage","PD1_CD3_Exclusive_percentage", "PD1_panCK_Exclusive_percentage", "PD1_CD45RO_PD1_Exclusive_Exhausted_Memory_Cell_percentage", ....
    "PD1_CD45RO_CD3_Exclusive_Memory_T_Cell_percentage", "PD1_CD45RO_panCK_Exclusive_percentage",...
    "PD1_PD1_CD3_Exclusive_Exhausted_T_Cell_percentage", "PD1_PD1_panCK_Exclusive_percentage", ....
    "PD1_CD3_panCK_Exclusive_percentage", "PD1_CD45RO_PD1_CD3_Exclusive_Exhausted_Memory_T_Cell_percentage", "PD1_CD45RO_PD1_panCK_Exclusive_percentage",...
    "PD1_PD1_CD3_panCK_Exclusive_percentage", "PD1_CD45RO_CD3_panCK_Exclusive_percentage","PD1_Negative_percentage"];

%     "PD1_CD45RO_count","PD1_PD1_count","PD1_CD3_count","PD1_panCK_count","PD1_Memory_T_Cell_count","PD1_Exhausted_Memory_Cell_count","PD1_Exhausted_T_Cell_count","PD1_Exhausted_Memory_T_Cell_count",...
%     "PD1_CD45RO_density","PD1_PD1_density","PD1_CD3_density","PD1_panCK_density","PD1_Memory_T_Cell_density","PD1_Exhausted_Memory_Cell_density","PD1_Exhausted_T_Cell_density","PD1_Exhausted_Memory_T_Cell_density",...
%     "PD1_CD45RO_percentage","PD1_PD1_percentage","PD1_CD3_percentage","PD1_panCK_percentage","PD1_Memory_T_Cell_percentage","PD1_Exhausted_Memory_Cell_percentage","PD1_Exhausted_T_Cell_percentage","PD1_Exhausted_Memory_T_Cell_percentage"];

% "PD1_CD45RO","PD1_PD1","PD1_CD3","PD1_panCK","PD1_Memory_T_Cell","PD1_Exhausted_Memory_Cell","PD1_Exhausted_T_Cell","PD1_Exhausted_Memory_T_Cell",...
PD1_phenotype_table = cell2table(cell(0,length(PD1_names)), 'VariableNames', PD1_names);

Tact_names=["biopsy_resection_number","qptiff_name","kit_name", ...
    "Tact_nuclei_count","Tact_total_tissue_area_in_pixel","Tact_total_tissue_area_in_mm",...
    "Tact_DAPI_mean_vector_mean","Tact_DAPI_mean_vector_std","Tact_DAPI_mean_vector_std_err",...
    "Tact_DAPI_mean_vector_min","Tact_DAPI_mean_vector_max","Tact_DAPI_mean_vector_median","Tact_DAPI_mean_vector_mode",...
    "Tact_Ki67_mean_vector_mean","Tact_Ki67_mean_vector_std","Tact_Ki67_mean_vector_std_err",...
    "Tact_Ki67_mean_vector_min","Tact_Ki67_mean_vector_max","Tact_Ki67_mean_vector_median","Tact_Ki67_mean_vector_mode",...
    "Tact_Granzyme_B_mean_vector_mean","Tact_Granzyme_B_mean_vector_std","Tact_Granzyme_B_mean_vector_std_err",...
    "Tact_Granzyme_B_mean_vector_min","Tact_Granzyme_B_mean_vector_max","Tact_Granzyme_B_mean_vector_median","Tact_Granzyme_B_mean_vector_mode" ,...
    "Tact_CD3_mean_vector_mean","Tact_CD3_mean_vector_std","Tact_CD3_mean_vector_std_err",...
    "Tact_CD3_mean_vector_min","Tact_CD3_mean_vector_max","Tact_CD3_mean_vector_median","Tact_CD3_mean_vector_mode",...
    "Tact_panCK_mean_vector_mean","Tact_panCK_mean_vector_std","Tact_panCK_mean_vector_std_err",...
    "Tact_panCK_mean_vector_min","Tact_panCK_mean_vector_max","Tact_panCK_mean_vector_median","Tact_panCK_mean_vector_mode",...
    "Tact_Ki67_Inclusive_count", "Tact_GranzymeB_Inclusive_count", "Tact_CD3_Inclusive_count", "Tact_panCK_Inclusive_count",...
    "Tact_Ki67_GranzymeB_Inclusive_count", "Tact_Ki67_CD3_Inclusive_count", "Tact_Ki67_panCK_Inclusive_count", "Tact_GranzymeB_CD3_Inclusive_count",...
    "Tact_GranzymeB_panCK_Inclusive_count", "Tact_CD3_panCK_Inclusive_count", "Tact_Ki67_GranzymeB_CD3_Inclusive_count", "Tact_Ki67_GranzymeB_panCK_Inclusive_count",...
    "Tact_GranzymeB_CD3_panCK_Inclusive_count", "Tact_Ki67_CD3_panCK_Inclusive_count",...
    "Tact_Ki67_GranzymeB_CD3_panCK_Inclusive_count", "Tact_Ki67_Exclusive_count", "Tact_GranzymeB_Exclusive_count", "Tact_CD3_Exclusive_count", "Tact_panCK_Exclusive_count",...
    "Tact_Ki67GranzymeB_Excl_ActivatedCytotoxicLymphocyte_count", "Tact_Ki67_CD3_Exclusive_ActivatedTCell_count",...
    "Tact_Ki67_panCK_Exclusive_Proliferative_Tumor_Index_count",...
    "Tact_GranzymeB_CD3_Exclusive_CytotoxicTCell_count", "Tact_GranzymeB_panCK_Exclusive_count",...
    "Tact_CD3_panCK_Exclusive_count", "Tact_Ki67GranzymeB_CD3_Excl_ActivatedCytotoxicTCell_count",...
    "Tact_Ki67_GranzymeB_panCK_Exclusive_count", "Tact_GranzymeB_CD3_panCK_Exclusive_count",...
    "Tact_Ki67_CD3_panCK_Exclusive_count", "Tact_Negative_count",...
    "Tact_Ki67_Inclusive_density", "Tact_GranzymeB_Inclusive_density", "Tact_CD3_Inclusive_density", "Tact_panCK_Inclusive_density",...
    "Tact_Ki67_GranzymeB_Inclusive_density", "Tact_Ki67_CD3_Inclusive_density", "Tact_Ki67_panCK_Inclusive_density", "Tact_GranzymeB_CD3_Inclusive_density",...
    "Tact_GranzymeB_panCK_Inclusive_density", "Tact_CD3_panCK_Inclusive_density", "Tact_Ki67_GranzymeB_CD3_Inclusive_density", "Tact_Ki67_GranzymeB_panCK_Inclusive_density",...
    "Tact_GranzymeB_CD3_panCK_Inclusive_density", "Tact_Ki67_CD3_panCK_Inclusive_density",...
    "Tact_Ki67_GranzymeB_CD3_panCK_Inclusive_density", "Tact_Ki67_Exclusive_density", "Tact_GranzymeB_Exclusive_density", "Tact_CD3_Exclusive_density", "Tact_panCK_Exclusive_density",...
    "Tact_Ki67GranzymeB_Excl_ActivatedCytotoxicLymphocyte_density", "Tact_Ki67_CD3_Exclusive_ActivatedTCell_density",...
    "Tact_Ki67_panCK_Exclusive_Proliferative_Tumor_Index_density",...
    "Tact_GranzymeB_CD3_Exclusive_CytotoxicTCell_density", "Tact_GranzymeB_panCK_Exclusive_density",...
    "Tact_CD3_panCK_Exclusive_density", "Tact_Ki67GranzymeB_CD3_Excl_ActivatedCytotoxicTCell_density",...
    "Tact_Ki67_GranzymeB_panCK_Exclusive_density", "Tact_GranzymeB_CD3_panCK_Exclusive_density",...
    "Tact_Ki67_CD3_panCK_Exclusive_density", "Tact_Negative_density",...
    "Tact_Ki67_Inclusive_percentage", "Tact_GranzymeB_Inclusive_percentage", "Tact_CD3_Inclusive_percentage", "Tact_panCK_Inclusive_percentage",...
    "Tact_Ki67_GranzymeB_Inclusive_percentage", "Tact_Ki67_CD3_Inclusive_percentage", "Tact_Ki67_panCK_Inclusive_percentage", "Tact_GranzymeB_CD3_Inclusive_percentage",...
    "Tact_GranzymeB_panCK_Inclusive_percentage", "Tact_CD3_panCK_Inclusive_percentage", "Tact_Ki67_GranzymeB_CD3_Inclusive_percentage", "Tact_Ki67_GranzymeB_panCK_Inclusive_percentage",...
    "Tact_GranzymeB_CD3_panCK_Inclusive_percentage", "Tact_Ki67_CD3_panCK_Inclusive_percentage",...
    "Tact_Ki67_GranzymeB_CD3_panCK_Inclusive_percentage", "Tact_Ki67_Exclusive_percentage", "Tact_GranzymeB_Exclusive_percentage", "Tact_CD3_Exclusive_percentage", "Tact_panCK_Exclusive_percentage",...
    "Tact_Ki67GranzymeB_Excl_ActivatedCytotoxicLymphocyte_percentage", "Tact_Ki67_CD3_Exclusive_ActivatedTCell_percentage",...
    "Tact_Ki67_panCK_Exclusive_Proliferative_Tumor_Index_percentage",...
    "Tact_GranzymeB_CD3_Exclusive_CytotoxicTCell_percentage", "Tact_GranzymeB_panCK_Exclusive_percentage",...
    "Tact_CD3_panCK_Exclusive_percentage", "Tact_Ki67GranzymeB_CD3_Excl_ActivatedCytotoxicTCell_percentage",...
    "Tact_Ki67_GranzymeB_panCK_Exclusive_percentage", "Tact_GranzymeB_CD3_panCK_Exclusive_percentage",...
    "Tact_Ki67_CD3_panCK_Exclusive_percentage", "Tact_Negative_percentage"];



%     "Tact_Ki67_count", "Tact_Granzyme_B_count","Tact_CD3_count","Tact_panCK_count","Tact_Cytotoxic_T_Cell_count","Tact_Activated_T_Cell_count","Tact_Activated_Cytotoxic_Lymphocytes_count","Tact_Activated_Cytotoxic_T_Cell_count","Tact_Proliferative_Tumor_Index_count",...
%     "Tact_Ki67_density", "Tact_Granzyme_B_density","Tact_CD3_density","Tact_panCK_density","Tact_Cytotoxic_T_Cell_density","Tact_Activated_T_Cell_density","Tact_Activated_Cytotoxic_Lymphocytes_density","Tact_Activated_Cytotoxic_T_Cell_density","Tact_Proliferative_Tumor_Index_density",...
%     "Tact_Ki67_percentage", "Tact_Granzyme_B_percentage","Tact_CD3_percentage","Tact_panCK_percentage","Tact_Cytotoxic_T_Cell_percentage","Tact_Activated_T_Cell_percentage","Tact_Activated_Cytotoxic_Lymphocytes_percentage","Tact_Activated_Cytotoxic_T_Cell_percentage","Tact_Proliferative_Tumor_Index_percentage"];


% "Tact_Ki67","Tact_Granzyme_B","Tact_CD3","Tact_panCK","Tact_Cytotoxic_T_Cell","Tact_Activated_T_Cell","Tact_Activated_Cytotoxic_Lymphocytes","Tact_Activated_Cytotoxic_T_Cell","Tact_Proliferative_Tumor_Index",...
Tact_phenotype_table = cell2table(cell(0,length(Tact_names)), 'VariableNames', Tact_names);

%
%
% output_mat_file_name = [path_to_qptiff path_list(i).name '_qupath_feature.mat']; %20191011 data
% output_mat_file_name = [path_to_qptiff path_list(i).name '_qupath_feature_updated.mat']; %20191027 data
%
%
% mat_suffix='_qupath_feature.mat']; %20191011 data
% mat_suffix= '_qupath_feature_updated.mat']; %20191027 data
% mat_suffix='_qupath_feature_enhanced_20191126.mat'; %20191126 data
%
% mat_suffix='_qupath_feature_enhanced_20191220.mat'; %20191220 data
% mat_suffix='_qupath_feature_enhanced_20191231.mat'; %20191220 data

mat_suffix='_qupath_feature_enhanced_20200602.mat'; %20200602 data

root_folder ='D:\codes\Multiplex_Ultivue\';

for index=3:length(path_list)
    infolder = strcat(path_list(index).folder,filesep,path_list(index).name);
    if(isfolder(infolder))
        clear qupath_feature  qptiff_name  nuclei_information;
        
        
        fprintf('In Folder :  %s  i=%d\n', infolder,index);
        
        
        
        if(contains(infolder,'PDL1'))
            kit_name = 'pd-l1';
            %             qptiff_folder_path ='D:\codes\Multiplex_Ultivue\Prostate_S2_PDL1_Nov_2019\';
            qptiff_folder_path =[root_folder  'Prostate_S2_PDL1_Nov_2019\'];
            
            
            path_to_qptiff = strcat(qptiff_folder_path, path_list(index).name,filesep);
            output_mat_file_name = [path_to_qptiff path_list(index).name mat_suffix];
            
            if(isfile(output_mat_file_name))
                load(output_mat_file_name, 'qupath_feature_enhanced','qptiff_name','kit_name','nuclei_information');
                
                if(~isfile(qptiff_name)) % When we have run the measureements generation code at some other computer
                    %To sanity check the qptiff_name
                    imds = imageDatastore(path_to_qptiff,'FileExtensions', {'.qptiff'}) ;
                    qptiff_name =imds.Files{1};
                    clear imds;
                end
                
                
                row_PDL1{1} = path_list(index).name;
                row_PDL1{2} = qptiff_name;
                row_PDL1{3}= kit_name;
                row_PDL1{4}= nuclei_information.nuclei_count;
                row_PDL1{5}= nuclei_information.total_tissue_area_in_pixel;
                row_PDL1{6}= nuclei_information.total_tissue_area_in_mm;
                counter =7;
                for channel_index= nuclei_information.channel_index_list
                    row_PDL1{counter} = nuclei_information.mean_vector_mean{channel_index} ;
                    row_PDL1{counter+1} = nuclei_information.mean_vector_std{channel_index} ;
                    row_PDL1{counter+2} = nuclei_information.mean_vector_std_err{channel_index} ;
                    row_PDL1{counter+3} = nuclei_information.mean_vector_min{channel_index};
                    row_PDL1{counter+4} = nuclei_information.mean_vector_max{channel_index};
                    row_PDL1{counter+5} = nuclei_information.mean_vector_median{channel_index};
                    row_PDL1{counter+6} = nuclei_information.mean_vector_mode{channel_index};
                    counter =counter+7;
                    
                end
                
                counter=counter -1;
                for j= 1:length(qupath_feature_enhanced)
                    row_PDL1{j+counter}= qupath_feature_enhanced(j);
                end
                
                
                temp_table =cell2table(row_PDL1,'VariableNames',PDL1_names);
                PDL1_phenotype_table = [PDL1_phenotype_table;temp_table];
            else
                fprintf('Does not exist---- %s \n', output_mat_file_name);
            end
            
        end
        
        
        
        if(contains(infolder,'PD1'))
            kit_name = 'pd1';
            %             qptiff_folder_path ='D:\codes\Multiplex_Ultivue\Prostate_S3_PD1_Nov_2019\';
            qptiff_folder_path =[root_folder  'Prostate_S3_PD1_Nov_2019\'];
            
            
            path_to_qptiff = strcat(qptiff_folder_path, path_list(index).name,filesep);
            
            output_mat_file_name = [path_to_qptiff path_list(index).name mat_suffix];
            
            if(isfile(output_mat_file_name))
                
                load(output_mat_file_name, 'qupath_feature_enhanced','qptiff_name','kit_name','nuclei_information');
                
                
                if(~isfile(qptiff_name)) % When we have run the measureements generation code at some other computer
                    %To sanity check the qptiff_name
                    imds = imageDatastore(path_to_qptiff,'FileExtensions', {'.qptiff'}) ;
                    qptiff_name =imds.Files{1};
                    clear imds;
                end
                
                row_PD1{1} = path_list(index).name;
                row_PD1{2} = qptiff_name;
                %                 row_PD1{3}= kit_name;
                row_PD1{3}= nuclei_information.kit_name;
                row_PD1{4}= nuclei_information.nuclei_count;
                row_PD1{5}= nuclei_information.total_tissue_area_in_pixel;
                row_PD1{6}= nuclei_information.total_tissue_area_in_mm;
                counter =7;
                
                for channel_index= nuclei_information.channel_index_list
                    row_PD1{counter} = nuclei_information.mean_vector_mean{channel_index} ;
                    row_PD1{counter+1} = nuclei_information.mean_vector_std{channel_index} ;
                    row_PD1{counter+2} = nuclei_information.mean_vector_std_err{channel_index} ;
                    row_PD1{counter+3} = nuclei_information.mean_vector_min{channel_index};
                    row_PD1{counter+4} = nuclei_information.mean_vector_max{channel_index};
                    row_PD1{counter+5} = nuclei_information.mean_vector_median{channel_index};
                    row_PD1{counter+6} = nuclei_information.mean_vector_mode{channel_index};
                    counter =counter+7;
                end
                
                counter=counter -1;
                for j= 1:length(qupath_feature_enhanced)
                    row_PD1{j+counter}= qupath_feature_enhanced(j);
                end
                
                
                temp_table =cell2table(row_PD1,'VariableNames',PD1_names);
                PD1_phenotype_table = [PD1_phenotype_table;temp_table];
            else
                fprintf('Does not exist---- %s \n', output_mat_file_name);
            end
            
            
        end
        
        
        if(contains(infolder,'Tact'))
            kit_name = 'tact';
            %             qptiff_folder_path ='D:\codes\Multiplex_Ultivue\Prostate_S4_Tact_Nov_2019\';
            qptiff_folder_path =[root_folder  'Prostate_S4_Tact_Nov_2019\'];
            
            
            
            path_to_qptiff = strcat(qptiff_folder_path, path_list(index).name,filesep);
            output_mat_file_name = [path_to_qptiff path_list(index).name mat_suffix];
            if(isfile(output_mat_file_name))
                load(output_mat_file_name, 'qupath_feature_enhanced','qptiff_name','kit_name','nuclei_information');
                
                if(~isfile(qptiff_name)) % When we have run the measureements generation code at some other computer
                    %To sanity check the qptiff_name
                    imds = imageDatastore(path_to_qptiff,'FileExtensions', {'.qptiff'}) ;
                    qptiff_name =imds.Files{1};
                    clear imds;
                end
                
                row_Tact{1} = path_list(index).name;
                row_Tact{2} = qptiff_name;
                row_Tact{3}= nuclei_information.kit_name;
                row_Tact{4}= nuclei_information.nuclei_count;
                row_Tact{5}= nuclei_information.total_tissue_area_in_pixel;
                row_Tact{6}= nuclei_information.total_tissue_area_in_mm;
                counter =7;
                
                for channel_index= nuclei_information.channel_index_list
                    row_Tact{counter} = nuclei_information.mean_vector_mean{channel_index} ;
                    row_Tact{counter+1} = nuclei_information.mean_vector_std{channel_index} ;
                    row_Tact{counter+2} = nuclei_information.mean_vector_std_err{channel_index} ;
                    row_Tact{counter+3} = nuclei_information.mean_vector_min{channel_index};
                    row_Tact{counter+4} = nuclei_information.mean_vector_max{channel_index};
                    row_Tact{counter+5} = nuclei_information.mean_vector_median{channel_index};
                    row_Tact{counter+6} = nuclei_information.mean_vector_mode{channel_index};
                    counter =counter+7;
                end
                counter=counter -1;
                for j= 1:length(qupath_feature_enhanced)
                    row_Tact{j+counter}= qupath_feature_enhanced(j);
                end
                
                
                
                temp_table =cell2table(row_Tact,'VariableNames',Tact_names);
                Tact_phenotype_table = [Tact_phenotype_table;temp_table];
            else
                fprintf('Does not exist---- %s \n', output_mat_file_name);
            end
            
        end
        %         tEnd_iter_full = toc(tStart_iter);
        %         fprintf('Time taken for one image is %d hours %d minutes and %2.2f seconds for slides in %s \n', floor(tEnd_iter_full/3600),floor(rem(tEnd_iter_full,3600)/60), rem(tEnd_iter_full,60),qptiff_name);
        %
    end
end



PDL1_phenotype_table=sortrows(PDL1_phenotype_table,'biopsy_resection_number','ascend');
% output_csv_file_name ='D:\codes\Multiplex_Ultivue\Prostate_PDL1_July_2019\PDL1_phenotype_table.csv'; %20191011 data
% output_csv_file_name ='D:\codes\Multiplex_Ultivue\Prostate_PDL1_July_2019\PDL1_phenotype_table_updated.csv'; %20191027 data
% output_csv_file_name ='D:\codes\Multiplex_Ultivue\Prostate_PDL1_July_2019\PDL1_phenotype_table_updated_20191118.csv'; %20191118 data
% output_csv_file_name ='D:\codes\Multiplex_Ultivue\Prostate_PDL1_July_2019\PDL1_phenotype_table_updated_20191126.csv'; %20191126 data
% output_csv_file_name ='D:\codes\Multiplex_Ultivue\Prostate_S2_PDL1_Nov_2019\PDL1_phenotype_table_enhanced_20191220.csv'; %20191220 data
% output_csv_file_name ='D:\codes\Multiplex_Ultivue\Prostate_S2_PDL1_Nov_2019\PDL1_phenotype_table_enhanced_20191231.csv'; %20191231 data
output_csv_file_name ='D:\codes\Multiplex_Ultivue\Prostate_S2_PDL1_Nov_2019\PDL1_phenotype_table_enhanced_20200602.csv'; %20200602 data
writetable(PDL1_phenotype_table, output_csv_file_name);

% output_mat_file_name = 'D:\codes\Multiplex_Ultivue\Prostate_PDL1_July_2019\PDL1_phenotype_table.mat'; %20191011 data
% output_mat_file_name = 'D:\codes\Multiplex_Ultivue\Prostate_PDL1_July_2019\PDL1_phenotype_table_updated.mat'; %20191027 data
% output_mat_file_name = 'D:\codes\Multiplex_Ultivue\Prostate_PDL1_July_2019\PDL1_phenotype_table_updated_20191118.mat'; %20191118 data
% output_mat_file_name = 'D:\codes\Multiplex_Ultivue\Prostate_PDL1_July_2019\PDL1_phenotype_table_updated_20191126.mat'; %20191126 data
% output_mat_file_name = 'D:\codes\Multiplex_Ultivue\Prostate_S2_PDL1_Nov_2019\PDL1_phenotype_table_enhanced_20191220.mat'; %20191220 data
% output_mat_file_name = 'D:\codes\Multiplex_Ultivue\Prostate_S2_PDL1_Nov_2019\PDL1_phenotype_table_enhanced_20191231.mat'; %20191231 data
output_mat_file_name = 'D:\codes\Multiplex_Ultivue\Prostate_S2_PDL1_Nov_2019\PDL1_phenotype_table_enhanced_20200602.mat'; %20200602 data
save(output_mat_file_name, 'PDL1_phenotype_table','qptiff_folder_path','-v7.3');


PD1_phenotype_table=sortrows(PD1_phenotype_table,'biopsy_resection_number','ascend');
% output_csv_file_name ='D:\codes\Multiplex_Ultivue\Prostate_PD1_July_2019\PD1_phenotype_table.csv'; %20191011 data
% output_csv_file_name ='D:\codes\Multiplex_Ultivue\Prostate_PD1_July_2019\PD1_phenotype_table_updated.csv'; %20191027 data
% output_csv_file_name ='D:\codes\Multiplex_Ultivue\Prostate_PD1_July_2019\PD1_phenotype_table_updated_20191118.csv'; %20191118 data
% output_csv_file_name ='D:\codes\Multiplex_Ultivue\Prostate_PD1_July_2019\PD1_phenotype_table_updated_20191126.csv'; %20191126 data
% output_csv_file_name ='D:\codes\Multiplex_Ultivue\Prostate_S3_PD1_Nov_2019\PD1_phenotype_table_enhanced_20191220.csv'; %20191220 data
% output_csv_file_name ='D:\codes\Multiplex_Ultivue\Prostate_S3_PD1_Nov_2019\PD1_phenotype_table_enhanced_20191231.csv'; %20191231 data
output_csv_file_name ='D:\codes\Multiplex_Ultivue\Prostate_S3_PD1_Nov_2019\PD1_phenotype_table_enhanced_20200602.csv'; %20191231 data
writetable(PD1_phenotype_table, output_csv_file_name);

% output_mat_file_name = 'D:\codes\Multiplex_Ultivue\Prostate_PD1_July_2019\PD1_phenotype_table.mat'; %20191011 data
% output_mat_file_name = 'D:\codes\Multiplex_Ultivue\Prostate_PD1_July_2019\PD1_phenotype_table_updated.mat'; %20191027 data
% output_mat_file_name = 'D:\codes\Multiplex_Ultivue\Prostate_PD1_July_2019\PD1_phenotype_table_updated_20191118.mat'; %20191118 data
% output_mat_file_name = 'D:\codes\Multiplex_Ultivue\Prostate_PD1_July_2019\PD1_phenotype_table_updated_20191126.mat'; %20191126 data
% output_mat_file_name = 'D:\codes\Multiplex_Ultivue\Prostate_S3_PD1_Nov_2019\PD1_phenotype_table_enhanced_20191220.mat'; %20191220 data
% output_mat_file_name = 'D:\codes\Multiplex_Ultivue\Prostate_S3_PD1_Nov_2019\PD1_phenotype_table_enhanced_20191231.mat'; %20191231 data
output_mat_file_name = 'D:\codes\Multiplex_Ultivue\Prostate_S3_PD1_Nov_2019\PD1_phenotype_table_enhanced_20200602.mat'; %20200602 data
save(output_mat_file_name, 'PD1_phenotype_table','qptiff_folder_path','-v7.3');

Tact_phenotype_table=sortrows(Tact_phenotype_table,'biopsy_resection_number','ascend');
% output_csv_file_name ='D:\codes\Multiplex_Ultivue\Prostate_Tact_July_2019\Tact_phenotype_table.csv'; %20191011 data
% output_csv_file_name ='D:\codes\Multiplex_Ultivue\Prostate_Tact_July_2019\Tact_phenotype_table_updated.csv'; %20191027 data
% output_csv_file_name ='D:\codes\Multiplex_Ultivue\Prostate_Tact_July_2019\Tact_phenotype_table_updated_20191118.csv'; %20191118 data
% output_csv_file_name ='D:\codes\Multiplex_Ultivue\Prostate_Tact_July_2019\Tact_phenotype_table_updated_20191126.csv'; %20191126 data
% output_csv_file_name ='D:\codes\Multiplex_Ultivue\Prostate_S4_Tact_Nov_2019\Tact_phenotype_table_enhanced_20191220.csv'; %20191220 data
% output_csv_file_name ='D:\codes\Multiplex_Ultivue\Prostate_S4_Tact_Nov_2019\Tact_phenotype_table_enhanced_20191231.csv'; %20191231 data
output_csv_file_name ='D:\codes\Multiplex_Ultivue\Prostate_S4_Tact_Nov_2019\Tact_phenotype_table_enhanced_20200602.csv'; %20200602 data
writetable(Tact_phenotype_table, output_csv_file_name);

% output_mat_file_name = 'D:\codes\Multiplex_Ultivue\Prostate_Tact_July_2019\Tact_phenotype_table.mat'; %20191011 data
% output_mat_file_name = 'D:\codes\Multiplex_Ultivue\Prostate_Tact_July_2019\Tact_phenotype_table_updated.mat'; %20191027 data
% output_mat_file_name = 'D:\codes\Multiplex_Ultivue\Prostate_Tact_July_2019\Tact_phenotype_table_updated_20191118.mat'; %20191118 data
% output_mat_file_name = 'D:\codes\Multiplex_Ultivue\Prostate_Tact_July_2019\Tact_phenotype_table_updated_201911.mat'; %20191126 data
% output_mat_file_name = 'D:\codes\Multiplex_Ultivue\Prostate_S4_Tact_Nov_2019\Tact_phenotype_table_enhanced_20191220.mat'; %20191220 data
% output_mat_file_name = 'D:\codes\Multiplex_Ultivue\Prostate_S4_Tact_Nov_2019\Tact_phenotype_table_enhanced_20191231.mat'; %20191231 data
output_mat_file_name = 'D:\codes\Multiplex_Ultivue\Prostate_S4_Tact_Nov_2019\Tact_phenotype_table_enhanced_20200602.mat'; %20200602 data
save(output_mat_file_name, 'Tact_phenotype_table','qptiff_folder_path','-v7.3');

tEnd = toc(tStart);

fprintf('Qupath feature consolidation done for all images %d hours %d minutes and %2.2f seconds for slides.\n', floor(tEnd/3600),floor(rem(tEnd,3600)/60), rem(tEnd,60));
