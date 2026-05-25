% Script to analyse the mean cell intensity distribution in the patient
% cohort for annotated regions.
%Steps:
% Load CSV
% Parse vectors
% Defines intensity metric using parsed vectors and output filenames
% Uses analyse_correlation()
% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020 
%  clear all;close all;clc;

filename_slide ='D:\codes\Multiplex_Ultivue\_docs\Slide_ID_with_date.csv'; %Permanent link batch 1 and 2
% filename_slide ='D:\codes\Multiplex_Ultivue\_docs\Slide_ID_with_date_batch_1_3.csv'; %Permanent link batch 1 to 3
% filename_slide ='D:\codes\Multiplex_Ultivue\_docs\Slide_ID_with_date_batch_3.csv'; %Permanent link batch 3

% input_path_list = ["D:\codes\Multiplex_Ultivue\grading_wise_analysis\20200519\"]; %Initial Phenotype definition 20191231
% input_path_list = ["D:\codes\Multiplex_Ultivue\grading_wise_analysis\20200708\"]; %Updated Phenotype definition 20200602
input_path_list = ["D:\codes\Multiplex_Ultivue\grading_wise_analysis\20200803\"]; %Updated Phenotype definition 20200602 with updated significance


annotation_list =["Gleason grade 3","Gleason grade 4 (poorly formed glands)","Gleason grade 4 (cribriform glands)", ...
    "Gleason grade 5 (Solid sheets)", "Gleason grade 5 (comedonecrosis)","Gleason grade 5 (Cords cell)",...
    "Normal", "Adenosis","Nerves", "Vascular structures","Inflammatory cells (acute)","Inflammatory cells (chronic)",...
    "Inflammatory cells (mixed)",  "Extraprostatic adipose tissue","High grade prostatic intraepithelial neoplasia (HG-PIN)",...
    "Desmoplastic stroma", "Perineural invasion","Lymphovascular invasion",  "Extraprostatic extension"];

for annotation_index = 1:length(annotation_list)
    annotation_name = char(strrep(annotation_list(annotation_index),' ','_'));
    
    
    
    for path_index = 1:length(input_path_list)
        tStart_iter = tic;
        input_folder = input_path_list(path_index);
        
        fprintf('Qupath feature %s\nAnnotation %s\n\n',input_folder,annotation_name);
        
        path_annotation= strcat(input_folder,filesep,annotation_name,filesep);
        
        
%         filename_PD1 = strcat(input_folder,'PD1_',annotation_name,'_phenotype_table_enhanced_20191231.csv');
%         filename_PDL1 = strcat(input_folder,'PDL1_',annotation_name,'_phenotype_table_enhanced_20191231.csv');
%         filename_Tact = strcat(input_folder,'Tact_',annotation_name,'_phenotype_table_enhanced_20191231.csv');


        filename_PD1 = strcat(input_folder,'PD1_',annotation_name,'_phenotype_table_enhanced_20200602.csv');
        filename_PDL1 = strcat(input_folder,'PDL1_',annotation_name,'_phenotype_table_enhanced_20200602.csv');
        filename_Tact = strcat(input_folder,'Tact_',annotation_name,'_phenotype_table_enhanced_20200602.csv');
        

        phenotype_table_PD1 = readtable(filename_PD1,'PreserveVariableNames',true);
        phenotype_table_PDL1 = readtable(filename_PDL1,'PreserveVariableNames',true);
        phenotype_table_Tact = readtable(filename_Tact,'PreserveVariableNames',true);
        
        phenotype_table_slide = readtable(filename_slide,'PreserveVariableNames',true);
        
        if(height(phenotype_table_PD1)==0||height(phenotype_table_PDL1)==0||height(phenotype_table_Tact)==0)
            fprintf('Skipping this annotation because of no data\n');
        else
            if(~isfolder(path_annotation))
                mkdir(path_annotation);
            end
            
            phenotype_table_PD1.Slide_ID= extractBefore(phenotype_table_PD1.biopsy_resection_number,'_S');
            phenotype_table_PDL1.Slide_ID= extractBefore(phenotype_table_PDL1.biopsy_resection_number,'_S');
            phenotype_table_Tact.Slide_ID= extractBefore(phenotype_table_Tact.biopsy_resection_number,'_S');
            
            
            
            phenotype_table_PDL1=movevars(phenotype_table_PDL1,'Slide_ID','After','biopsy_resection_number');
            phenotype_table_PD1=movevars(phenotype_table_PD1,'Slide_ID','After','biopsy_resection_number');
            phenotype_table_Tact=movevars(phenotype_table_Tact,'Slide_ID','After','biopsy_resection_number');
            
            
            phenotype_table_all = outerjoin(phenotype_table_PDL1,phenotype_table_PD1, 'Keys',{'Slide_ID'},'MergeKeys',true);
            phenotype_table_all = outerjoin(phenotype_table_all,phenotype_table_Tact, 'Keys',{'Slide_ID'},'MergeKeys',true);
            phenotype_table_all = outerjoin(phenotype_table_all,phenotype_table_slide, 'Keys',{'Slide_ID'},'MergeKeys',true);
            
            phenotype_table_all=movevars(phenotype_table_all,'Grading','After','Slide_ID');
            
%             phenotype_table_all = phenotype_table_all(:,[1:194]'); %Remove extra columns
           
%             phenotype_table_all  = rmmissing(phenotype_table_all);
            
            phenotype_table_all =sortrows(phenotype_table_all,'Grading','ascend');
            
            filename_all = strcat(path_annotation,'All_kits_phenotype_table_with_mean_intensity_metrics.csv');
            writetable(phenotype_table_all, filename_all);
            
            %Correlation analysis
            fprintf('Correlation analysis...\n');
            filename_scatter_plot  = strcat(path_annotation,'correlation_plots/');
            mkdir(filename_scatter_plot);
            
            % phenotype_table_all= rmmissing(phenotype_table_all);
            
            
            not_fit_with_multiplier =false; % y = x+b;
            % fit_with_multiplier =true; % y = ax+b;
            
            fprintf('Correlation across kit for Mean of Mean Cell Intensities in DAPI channel ..\n');
            
            filename  = strcat(filename_scatter_plot,'DAPI_mean_vector_mean_PDL1_PD1');
            analyse_correlation(phenotype_table_all.PDL1_DAPI_mean_vector_mean,phenotype_table_all.PD1_DAPI_mean_vector_mean, 'PDL1 Mean of Mean Cell Intensities (DAPI)',  'PD1 Mean of Mean Cell Intensities (DAPI)', filename, not_fit_with_multiplier);
            
            
            filename  = strcat(filename_scatter_plot,'DAPI_mean_vector_min_PDL1_PD1');
            analyse_correlation(phenotype_table_all.PDL1_DAPI_mean_vector_min,phenotype_table_all.PD1_DAPI_mean_vector_min, 'PDL1 Min of Mean Cell Intensities (DAPI)',  'PD1 Min of Mean Cell Intensities (DAPI)', filename, not_fit_with_multiplier);
            
            
            filename  = strcat(filename_scatter_plot,'DAPI_mean_vector_max_PDL1_PD1');
            analyse_correlation(phenotype_table_all.PDL1_DAPI_mean_vector_max,phenotype_table_all.PD1_DAPI_mean_vector_max, 'PDL1 Max of Mean Cell Intensities (DAPI)',  'PD1 Max of Mean Cell Intensities (DAPI)', filename, not_fit_with_multiplier);
            
            filename  = strcat(filename_scatter_plot,'DAPI_mean_vector_median_PDL1_PD1');
            analyse_correlation(phenotype_table_all.PDL1_DAPI_mean_vector_median,phenotype_table_all.PD1_DAPI_mean_vector_median, 'PDL1 Median of Mean Cell Intensities (DAPI)',  'PD1 Median of Mean Cell Intensities (DAPI)', filename, not_fit_with_multiplier);
            
            filename  = strcat(filename_scatter_plot,'DAPI_mean_vector_mode_PDL1_PD1');
            analyse_correlation(phenotype_table_all.PDL1_DAPI_mean_vector_mode,phenotype_table_all.PD1_DAPI_mean_vector_mode, 'PDL1 Mode of Mean Cell Intensities (DAPI)',  'PD1 Mode of Mean Cell Intensities (DAPI)', filename, not_fit_with_multiplier);
            
            
            
            
            filename  = strcat(filename_scatter_plot,'DAPI_mean_vector_mean_PDL1_Tact');
            analyse_correlation(phenotype_table_all.PDL1_DAPI_mean_vector_mean,phenotype_table_all.Tact_DAPI_mean_vector_mean, 'PDL1 Mean of Mean Cell Intensities (DAPI)',  'Tact Mean of Mean Cell Intensities (DAPI)', filename, not_fit_with_multiplier);
            
            filename  = strcat(filename_scatter_plot,'DAPI_mean_vector_min_PDL1_Tact');
            analyse_correlation(phenotype_table_all.PDL1_DAPI_mean_vector_min,phenotype_table_all.Tact_DAPI_mean_vector_min, 'PDL1 Min of Mean Cell Intensities (DAPI)',  'Tact Min of Mean Cell Intensities (DAPI)', filename, not_fit_with_multiplier);
            
            filename  = strcat(filename_scatter_plot,'DAPI_mean_vector_max_PDL1_Tact');
            analyse_correlation(phenotype_table_all.PDL1_DAPI_mean_vector_max,phenotype_table_all.Tact_DAPI_mean_vector_max, 'PDL1 Max of Mean Cell Intensities (DAPI)',  'Tact Max of Mean Cell Intensities (DAPI)', filename, not_fit_with_multiplier);
            
            filename  = strcat(filename_scatter_plot,'DAPI_mean_vector_median_PDL1_Tact');
            analyse_correlation(phenotype_table_all.PDL1_DAPI_mean_vector_median,phenotype_table_all.Tact_DAPI_mean_vector_median, 'PDL1 Median of Mean Cell Intensities (DAPI)',  'Tact Median of Mean Cell Intensities (DAPI)', filename, not_fit_with_multiplier);
            
            filename  = strcat(filename_scatter_plot,'DAPI_mean_vector_mode_PDL1_Tact');
            analyse_correlation(phenotype_table_all.PDL1_DAPI_mean_vector_mode,phenotype_table_all.Tact_DAPI_mean_vector_mode, 'PDL1 Mode of Mean Cell Intensities (DAPI)',  'Tact Mode of Mean Cell Intensities (DAPI)', filename, not_fit_with_multiplier);
            
            filename  = strcat(filename_scatter_plot,'DAPI_mean_vector_mean_PD1_Tact');
            analyse_correlation(phenotype_table_all.PD1_DAPI_mean_vector_mean,phenotype_table_all.Tact_DAPI_mean_vector_mean, 'PD1 Mean of Mean Cell Intensities (DAPI)',  'Tact Mean of Mean Cell Intensities (DAPI)', filename, not_fit_with_multiplier);
            
            filename  = strcat(filename_scatter_plot,'DAPI_mean_vector_min_PD1_Tact');
            analyse_correlation(phenotype_table_all.PD1_DAPI_mean_vector_min,phenotype_table_all.Tact_DAPI_mean_vector_min, 'PD1 Min of Mean Cell Intensities (DAPI)',  'Tact Min of Mean Cell Intensities (DAPI)', filename, not_fit_with_multiplier);
            
            filename  = strcat(filename_scatter_plot,'DAPI_mean_vector_max_PD1_Tact');
            analyse_correlation(phenotype_table_all.PD1_DAPI_mean_vector_max,phenotype_table_all.Tact_DAPI_mean_vector_max, 'PD1 Max of Mean Cell Intensities (DAPI)',  'Tact Max of Mean Cell Intensities (DAPI)', filename, not_fit_with_multiplier);
            
            filename  = strcat(filename_scatter_plot,'DAPI_mean_vector_median_PD1_Tact');
            analyse_correlation(phenotype_table_all.PD1_DAPI_mean_vector_median,phenotype_table_all.Tact_DAPI_mean_vector_median, 'PD1 Median of Mean Cell Intensities (DAPI)',  'Tact Median of Mean Cell Intensities (DAPI)', filename, not_fit_with_multiplier);
            
            filename  = strcat(filename_scatter_plot,'DAPI_mean_vector_mode_PD1_Tact');
            analyse_correlation(phenotype_table_all.PD1_DAPI_mean_vector_mode,phenotype_table_all.Tact_DAPI_mean_vector_mode, 'PD1 Mode of Mean Cell Intensities (DAPI)',  'Tact Mode of Mean Cell Intensities (DAPI)', filename, not_fit_with_multiplier);
            
            
            fprintf('Correlation across kit for Mean of Mean Cell Intensities in panCK channel ..\n');
            
            filename  = strcat(filename_scatter_plot,'panCK_mean_vector_mean_PDL1_PD1');
            analyse_correlation(phenotype_table_all.PDL1_panCK_mean_vector_mean,phenotype_table_all.PD1_panCK_mean_vector_mean, 'PDL1 Mean of Mean Cell Intensities (panCK)',  'PD1 Mean of Mean Cell Intensities (panCK)', filename, not_fit_with_multiplier);
            
            filename  = strcat(filename_scatter_plot,'panCK_mean_vector_min_PDL1_PD1');
            analyse_correlation(phenotype_table_all.PDL1_panCK_mean_vector_min,phenotype_table_all.PD1_panCK_mean_vector_min, 'PDL1 Min of Mean Cell Intensities (panCK)',  'PD1 Min of Mean Cell Intensities (panCK)', filename, not_fit_with_multiplier);
            
            filename  = strcat(filename_scatter_plot,'panCK_mean_vector_max_PDL1_PD1');
            analyse_correlation(phenotype_table_all.PDL1_panCK_mean_vector_max,phenotype_table_all.PD1_panCK_mean_vector_max, 'PDL1 Max of Mean Cell Intensities (panCK)',  'PD1 Max of Mean Cell Intensities (panCK)', filename, not_fit_with_multiplier);
            
            filename  = strcat(filename_scatter_plot,'panCK_mean_vector_median_PDL1_PD1');
            analyse_correlation(phenotype_table_all.PDL1_panCK_mean_vector_median,phenotype_table_all.PD1_panCK_mean_vector_median, 'PDL1 Median of Mean Cell Intensities (panCK)',  'PD1 Median of Mean Cell Intensities (panCK)', filename, not_fit_with_multiplier);
            
            filename  = strcat(filename_scatter_plot,'panCK_mean_vector_mode_PDL1_PD1');
            analyse_correlation(phenotype_table_all.PDL1_panCK_mean_vector_mode,phenotype_table_all.PD1_panCK_mean_vector_mode, 'PDL1 Mode of Mean Cell Intensities (panCK)',  'PD1 Mode of Mean Cell Intensities (panCK)', filename, not_fit_with_multiplier);
            
            filename  = strcat(filename_scatter_plot,'panCK_mean_vector_mean_PDL1_Tact');
            analyse_correlation(phenotype_table_all.PDL1_panCK_mean_vector_mean,phenotype_table_all.Tact_panCK_mean_vector_mean, 'PDL1 Mean of Mean Cell Intensities (panCK)',  'Tact Mean of Mean Cell Intensities (panCK)', filename, not_fit_with_multiplier);
            
            filename  = strcat(filename_scatter_plot,'panCK_mean_vector_min_PDL1_Tact');
            analyse_correlation(phenotype_table_all.PDL1_panCK_mean_vector_min,phenotype_table_all.Tact_panCK_mean_vector_min, 'PDL1 Min of Mean Cell Intensities (panCK)',  'Tact Min of Mean Cell Intensities (panCK)', filename, not_fit_with_multiplier);
            
            filename  = strcat(filename_scatter_plot,'panCK_mean_vector_max_PDL1_Tact');
            analyse_correlation(phenotype_table_all.PDL1_panCK_mean_vector_max,phenotype_table_all.Tact_panCK_mean_vector_max, 'PDL1 Max of Mean Cell Intensities (panCK)',  'Tact Max of Mean Cell Intensities (panCK)', filename, not_fit_with_multiplier);
            
            filename  = strcat(filename_scatter_plot,'panCK_mean_vector_median_PDL1_Tact');
            analyse_correlation(phenotype_table_all.PDL1_panCK_mean_vector_median,phenotype_table_all.Tact_panCK_mean_vector_median, 'PDL1 Median of Mean Cell Intensities (panCK)',  'Tact Median of Mean Cell Intensities (panCK)', filename, not_fit_with_multiplier);
            
            filename  = strcat(filename_scatter_plot,'panCK_mean_vector_mode_PDL1_Tact');
            analyse_correlation(phenotype_table_all.PDL1_panCK_mean_vector_mode,phenotype_table_all.Tact_panCK_mean_vector_mode, 'PDL1 Mode of Mean Cell Intensities (panCK)',  'Tact Mode of Mean Cell Intensities (panCK)', filename, not_fit_with_multiplier);
            
            
            filename  = strcat(filename_scatter_plot,'panCK_mean_vector_mean_PD1_Tact');
            analyse_correlation(phenotype_table_all.PD1_panCK_mean_vector_mean,phenotype_table_all.Tact_panCK_mean_vector_mean, 'PD1 Mean of Mean Cell Intensities (panCK)',  'Tact Mean of Mean Cell Intensities (panCK)', filename, not_fit_with_multiplier);
            
            filename  = strcat(filename_scatter_plot,'panCK_mean_vector_min_PD1_Tact');
            analyse_correlation(phenotype_table_all.PD1_panCK_mean_vector_min,phenotype_table_all.Tact_panCK_mean_vector_min, 'PD1 Min of Mean Cell Intensities (panCK)',  'Tact Min of Mean Cell Intensities (panCK)', filename, not_fit_with_multiplier);
            
            filename  = strcat(filename_scatter_plot,'panCK_mean_vector_max_PD1_Tact');
            analyse_correlation(phenotype_table_all.PD1_panCK_mean_vector_max,phenotype_table_all.Tact_panCK_mean_vector_max, 'PD1 Max of Mean Cell Intensities (panCK)',  'Tact Max of Mean Cell Intensities (panCK)', filename, not_fit_with_multiplier);
            
            filename  = strcat(filename_scatter_plot,'panCK_mean_vector_median_PD1_Tact');
            analyse_correlation(phenotype_table_all.PD1_panCK_mean_vector_median,phenotype_table_all.Tact_panCK_mean_vector_median, 'PD1 Median of Mean Cell Intensities (panCK)',  'Tact Median of Mean Cell Intensities (panCK)', filename, not_fit_with_multiplier);
            
            filename  = strcat(filename_scatter_plot,'panCK_mean_vector_mode_PD1_Tact');
            analyse_correlation(phenotype_table_all.PD1_panCK_mean_vector_mode,phenotype_table_all.Tact_panCK_mean_vector_mode, 'PD1 Mode of Mean Cell Intensities (panCK)',  'Tact Mode of Mean Cell Intensities (panCK)', filename, not_fit_with_multiplier);
            
            fprintf('Correlation across kit for Mean of Mean Cell Intensities in CD3 channel ..\n');
            
            filename  = strcat(filename_scatter_plot,'CD3_mean_vector_mean_PD1_Tact');
            analyse_correlation(phenotype_table_all.PD1_CD3_mean_vector_mean,phenotype_table_all.Tact_CD3_mean_vector_mean, 'PD1 Mean of Mean Cell Intensities (CD3)',  'Tact Mean of Mean Cell Intensities (CD3)', filename, not_fit_with_multiplier);
            
            filename  = strcat(filename_scatter_plot,'CD3_mean_vector_min_PD1_Tact');
            analyse_correlation(phenotype_table_all.PD1_CD3_mean_vector_min,phenotype_table_all.Tact_CD3_mean_vector_min, 'PD1 Min of Mean Cell Intensities (CD3)',  'Tact Min of Mean Cell Intensities (CD3)', filename, not_fit_with_multiplier);
            
            filename  = strcat(filename_scatter_plot,'CD3_mean_vector_max_PD1_Tact');
            analyse_correlation(phenotype_table_all.PD1_CD3_mean_vector_max,phenotype_table_all.Tact_CD3_mean_vector_max, 'PD1 Max of Mean Cell Intensities (CD3)',  'Tact Max of Mean Cell Intensities (CD3)', filename, not_fit_with_multiplier);
            
            filename  = strcat(filename_scatter_plot,'CD3_mean_vector_median_PD1_Tact');
            analyse_correlation(phenotype_table_all.PD1_CD3_mean_vector_median,phenotype_table_all.Tact_CD3_mean_vector_median, 'PD1 Median of Mean Cell Intensities (CD3)',  'Tact Median of Mean Cell Intensities (CD3)', filename, not_fit_with_multiplier);
            
            filename  = strcat(filename_scatter_plot,'CD3_mean_vector_mode_PD1_Tact');
            analyse_correlation(phenotype_table_all.PD1_CD3_mean_vector_mode,phenotype_table_all.Tact_CD3_mean_vector_mode, 'PD1 Mode of Mean Cell Intensities (CD3)',  'Tact Mode of Mean Cell Intensities (CD3)', filename, not_fit_with_multiplier);
        end
    end
    close all;
end
close all;