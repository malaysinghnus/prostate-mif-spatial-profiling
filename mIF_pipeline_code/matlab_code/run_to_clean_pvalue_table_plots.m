%Script to clean pvalue plots in annotations
%The analysis for the qupath features is done using ttest and bar chart.
% Steps:
%1) Read the CSV files
%2) compute grading wise bar chart
%3) compute p value using parse_csv_and_t_test()
%4) plot bar chart with p value. Save the phenotype with corresponding p value
%5) compute patient wise phenotype across kits in bar plot
%6) compute all the correlation between various phenotypes within and
%across kits using analyse_correlation_on_all_phenotypes()
% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020
% clear all;clc;close all


tStart = tic;

% input_path_list = ["D:\codes\Multiplex_Ultivue\grading_wise_analysis\20200601\"];
% 
% for path_index = 1:length(input_path_list)
%     tStart_iter = tic;
%     input_folder = input_path_list(path_index);
%     fprintf('Qupath feature %s\n',input_folder);
%     
%     %     All parsing done
%     close all;
%     
%     fprintf('\n\nT-tests pvalue table clean up...\n');
%     
%     
%     % All kits t-test: density
%     parse_csv_and_clean_t_test_pvalue_plot(input_folder,'All_kits_density');
%     
%     %     All kits t-test: mean of mean cell intensity
%     parse_csv_and_clean_t_test_pvalue_plot(input_folder,'All_kits_mean');
%     
%     %     All kits t-test: median of mean cell intensity
%     parse_csv_and_clean_t_test_pvalue_plot(input_folder,'All_kits_median');
%     
%     
%     %     All kits t-test: median of mean cell intensity
%     parse_csv_and_clean_t_test_pvalue_plot(input_folder,'All_kits_mode');
%     
%     
%     
%     tEnd = toc(tStart_iter);
%     fprintf('One set of T-test pvalue plot cleaning done for all images %d hours %d minutes and %2.2f seconds for slides.\n', floor(tEnd/3600),floor(rem(tEnd,3600)/60), rem(tEnd,60));
%     close all;
%     
% end




input_path_list = ["D:\codes\Multiplex_Ultivue\grading_wise_analysis\20200708\"]; %Updated Phenotype definition 20200602


annotation_list =["Gleason grade 3","Gleason grade 4 (poorly formed glands)","Gleason grade 4 (cribriform glands)", ...
    "Gleason grade 5 (Solid sheets)", "Gleason grade 5 (comedonecrosis)","Gleason grade 5 (Cords cell)",...
    "Normal", "Adenosis","Nerves", "Vascular structures","Inflammatory cells (acute)","Inflammatory cells (chronic)",...
    "Inflammatory cells (mixed)",  "Extraprostatic adipose tissue","High grade prostatic intraepithelial neoplasia (HG-PIN)",...
    "Desmoplastic stroma", "Perineural invasion","Lymphovascular invasion",  "Extraprostatic extension"];

for annotation_index = 4:length(annotation_list)
    annotation_name = char(strrep(annotation_list(annotation_index),' ','_'));
    
    
    
    for path_index = 1:length(input_path_list)
        tStart_iter = tic;
        input_folder = input_path_list(path_index);
        
        fprintf('Qupath feature %s\nAnnotation %s\n\n',input_folder,annotation_name);
        
        path_annotation= strcat(input_folder,filesep,annotation_name,filesep);
        
        
        
        %     All parsing done
        close all;
        
        fprintf('\n\nT-tests pvalue table clean up...\n');
        
        
        % All kits t-test: density
        
        
        parse_csv_and_clean_t_test_pvalue_plot(path_annotation,'All_kits_density');
        
        %         All kits t-test: mean of mean cell intensity
        parse_csv_and_clean_t_test_pvalue_plot(path_annotation,'All_kits_mean');
        
        %         All kits t-test: median of mean cell intensity
        parse_csv_and_clean_t_test_pvalue_plot(path_annotation,'All_kits_median');
        
        
        %         All kits t-test: median of mean cell intensity
        parse_csv_and_clean_t_test_pvalue_plot(path_annotation,'All_kits_mode');
        
        
        
        tEnd = toc(tStart_iter);
        fprintf('One set of T-test pvalue plot cleaning done for all images %d hours %d minutes and %2.2f seconds for slides.\n', floor(tEnd/3600),floor(rem(tEnd,3600)/60), rem(tEnd,60));
        close all;
        
    end
end

tEnd = toc(tStart_iter);
fprintf('All T-test pvalue plot cleaning done for all images %d hours %d minutes and %2.2f seconds for slides.\n', floor(tEnd/3600),floor(rem(tEnd,3600)/60), rem(tEnd,60));
