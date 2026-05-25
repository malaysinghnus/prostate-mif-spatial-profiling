%Script to analyse qupath features for all gradings 6 to 9 within annotation .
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
filename_slide ='D:\codes\Multiplex_Ultivue\_docs\Slide_ID_with_date.csv'; %Permanent link batch 1 and 2
% filename_slide ='D:\codes\Multiplex_Ultivue\_docs\Slide_ID_with_date_batch_1_3.csv'; %Permanent link batch 1 to 3
% filename_slide ='D:\codes\Multiplex_Ultivue\_docs\Slide_ID_with_date_batch_3.csv'; %Permanent link batch 3

DateStrings = {'2020-01-01'};
current_time = datetime(DateStrings,'InputFormat','yyyy-MM-dd');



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
            
            phenotype_table_all.block_age_month =   split(between(phenotype_table_all.date_of_diagnosis,current_time,'month'),{'month'});
            phenotype_table_all.block_age_year =    split(between(phenotype_table_all.date_of_diagnosis,current_time,'year'),{'year'});
            phenotype_table_all.patient_age_year =  split(between(phenotype_table_all.dob,phenotype_table_all.date_of_diagnosis,'year'),{'year'});
            
%             phenotype_table_all =rmmissing(phenotype_table_all);
            
            phenotype_table_all =sortrows(phenotype_table_all,'Grading','ascend');
            
            phenotype_table_all=movevars(phenotype_table_all,{'Grading';'date_of_diagnosis';'dob';'batch';'block_age_month';'block_age_year';'patient_age_year'},'After','Slide_ID');
            
            
            
            filename_all = strcat(path_annotation,'All_kits_phenotype_table.csv');
            writetable(phenotype_table_all, filename_all);
            
            %All parsing done
            close all;
            
            folder_name_scatter_plot  = strcat(path_annotation,'correlation_plots/');
            if(~isfolder(folder_name_scatter_plot))
                mkdir(folder_name_scatter_plot);
            end
            
            %Correlation analysis
            fprintf('Correlation analysis...\n');
            analyse_correlation_on_all_phenotypes(folder_name_scatter_plot,phenotype_table_all);
            
            %Heatmap using date informations
            parse_csv_and_analyse_tissue_block_age(folder_name_scatter_plot,phenotype_table_all)
            
            
            %Grading Signatures
            fprintf('Grading Signatures...\n');
            %class_name_list = sort(unique( [phenotype_table.Grading])); %all gradings
            %             class_name_list = ["7(3+4)";"7(4+3)";"8(4+4)";"9(4+5)";"6(3+3)"];
            class_name_list = sort(["7(3+4)";"7(4+3)";"8(4+4)";"9(4+5)";"6(3+3)";]);
            
            name_list_all=phenotype_table_all.Properties.VariableNames;
            index_list = 1:length(name_list_all);
            %             column_index_list_curves=  index_list(contains(name_list_all,'density')); %all in kit order
            %             %     column_index_list_curves = [31,32,34,30,71,72,73,75,76,77,78,117,118,119,121,122,123,124,35,125,33,74,120]; % Macrophages (3), Tcell or Lymphocytes (15), Carcinoma (5). Grouped according to cell types
            %             parse_csv_and_plot_curve_for_classes(path_annotation,phenotype_table_all,column_index_list_curves,'All_kits',class_name_list);
            %
            
            
            %         without Negative phenotype density phenotype metrics
            column_index_list_curves=  index_list(and(~contains(name_list_all,'Negative'),contains(name_list_all,'density'))); %all in kit order
            all_first_index = [95:98,102,104,676:681,683,686,1257:1264,1267];
            all_second_index = setdiff(column_index_list_curves,all_first_index);
            all_index_use = [all_first_index,all_second_index];
            color_flag= [ones(1,length(all_first_index)),zeros(1,length(all_second_index))];
            parse_csv_and_plot_curve_for_classes(path_annotation,phenotype_table_all,all_index_use,'All_kits_density',class_name_list,'_positive_density_only','All',color_flag);
            
            all_column_index_list_curves_PDL1=  index_list(and(~contains(name_list_all,'Negative'),and(contains(name_list_all,'PDL1_'),contains(name_list_all,'density'))));
            first_index_PDL1 = [95:98,102,104];  %PDL1 all in kit order
            second_index_PDL1 = setdiff(all_column_index_list_curves_PDL1,first_index_PDL1);
            index_use_PDL1 = [first_index_PDL1,second_index_PDL1];
            color_flag= [ones(1,length(first_index_PDL1)),zeros(1,length(second_index_PDL1))];
            parse_csv_and_plot_curve_for_classes(path_annotation,phenotype_table_all,index_use_PDL1,'All_kits_density',class_name_list,'_positive_S2_PDL1_density_only','PD-L1',color_flag);
            
            all_column_index_list_curves_PD1=  index_list(and(~contains(name_list_all,'Negative'),and(contains(name_list_all,'PD1_'),contains(name_list_all,'density'))));
            first_index_PD1 = [676:681,683,686]; %PD1 all in kit order
            second_index_PD1 = setdiff(all_column_index_list_curves_PD1,first_index_PD1);
            index_use_PD1 = [first_index_PD1,second_index_PD1];
            color_flag= [ones(1,length(first_index_PD1)),zeros(1,length(second_index_PD1))];
            parse_csv_and_plot_curve_for_classes(path_annotation,phenotype_table_all,index_use_PD1,'All_kits_density',class_name_list,'_positive_S3_PD1_density_only','PD-1',color_flag);
            
            all_column_index_list_curves_Tact=  index_list(and(~contains(name_list_all,'Negative'),and(contains(name_list_all,'Tact_'),contains(name_list_all,'density'))));
            first_index_Tact = [1257:1264,1267]; %Tact all in kit order
            second_index_Tact = setdiff(all_column_index_list_curves_Tact,first_index_Tact);
            index_use_Tact = [first_index_Tact,second_index_Tact];
            color_flag= [ones(1,length(first_index_Tact)),zeros(1,length(second_index_Tact))];
            parse_csv_and_plot_curve_for_classes(path_annotation,phenotype_table_all,index_use_Tact,'All_kits_density',class_name_list,'_positive_S4_Tact_density_only','T-act',color_flag);
            
            %     without Negative phenotype DAPI_mean phenotype metrics
            column_index_list_curves=  index_list(and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'DAPI_mean')))); %all in kit order
            all_first_index = [(95+60):(98+60),(102+60),(104+60),(676+60):(681+60),(683+60),(686+60),(1257+60):(1264+60),(1267+60)];
            all_second_index = setdiff(column_index_list_curves,all_first_index);
            all_index_use = [all_first_index,all_second_index];
            color_flag= [ones(1,length(all_first_index)),zeros(1,length(all_second_index))];
            parse_csv_and_plot_curve_for_classes(path_annotation,phenotype_table_all,all_index_use,'All_kits_mean',class_name_list,'_positive_DAPI_mean_only','All DAPI Mean',color_flag);
            
            column_index_list_curves_PDL1=  index_list(and(contains(name_list_all,'PDL1'),and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'DAPI_mean'))))); %PDL1 in kit order
            first_index_PDL1 = [(95+60):(98+60),(102+60),(104+60)];
            second_index_PDL1 = setdiff(column_index_list_curves_PDL1,first_index_PDL1);
            index_use_PDL1 =[first_index_PDL1,second_index_PDL1];
            color_flag= [ones(1,length(first_index_PDL1)),zeros(1,length(second_index_PDL1))];
            parse_csv_and_plot_curve_for_classes(path_annotation,phenotype_table_all,index_use_PDL1,'All_kits_mean',class_name_list,'_positive_S2_PDL1_DAPI_mean_only','PD-L1 DAPI Mean',color_flag);
            
            column_index_list_curves_PD1=  index_list(and(contains(name_list_all,'PD1'),and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'DAPI_mean'))))); %PD1 in kit order
            first_index_PD1 = [(676+60):(681+60),(683+60),(686+60)];
            second_index_PD1 = setdiff(column_index_list_curves_PD1,first_index_PD1);
            index_use_PD1 =[first_index_PD1,second_index_PD1];
            color_flag= [ones(1,length(first_index_PD1)),zeros(1,length(second_index_PD1))];
            parse_csv_and_plot_curve_for_classes(path_annotation,phenotype_table_all,index_use_PD1,'All_kits_mean',class_name_list,'_positive_S3_PD1_DAPI_mean_only','PD-1 DAPI Mean',color_flag);
            
            column_index_list_curves_Tact=  index_list(and(contains(name_list_all,'Tact'),and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'DAPI_mean'))))); %Tact in kit order
            first_index_Tact = [(1257+60):(1264+60),(1267+60)];
            second_index_Tact = setdiff(column_index_list_curves_Tact,first_index_Tact);
            index_use_Tact =[first_index_Tact,second_index_Tact];
            color_flag= [ones(1,length(first_index_Tact)),zeros(1,length(second_index_Tact))];
            parse_csv_and_plot_curve_for_classes(path_annotation,phenotype_table_all,index_use_Tact,'All_kits_mean',class_name_list,'_positive_S4_Tact_DAPI_mean_only','T-act DAPI Mean',color_flag);
            
            column_index_list_curves=  index_list(and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'CD8_mean')))); %PDL1 in kit order
            all_first_index = [(95+90):(98+90),(102+90),(104+90)];
            all_second_index = setdiff(column_index_list_curves,all_first_index);
            all_index_use = [all_first_index,all_second_index];
            color_flag= [ones(1,length(all_first_index)),zeros(1,length(all_second_index))];
            parse_csv_and_plot_curve_for_classes(path_annotation,phenotype_table_all,all_index_use,'All_kits_mean',class_name_list,'_positive_S2_PDL1_CD8_mean_only','PD-L1 CD8 Mean',color_flag);
            
            column_index_list_curves=  index_list(and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'CD68_mean')))); %PDL1 in kit order
            all_first_index = [(95+120):(98+120),(102+120),(104+120)];
            all_second_index = setdiff(column_index_list_curves,all_first_index);
            all_index_use = [all_first_index,all_second_index];
            color_flag= [ones(1,length(all_first_index)),zeros(1,length(all_second_index))];
            parse_csv_and_plot_curve_for_classes(path_annotation,phenotype_table_all,all_index_use,'All_kits_mean',class_name_list,'_positive_S2_PDL1_CD68_mean_only','PD-L1 CD68 Mean',color_flag);
            
            column_index_list_curves=  index_list(and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'PDL1_mean')))); %PDL1 in kit order
            all_first_index = [(95+150):(98+150),(102+150),(104+150)];
            all_second_index = setdiff(column_index_list_curves,all_first_index);
            all_index_use = [all_first_index,all_second_index];
            color_flag= [ones(1,length(all_first_index)),zeros(1,length(all_second_index))];
            parse_csv_and_plot_curve_for_classes(path_annotation,phenotype_table_all,all_index_use,'All_kits_mean',class_name_list,'_positive_S2_PDL1_PDL1_mean_only','PD-L1 PDL1 Mean',color_flag);
            
            %     without Negative phenotype panCK_mean phenotype metrics
            column_index_list_curves=  index_list(and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'panCK_mean')))); %all in kit order
            all_first_index = [(95+180):(98+180),(102+180),(104+180),(676+180):(681+180),(683+180),(686+180),(1257+180):(1264+180),(1267+180)];
            all_second_index = setdiff(column_index_list_curves,all_first_index);
            all_index_use = [all_first_index,all_second_index];
            color_flag= [ones(1,length(all_first_index)),zeros(1,length(all_second_index))];
            parse_csv_and_plot_curve_for_classes(path_annotation,phenotype_table_all,all_index_use,'All_kits_mean',class_name_list,'_positive_panCK_mean_only','All panCK Mean',color_flag);
            
            column_index_list_curves_PDL1=  index_list(and(contains(name_list_all,'PDL1'),and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'panCK_mean'))))); %PDL1 in kit order
            first_index_PDL1 = [(95+180):(98+180),(102+180),(104+180)];
            second_index_PDL1 = setdiff(column_index_list_curves_PDL1,first_index_PDL1);
            index_use_PDL1 =[first_index_PDL1,second_index_PDL1];
            color_flag= [ones(1,length(first_index_PDL1)),zeros(1,length(second_index_PDL1))];
            parse_csv_and_plot_curve_for_classes(path_annotation,phenotype_table_all,index_use_PDL1,'All_kits_mean',class_name_list,'_positive_S2_PDL1_panCK_mean_only','PD-L1 panCK Mean',color_flag);
            
            column_index_list_curves_PD1=  index_list(and(contains(name_list_all,'PD1'),and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'panCK_mean'))))); %PD1 in kit order
            first_index_PD1 = [(676+180):(681+180),(683+180),(686+180)];
            second_index_PD1 = setdiff(column_index_list_curves_PD1,first_index_PD1);
            index_use_PD1 =[first_index_PD1,second_index_PD1];
            color_flag= [ones(1,length(first_index_PD1)),zeros(1,length(second_index_PD1))];
            parse_csv_and_plot_curve_for_classes(path_annotation,phenotype_table_all,index_use_PD1,'All_kits_mean',class_name_list,'_positive_S3_PD1_panCK_mean_only','PD-1 panCK Mean',color_flag);
            
            column_index_list_curves_Tact=  index_list(and(contains(name_list_all,'Tact'),and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'panCK_mean'))))); %Tact in kit order
            first_index_Tact = [(1257+180):(1264+180),(1267+180)];
            second_index_Tact = setdiff(column_index_list_curves_Tact,first_index_Tact);
            index_use_Tact =[first_index_Tact,second_index_Tact];
            color_flag= [ones(1,length(first_index_Tact)),zeros(1,length(second_index_Tact))];
            parse_csv_and_plot_curve_for_classes(path_annotation,phenotype_table_all,index_use_Tact,'All_kits_mean',class_name_list,'_positive_S4_Tact_panCK_mean_only','T-act panCK Mean',color_flag);
            
            %CD45RO_mean
            column_index_list_curves=  index_list(and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'CD45RO_mean')))); %PD1 in kit order
            all_first_index = [(676+90):(681+90),(683+90),(686+90)];
            all_second_index = setdiff(column_index_list_curves,all_first_index);
            all_index_use = [all_first_index,all_second_index];
            color_flag= [ones(1,length(all_first_index)),zeros(1,length(all_second_index))];
            parse_csv_and_plot_curve_for_classes(path_annotation,phenotype_table_all,all_index_use,'All_kits_mean',class_name_list,'_positive_S3_PD1_CD45RO_mean_only','PD-1 CD45RO Mean',color_flag);
            
            %PD1_mean
            column_index_list_curves=  index_list(and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'PD1_mean')))); %PD1 in kit order
            all_first_index = [(676+120):(681+120),(683+120),(686+120)];
            all_second_index = setdiff(column_index_list_curves,all_first_index);
            all_index_use = [all_first_index,all_second_index];
            color_flag= [ones(1,length(all_first_index)),zeros(1,length(all_second_index))];
            parse_csv_and_plot_curve_for_classes(path_annotation,phenotype_table_all,all_index_use,'All_kits_mean',class_name_list,'_positive_S3_PD1_PD1_mean_only','PD-1 PD1 Mean',color_flag);
            
            
            %Ki67_mean
            column_index_list_curves_Tact=  index_list(and(contains(name_list_all,'Tact'),and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'Ki67_mean'))))); %Tact in kit order
            first_index_Tact = [(1257+90):(1264+90),(1267+90)];
            second_index_Tact = setdiff(column_index_list_curves_Tact,first_index_Tact);
            index_use_Tact =[first_index_Tact,second_index_Tact];
            color_flag= [ones(1,length(first_index_Tact)),zeros(1,length(second_index_Tact))];
            parse_csv_and_plot_curve_for_classes(path_annotation,phenotype_table_all,index_use_Tact,'All_kits_mean',class_name_list,'_positive_S4_Tact_Ki67_mean_only','T-act Ki67 Mean',color_flag);
            
            %GranB_mean
            column_index_list_curves_Tact=  index_list(and(contains(name_list_all,'Tact'),and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'GranB_mean'))))); %Tact in kit order
            first_index_Tact = [(1257+120):(1264+120),(1267+120)];
            second_index_Tact = setdiff(column_index_list_curves_Tact,first_index_Tact);
            index_use_Tact =[first_index_Tact,second_index_Tact];
            color_flag= [ones(1,length(first_index_Tact)),zeros(1,length(second_index_Tact))];
            parse_csv_and_plot_curve_for_classes(path_annotation,phenotype_table_all,index_use_Tact,'All_kits_mean',class_name_list,'_positive_S4_Tact_GranB_mean_only','T-act Granzyme B Mean',color_flag);
            
            
            %CD3_mean All
            column_index_list_curves=  index_list(and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'CD3_mean')))); %All in kit order
            all_first_index = [(676+150):(681+150),(683+150),(686+150),(1257+150):(1264+150),(1267+150)];
            all_second_index = setdiff(column_index_list_curves,all_first_index);
            all_index_use = [all_first_index,all_second_index];
            color_flag= [ones(1,length(all_first_index)),zeros(1,length(all_second_index))];
            parse_csv_and_plot_curve_for_classes(path_annotation,phenotype_table_all,all_index_use,'All_kits_mean',class_name_list,'_positive_CD3_mean_only','All CD3 Mean',color_flag);
            
            
            %CD3_mean
            column_index_list_curves_PD1=  index_list(and(contains(name_list_all,'PD1'),and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'CD3_mean'))))); %PD1 in kit order
            first_index_PD1 = [(676+150):(681+150),(683+150),(686+150)];
            second_index_PD1 = setdiff(column_index_list_curves_PD1,first_index_PD1);
            index_use_PD1 = [first_index_PD1,second_index_PD1];
            color_flag= [ones(1,length(first_index_PD1)),zeros(1,length(second_index_PD1))];
            parse_csv_and_plot_curve_for_classes(path_annotation,phenotype_table_all,index_use_PD1,'All_kits_mean',class_name_list,'_positive_S3_PD1_CD3_mean_only','PD-1 CD3 Mean',color_flag);
            
            %CD3_mean
            column_index_list_curves_Tact=  index_list(and(contains(name_list_all,'Tact'),and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'CD3_mean'))))); %Tact in kit order
            first_index_Tact = [(1257+150):(1264+150),(1267+150)];
            second_index_Tact = setdiff(column_index_list_curves_Tact,first_index_Tact);
            index_use_Tact =[first_index_Tact,second_index_Tact];
            color_flag= [ones(1,length(first_index_Tact)),zeros(1,length(second_index_Tact))];
            parse_csv_and_plot_curve_for_classes(path_annotation,phenotype_table_all,index_use_Tact,'All_kits_mean',class_name_list,'_positive_S4_Tact_CD3_mean_only','T-act CD3 Mean',color_flag);
            
            %     without Negative phenotype DAPI_median phenotype metrics
            column_index_list_curves=  index_list(and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'DAPI_median')))); %all in kit order
            all_first_index = [(95+210):(98+210),(102+210),(104+210),(676+210):(681+210),(683+210),(686+210),(1257+210):(1264+210),(1267+210)];
            all_second_index = setdiff(column_index_list_curves,all_first_index);
            all_index_use = [all_first_index,all_second_index];
            color_flag= [ones(1,length(all_first_index)),zeros(1,length(all_second_index))];
            parse_csv_and_plot_curve_for_classes(path_annotation,phenotype_table_all,all_index_use,'All_kits_median',class_name_list,'_positive_DAPI_median_only','All DAPI Median',color_flag);
            
            column_index_list_curves_PDL1=  index_list(and(contains(name_list_all,'PDL1'),and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'DAPI_median'))))); %PDL1 in kit order
            first_index_PDL1 = [(95+210):(98+210),(102+210),(104+210)];
            second_index_PDL1 = setdiff(column_index_list_curves_PDL1,first_index_PDL1);
            index_use_PDL1 =[first_index_PDL1,second_index_PDL1];
            color_flag= [ones(1,length(first_index_PDL1)),zeros(1,length(second_index_PDL1))];
            parse_csv_and_plot_curve_for_classes(path_annotation,phenotype_table_all,index_use_PDL1,'All_kits_median',class_name_list,'_positive_S2_PDL1_DAPI_median_only','PD-L1 DAPI Median',color_flag);
            
            column_index_list_curves_PD1=  index_list(and(contains(name_list_all,'PD1'),and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'DAPI_median'))))); %PD1 in kit order
            first_index_PD1 = [(676+210):(681+210),(683+210),(686+210)];
            second_index_PD1 = setdiff(column_index_list_curves_PD1,first_index_PD1);
            index_use_PD1 =[first_index_PD1,second_index_PD1];
            color_flag= [ones(1,length(first_index_PD1)),zeros(1,length(second_index_PD1))];
            parse_csv_and_plot_curve_for_classes(path_annotation,phenotype_table_all,index_use_PD1,'All_kits_median',class_name_list,'_positive_S3_PD1_DAPI_median_only','PD-1 DAPI Median',color_flag);
            
            column_index_list_curves_Tact=  index_list(and(contains(name_list_all,'Tact'),and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'DAPI_median'))))); %Tact in kit order
            first_index_Tact = [(1257+210):(1264+210),(1267+210)];
            second_index_Tact = setdiff(column_index_list_curves_Tact,first_index_Tact);
            index_use_Tact =[first_index_Tact,second_index_Tact];
            color_flag= [ones(1,length(first_index_Tact)),zeros(1,length(second_index_Tact))];
            parse_csv_and_plot_curve_for_classes(path_annotation,phenotype_table_all,index_use_Tact,'All_kits_median',class_name_list,'_positive_S4_Tact_DAPI_median_only','T-act DAPI Median',color_flag);
            
            column_index_list_curves=  index_list(and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'CD8_median')))); %PDL1 in kit order
            all_first_index = [(95+240):(98+240),(102+240),(104+240)];
            all_second_index = setdiff(column_index_list_curves,all_first_index);
            all_index_use = [all_first_index,all_second_index];
            color_flag= [ones(1,length(all_first_index)),zeros(1,length(all_second_index))];
            parse_csv_and_plot_curve_for_classes(path_annotation,phenotype_table_all,all_index_use,'All_kits_median',class_name_list,'_positive_S2_PDL1_CD8_median_only','PD-L1 CD8 Median',color_flag);
            
            column_index_list_curves=  index_list(and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'CD68_median')))); %PDL1 in kit order
            all_first_index = [(95+270):(98+270),(102+270),(104+270)];
            all_second_index = setdiff(column_index_list_curves,all_first_index);
            all_index_use = [all_first_index,all_second_index];
            color_flag= [ones(1,length(all_first_index)),zeros(1,length(all_second_index))];
            parse_csv_and_plot_curve_for_classes(path_annotation,phenotype_table_all,all_index_use,'All_kits_median',class_name_list,'_positive_S2_PDL1_CD68_median_only','PD-L1 CD68 Median',color_flag);
            
            column_index_list_curves=  index_list(and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'PDL1_median')))); %PDL1 in kit order
            all_first_index = [(95+300):(98+300),(102+300),(104+300)];
            all_second_index = setdiff(column_index_list_curves,all_first_index);
            all_index_use = [all_first_index,all_second_index];
            color_flag= [ones(1,length(all_first_index)),zeros(1,length(all_second_index))];
            parse_csv_and_plot_curve_for_classes(path_annotation,phenotype_table_all,all_index_use,'All_kits_median',class_name_list,'_positive_S2_PDL1_PDL1_median_only','PD-L1 PDL1 Median',color_flag);
            
            %     without Negative phenotype panCK_median phenotype metrics
            column_index_list_curves=  index_list(and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'panCK_median')))); %all in kit order
            all_first_index = [(95+330):(98+330),(102+330),(104+330),(676+330):(681+330),(683+330),(686+330),(1257+330):(1264+330),(1267+330)];
            all_second_index = setdiff(column_index_list_curves,all_first_index);
            all_index_use = [all_first_index,all_second_index];
            color_flag= [ones(1,length(all_first_index)),zeros(1,length(all_second_index))];
            parse_csv_and_plot_curve_for_classes(path_annotation,phenotype_table_all,all_index_use,'All_kits_median',class_name_list,'_positive_panCK_median_only','All panCK Median',color_flag);
            
            column_index_list_curves_PDL1=  index_list(and(contains(name_list_all,'PDL1'),and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'panCK_median'))))); %PDL1 in kit order
            first_index_PDL1 = [(95+330):(98+330),(102+330),(104+330)];
            second_index_PDL1 = setdiff(column_index_list_curves_PDL1,first_index_PDL1);
            index_use_PDL1 =[first_index_PDL1,second_index_PDL1];
            color_flag= [ones(1,length(first_index_PDL1)),zeros(1,length(second_index_PDL1))];
            parse_csv_and_plot_curve_for_classes(path_annotation,phenotype_table_all,index_use_PDL1,'All_kits_median',class_name_list,'_positive_S2_PDL1_panCK_median_only','PD-L1 panCK Median',color_flag);
            
            column_index_list_curves_PD1=  index_list(and(contains(name_list_all,'PD1'),and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'panCK_median'))))); %PD1 in kit order
            first_index_PD1 = [(676+330):(681+330),(683+330),(686+330)];
            second_index_PD1 = setdiff(column_index_list_curves_PD1,first_index_PD1);
            index_use_PD1 =[first_index_PD1,second_index_PD1];
            color_flag= [ones(1,length(first_index_PD1)),zeros(1,length(second_index_PD1))];
            parse_csv_and_plot_curve_for_classes(path_annotation,phenotype_table_all,index_use_PD1,'All_kits_median',class_name_list,'_positive_S3_PD1_panCK_median_only','PD-1 panCK Median',color_flag);
            
            column_index_list_curves_Tact=  index_list(and(contains(name_list_all,'Tact'),and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'panCK_median'))))); %Tact in kit order
            first_index_Tact = [(1257+330):(1264+330),(1267+330)];
            second_index_Tact = setdiff(column_index_list_curves_Tact,first_index_Tact);
            index_use_Tact =[first_index_Tact,second_index_Tact];
            color_flag= [ones(1,length(first_index_Tact)),zeros(1,length(second_index_Tact))];
            parse_csv_and_plot_curve_for_classes(path_annotation,phenotype_table_all,index_use_Tact,'All_kits_median',class_name_list,'_positive_S4_Tact_panCK_median_only','T-act panCK Median',color_flag);
            
            %CD45RO_median
            column_index_list_curves=  index_list(and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'CD45RO_median')))); %PD1 in kit order
            all_first_index = [(676+240):(681+240),(683+240),(686+240)];
            all_second_index = setdiff(column_index_list_curves,all_first_index);
            all_index_use = [all_first_index,all_second_index];
            color_flag= [ones(1,length(all_first_index)),zeros(1,length(all_second_index))];
            parse_csv_and_plot_curve_for_classes(path_annotation,phenotype_table_all,all_index_use,'All_kits_median',class_name_list,'_positive_S3_PD1_CD45RO_median_only','PD-1 CD45RO Median',color_flag);
            
            %PD1_median
            column_index_list_curves=  index_list(and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'PD1_median')))); %PD1 in kit order
            all_first_index = [(676+270):(681+270),(683+270),(686+270)];
            all_second_index = setdiff(column_index_list_curves,all_first_index);
            all_index_use = [all_first_index,all_second_index];
            color_flag= [ones(1,length(all_first_index)),zeros(1,length(all_second_index))];
            parse_csv_and_plot_curve_for_classes(path_annotation,phenotype_table_all,all_index_use,'All_kits_median',class_name_list,'_positive_S3_PD1_PD1_median_only','PD-1 PD1 Median',color_flag);
            
            
            %Ki67_median
            column_index_list_curves_Tact=  index_list(and(contains(name_list_all,'Tact'),and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'Ki67_median'))))); %Tact in kit order
            first_index_Tact = [(1257+240):(1264+240),(1267+240)];
            second_index_Tact = setdiff(column_index_list_curves_Tact,first_index_Tact);
            index_use_Tact =[first_index_Tact,second_index_Tact];
            color_flag= [ones(1,length(first_index_Tact)),zeros(1,length(second_index_Tact))];
            parse_csv_and_plot_curve_for_classes(path_annotation,phenotype_table_all,index_use_Tact,'All_kits_median',class_name_list,'_positive_S4_Tact_Ki67_median_only','T-act Ki67 Median',color_flag);
            
            %GranB_median
            column_index_list_curves_Tact=  index_list(and(contains(name_list_all,'Tact'),and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'GranB_median'))))); %Tact in kit order
            first_index_Tact = [(1257+270):(1264+270),(1267+270)];
            second_index_Tact = setdiff(column_index_list_curves_Tact,first_index_Tact);
            index_use_Tact =[first_index_Tact,second_index_Tact];
            color_flag= [ones(1,length(first_index_Tact)),zeros(1,length(second_index_Tact))];
            parse_csv_and_plot_curve_for_classes(path_annotation,phenotype_table_all,index_use_Tact,'All_kits_median',class_name_list,'_positive_S4_Tact_GranB_median_only','T-act Granzyme B Median',color_flag);
            
            
            %     CD3_median All
            column_index_list_curves=  index_list(and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'CD3_median')))); %All in kit order
            all_first_index = [(676+300):(681+300),(683+300),(686+300),(1257+300):(1264+300),(1267+300)];
            all_second_index = setdiff(column_index_list_curves,all_first_index);
            all_index_use = [all_first_index,all_second_index];
            color_flag= [ones(1,length(all_first_index)),zeros(1,length(all_second_index))];
            parse_csv_and_plot_curve_for_classes(path_annotation,phenotype_table_all,all_index_use,'All_kits_median',class_name_list,'_positive_CD3_median_only','All CD3 Median',color_flag);
            
            
            %     CD3_median PD1
            column_index_list_curves_PD1=  index_list(and(contains(name_list_all,'PD1'),and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'CD3_median'))))); %PD1 in kit order
            first_index_PD1 = [(676+300):(681+300),(683+300),(686+300)];
            second_index_PD1 = setdiff(column_index_list_curves_PD1,first_index_PD1);
            index_use_PD1 = [first_index_PD1,second_index_PD1];
            color_flag= [ones(1,length(first_index_PD1)),zeros(1,length(second_index_PD1))];
            parse_csv_and_plot_curve_for_classes(path_annotation,phenotype_table_all,index_use_PD1,'All_kits_median',class_name_list,'_positive_S3_PD1_CD3_median_only','PD-1 CD3 Median',color_flag);
            
            %     CD3_median Tact
            column_index_list_curves_Tact=  index_list(and(contains(name_list_all,'Tact'),and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'CD3_median'))))); %Tact in kit order
            first_index_Tact = [(1257+300):(1264+300),(1267+300)];
            second_index_Tact = setdiff(column_index_list_curves_Tact,first_index_Tact);
            index_use_Tact =[first_index_Tact,second_index_Tact];
            color_flag= [ones(1,length(first_index_Tact)),zeros(1,length(second_index_Tact))];
            parse_csv_and_plot_curve_for_classes(path_annotation,phenotype_table_all,index_use_Tact,'All_kits_median',class_name_list,'_positive_S4_Tact_CD3_median_only','T-act CD3 Median',color_flag);
            
            %     without Negative phenotype DAPI_median phenotype metrics
            column_index_list_curves=  index_list(and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'DAPI_median')))); %all in kit order
            all_first_index = [(95+210):(98+210),(102+210),(104+210),(676+210):(681+210),(683+210),(686+210),(1257+210):(1264+210),(1267+210)];
            all_second_index = setdiff(column_index_list_curves,all_first_index);
            all_index_use = [all_first_index,all_second_index];
            color_flag= [ones(1,length(all_first_index)),zeros(1,length(all_second_index))];
            parse_csv_and_plot_curve_for_classes(path_annotation,phenotype_table_all,all_index_use,'All_kits_median',class_name_list,'_positive_DAPI_median_only','All DAPI Median',color_flag);
            
            column_index_list_curves_PDL1=  index_list(and(contains(name_list_all,'PDL1'),and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'DAPI_median'))))); %PDL1 in kit order
            first_index_PDL1 = [(95+210):(98+210),(102+210),(104+210)];
            second_index_PDL1 = setdiff(column_index_list_curves_PDL1,first_index_PDL1);
            index_use_PDL1 =[first_index_PDL1,second_index_PDL1];
            color_flag= [ones(1,length(first_index_PDL1)),zeros(1,length(second_index_PDL1))];
            parse_csv_and_plot_curve_for_classes(path_annotation,phenotype_table_all,index_use_PDL1,'All_kits_median',class_name_list,'_positive_S2_PDL1_DAPI_median_only','PD-L1 DAPI Median',color_flag);
            
            column_index_list_curves_PD1=  index_list(and(contains(name_list_all,'PD1'),and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'DAPI_median'))))); %PD1 in kit order
            first_index_PD1 = [(676+210):(681+210),(683+210),(686+210)];
            second_index_PD1 = setdiff(column_index_list_curves_PD1,first_index_PD1);
            index_use_PD1 =[first_index_PD1,second_index_PD1];
            color_flag= [ones(1,length(first_index_PD1)),zeros(1,length(second_index_PD1))];
            parse_csv_and_plot_curve_for_classes(path_annotation,phenotype_table_all,index_use_PD1,'All_kits_median',class_name_list,'_positive_S3_PD1_DAPI_median_only','PD-1 DAPI Median',color_flag);
            
            column_index_list_curves_Tact=  index_list(and(contains(name_list_all,'Tact'),and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'DAPI_median'))))); %Tact in kit order
            first_index_Tact = [(1257+210):(1264+210),(1267+210)];
            second_index_Tact = setdiff(column_index_list_curves_Tact,first_index_Tact);
            index_use_Tact =[first_index_Tact,second_index_Tact];
            color_flag= [ones(1,length(first_index_Tact)),zeros(1,length(second_index_Tact))];
            parse_csv_and_plot_curve_for_classes(path_annotation,phenotype_table_all,index_use_Tact,'All_kits_median',class_name_list,'_positive_S4_Tact_DAPI_median_only','T-act DAPI Median',color_flag);
            
            column_index_list_curves=  index_list(and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'CD8_median')))); %PDL1 in kit order
            all_first_index = [(95+240):(98+240),(102+240),(104+240)];
            all_second_index = setdiff(column_index_list_curves,all_first_index);
            all_index_use = [all_first_index,all_second_index];
            color_flag= [ones(1,length(all_first_index)),zeros(1,length(all_second_index))];
            parse_csv_and_plot_curve_for_classes(path_annotation,phenotype_table_all,all_index_use,'All_kits_median',class_name_list,'_positive_S2_PDL1_CD8_median_only','PD-L1 CD8 Median',color_flag);
            
            column_index_list_curves=  index_list(and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'CD68_median')))); %PDL1 in kit order
            all_first_index = [(95+270):(98+270),(102+270),(104+270)];
            all_second_index = setdiff(column_index_list_curves,all_first_index);
            all_index_use = [all_first_index,all_second_index];
            color_flag= [ones(1,length(all_first_index)),zeros(1,length(all_second_index))];
            parse_csv_and_plot_curve_for_classes(path_annotation,phenotype_table_all,all_index_use,'All_kits_median',class_name_list,'_positive_S2_PDL1_CD68_median_only','PD-L1 CD68 Median',color_flag);
            
            column_index_list_curves=  index_list(and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'PDL1_median')))); %PDL1 in kit order
            all_first_index = [(95+300):(98+300),(102+300),(104+300)];
            all_second_index = setdiff(column_index_list_curves,all_first_index);
            all_index_use = [all_first_index,all_second_index];
            color_flag= [ones(1,length(all_first_index)),zeros(1,length(all_second_index))];
            parse_csv_and_plot_curve_for_classes(path_annotation,phenotype_table_all,all_index_use,'All_kits_median',class_name_list,'_positive_S2_PDL1_PDL1_median_only','PD-L1 PDL1 Median',color_flag);
            
            %     without Negative phenotype panCK_median phenotype metrics
            column_index_list_curves=  index_list(and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'panCK_median')))); %all in kit order
            all_first_index = [(95+330):(98+330),(102+330),(104+330),(676+330):(681+330),(683+330),(686+330),(1257+330):(1264+330),(1267+330)];
            all_second_index = setdiff(column_index_list_curves,all_first_index);
            all_index_use = [all_first_index,all_second_index];
            color_flag= [ones(1,length(all_first_index)),zeros(1,length(all_second_index))];
            parse_csv_and_plot_curve_for_classes(path_annotation,phenotype_table_all,all_index_use,'All_kits_median',class_name_list,'_positive_panCK_median_only','All panCK Median',color_flag);
            
            column_index_list_curves_PDL1=  index_list(and(contains(name_list_all,'PDL1'),and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'panCK_median'))))); %PDL1 in kit order
            first_index_PDL1 = [(95+330):(98+330),(102+330),(104+330)];
            second_index_PDL1 = setdiff(column_index_list_curves_PDL1,first_index_PDL1);
            index_use_PDL1 =[first_index_PDL1,second_index_PDL1];
            color_flag= [ones(1,length(first_index_PDL1)),zeros(1,length(second_index_PDL1))];
            parse_csv_and_plot_curve_for_classes(path_annotation,phenotype_table_all,index_use_PDL1,'All_kits_median',class_name_list,'_positive_S2_PDL1_panCK_median_only','PD-L1 panCK Median',color_flag);
            
            column_index_list_curves_PD1=  index_list(and(contains(name_list_all,'PD1'),and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'panCK_median'))))); %PD1 in kit order
            first_index_PD1 = [(676+330):(681+330),(683+330),(686+330)];
            second_index_PD1 = setdiff(column_index_list_curves_PD1,first_index_PD1);
            index_use_PD1 =[first_index_PD1,second_index_PD1];
            color_flag= [ones(1,length(first_index_PD1)),zeros(1,length(second_index_PD1))];
            parse_csv_and_plot_curve_for_classes(path_annotation,phenotype_table_all,index_use_PD1,'All_kits_median',class_name_list,'_positive_S3_PD1_panCK_median_only','PD-1 panCK Median',color_flag);
            
            column_index_list_curves_Tact=  index_list(and(contains(name_list_all,'Tact'),and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'panCK_median'))))); %Tact in kit order
            first_index_Tact = [(1257+330):(1264+330),(1267+330)];
            second_index_Tact = setdiff(column_index_list_curves_Tact,first_index_Tact);
            index_use_Tact =[first_index_Tact,second_index_Tact];
            color_flag= [ones(1,length(first_index_Tact)),zeros(1,length(second_index_Tact))];
            parse_csv_and_plot_curve_for_classes(path_annotation,phenotype_table_all,index_use_Tact,'All_kits_median',class_name_list,'_positive_S4_Tact_panCK_median_only','T-act panCK Median',color_flag);
            
            %CD45RO_median
            column_index_list_curves=  index_list(and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'CD45RO_median')))); %PD1 in kit order
            all_first_index = [(676+240):(681+240),(683+240),(686+240)];
            all_second_index = setdiff(column_index_list_curves,all_first_index);
            all_index_use = [all_first_index,all_second_index];
            color_flag= [ones(1,length(all_first_index)),zeros(1,length(all_second_index))];
            parse_csv_and_plot_curve_for_classes(path_annotation,phenotype_table_all,all_index_use,'All_kits_median',class_name_list,'_positive_S3_PD1_CD45RO_median_only','PD-1 CD45RO Median',color_flag);
            
            %PD1_median
            column_index_list_curves=  index_list(and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'PD1_median')))); %PD1 in kit order
            all_first_index = [(676+270):(681+270),(683+270),(686+270)];
            all_second_index = setdiff(column_index_list_curves,all_first_index);
            all_index_use = [all_first_index,all_second_index];
            color_flag= [ones(1,length(all_first_index)),zeros(1,length(all_second_index))];
            parse_csv_and_plot_curve_for_classes(path_annotation,phenotype_table_all,all_index_use,'All_kits_median',class_name_list,'_positive_S3_PD1_PD1_median_only','PD-1 PD1 Median',color_flag);
            
            %Ki67_median
            column_index_list_curves_Tact=  index_list(and(contains(name_list_all,'Tact'),and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'Ki67_median'))))); %Tact in kit order
            first_index_Tact = [(1257+240):(1264+240),(1267+240)];
            second_index_Tact = setdiff(column_index_list_curves_Tact,first_index_Tact);
            index_use_Tact =[first_index_Tact,second_index_Tact];
            color_flag= [ones(1,length(first_index_Tact)),zeros(1,length(second_index_Tact))];
            parse_csv_and_plot_curve_for_classes(path_annotation,phenotype_table_all,index_use_Tact,'All_kits_median',class_name_list,'_positive_S4_Tact_Ki67_median_only','T-act Ki67 Median',color_flag);
            
            %GranB_median
            column_index_list_curves_Tact=  index_list(and(contains(name_list_all,'Tact'),and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'GranB_median'))))); %Tact in kit order
            first_index_Tact = [(1257+270):(1264+270),(1267+270)];
            second_index_Tact = setdiff(column_index_list_curves_Tact,first_index_Tact);
            index_use_Tact =[first_index_Tact,second_index_Tact];
            color_flag= [ones(1,length(first_index_Tact)),zeros(1,length(second_index_Tact))];
            parse_csv_and_plot_curve_for_classes(path_annotation,phenotype_table_all,index_use_Tact,'All_kits_median',class_name_list,'_positive_S4_Tact_GranB_median_only','T-act Granzyme B Median',color_flag);
            
            %     CD3_median All
            column_index_list_curves=  index_list(and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'CD3_median')))); %All in kit order
            all_first_index = [(676+300):(681+300),(683+300),(686+300),(1257+300):(1264+300),(1267+300)];
            all_second_index = setdiff(column_index_list_curves,all_first_index);
            all_index_use = [all_first_index,all_second_index];
            color_flag= [ones(1,length(all_first_index)),zeros(1,length(all_second_index))];
            parse_csv_and_plot_curve_for_classes(path_annotation,phenotype_table_all,all_index_use,'All_kits_median',class_name_list,'_positive_CD3_median_only','All CD3 Median',color_flag);
            
            
            %     CD3_median PD1
            column_index_list_curves_PD1=  index_list(and(contains(name_list_all,'PD1'),and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'CD3_median'))))); %PD1 in kit order
            first_index_PD1 = [(676+300):(681+300),(683+300),(686+300)];
            second_index_PD1 = setdiff(column_index_list_curves_PD1,first_index_PD1);
            index_use_PD1 = [first_index_PD1,second_index_PD1];
            color_flag= [ones(1,length(first_index_PD1)),zeros(1,length(second_index_PD1))];
            parse_csv_and_plot_curve_for_classes(path_annotation,phenotype_table_all,index_use_PD1,'All_kits_median',class_name_list,'_positive_S3_PD1_CD3_median_only','PD-1 CD3 Median',color_flag);
            
            %     CD3_median Tact
            column_index_list_curves_Tact=  index_list(and(contains(name_list_all,'Tact'),and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'CD3_median'))))); %Tact in kit order
            first_index_Tact = [(1257+300):(1264+300),(1267+300)];
            second_index_Tact = setdiff(column_index_list_curves_Tact,first_index_Tact);
            index_use_Tact =[first_index_Tact,second_index_Tact];
            color_flag= [ones(1,length(first_index_Tact)),zeros(1,length(second_index_Tact))];
            parse_csv_and_plot_curve_for_classes(path_annotation,phenotype_table_all,index_use_Tact,'All_kits_median',class_name_list,'_positive_S4_Tact_CD3_median_only','T-act CD3 Median',color_flag);
            
            %         without Negative phenotype DAPI_mode phenotype metrics
            column_index_list_curves=  index_list(and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'DAPI_mode')))); %all in kit order
            all_first_index = [(95+360):(98+360),(102+360),(104+360),(676+360):(681+360),(683+360),(686+360),(1257+360):(1264+360),(1267+360)];
            all_second_index = setdiff(column_index_list_curves,all_first_index);
            all_index_use = [all_first_index,all_second_index];
            color_flag= [ones(1,length(all_first_index)),zeros(1,length(all_second_index))];
            parse_csv_and_plot_curve_for_classes(path_annotation,phenotype_table_all,all_index_use,'All_kits_mode',class_name_list,'_positive_DAPI_mode_only','All DAPI Mode',color_flag);
            
            column_index_list_curves_PDL1=  index_list(and(contains(name_list_all,'PDL1'),and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'DAPI_mode'))))); %PDL1 in kit order
            first_index_PDL1 = [(95+360):(98+360),(102+360),(104+360)];
            second_index_PDL1 = setdiff(column_index_list_curves_PDL1,first_index_PDL1);
            index_use_PDL1 =[first_index_PDL1,second_index_PDL1];
            color_flag= [ones(1,length(first_index_PDL1)),zeros(1,length(second_index_PDL1))];
            parse_csv_and_plot_curve_for_classes(path_annotation,phenotype_table_all,index_use_PDL1,'All_kits_mode',class_name_list,'_positive_S2_PDL1_DAPI_mode_only','PD-L1 DAPI Mode',color_flag);
            
            column_index_list_curves_PD1=  index_list(and(contains(name_list_all,'PD1'),and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'DAPI_mode'))))); %PD1 in kit order
            first_index_PD1 = [(676+360):(681+360),(683+360),(686+360)];
            second_index_PD1 = setdiff(column_index_list_curves_PD1,first_index_PD1);
            index_use_PD1 =[first_index_PD1,second_index_PD1];
            color_flag= [ones(1,length(first_index_PD1)),zeros(1,length(second_index_PD1))];
            parse_csv_and_plot_curve_for_classes(path_annotation,phenotype_table_all,index_use_PD1,'All_kits_mode',class_name_list,'_positive_S3_PD1_DAPI_mode_only','PD-1 DAPI Mode',color_flag);
            
            column_index_list_curves_Tact=  index_list(and(contains(name_list_all,'Tact'),and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'DAPI_mode'))))); %Tact in kit order
            first_index_Tact = [(1257+360):(1264+360),(1267+360)];
            second_index_Tact = setdiff(column_index_list_curves_Tact,first_index_Tact);
            index_use_Tact =[first_index_Tact,second_index_Tact];
            color_flag= [ones(1,length(first_index_Tact)),zeros(1,length(second_index_Tact))];
            parse_csv_and_plot_curve_for_classes(path_annotation,phenotype_table_all,index_use_Tact,'All_kits_mode',class_name_list,'_positive_S4_Tact_DAPI_mode_only','T-act DAPI Mode',color_flag);
            
            column_index_list_curves=  index_list(and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'CD8_mode')))); %PDL1 in kit order
            all_first_index = [(95+390):(98+390),(102+390),(104+390)];
            all_second_index = setdiff(column_index_list_curves,all_first_index);
            all_index_use = [all_first_index,all_second_index];
            color_flag= [ones(1,length(all_first_index)),zeros(1,length(all_second_index))];
            parse_csv_and_plot_curve_for_classes(path_annotation,phenotype_table_all,all_index_use,'All_kits_mode',class_name_list,'_positive_S2_PDL1_CD8_mode_only','PD-L1 CD8 Mode',color_flag);
            
            column_index_list_curves=  index_list(and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'CD68_mode')))); %PDL1 in kit order
            all_first_index = [(95+420):(98+420),(102+420),(104+420)];
            all_second_index = setdiff(column_index_list_curves,all_first_index);
            all_index_use = [all_first_index,all_second_index];
            color_flag= [ones(1,length(all_first_index)),zeros(1,length(all_second_index))];
            parse_csv_and_plot_curve_for_classes(path_annotation,phenotype_table_all,all_index_use,'All_kits_mode',class_name_list,'_positive_S2_PDL1_CD68_mode_only','PD-L1 CD68 Mode',color_flag);
            
            column_index_list_curves=  index_list(and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'PDL1_mode')))); %PDL1 in kit order
            all_first_index = [(95+450):(98+450),(102+450),(104+450)];
            all_second_index = setdiff(column_index_list_curves,all_first_index);
            all_index_use = [all_first_index,all_second_index];
            color_flag= [ones(1,length(all_first_index)),zeros(1,length(all_second_index))];
            parse_csv_and_plot_curve_for_classes(path_annotation,phenotype_table_all,all_index_use,'All_kits_mode',class_name_list,'_positive_S2_PDL1_PDL1_mode_only','PD-L1 PDL1 Mode',color_flag);
            
            %     without Negative phenotype panCK_mode phenotype metrics
            column_index_list_curves=  index_list(and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'panCK_mode')))); %all in kit order
            all_first_index = [(95+480):(98+480),(102+480),(104+480),(676+480):(681+480),(683+480),(686+480),(1257+480):(1264+480),(1267+480)];
            all_second_index = setdiff(column_index_list_curves,all_first_index);
            all_index_use = [all_first_index,all_second_index];
            color_flag= [ones(1,length(all_first_index)),zeros(1,length(all_second_index))];
            parse_csv_and_plot_curve_for_classes(path_annotation,phenotype_table_all,all_index_use,'All_kits_mode',class_name_list,'_positive_panCK_mode_only','All panCK Mode',color_flag);
            
            column_index_list_curves_PDL1=  index_list(and(contains(name_list_all,'PDL1'),and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'panCK_mode'))))); %PDL1 in kit order
            first_index_PDL1 = [(95+480):(98+480),(102+480),(104+480)];
            second_index_PDL1 = setdiff(column_index_list_curves_PDL1,first_index_PDL1);
            index_use_PDL1 =[first_index_PDL1,second_index_PDL1];
            color_flag= [ones(1,length(first_index_PDL1)),zeros(1,length(second_index_PDL1))];
            parse_csv_and_plot_curve_for_classes(path_annotation,phenotype_table_all,index_use_PDL1,'All_kits_mode',class_name_list,'_positive_S2_PDL1_panCK_mode_only','PD-L1 panCK Mode',color_flag);
            
            column_index_list_curves_PD1=  index_list(and(contains(name_list_all,'PD1'),and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'panCK_mode'))))); %PD1 in kit order
            first_index_PD1 = [(676+480):(681+480),(683+480),(686+480)];
            second_index_PD1 = setdiff(column_index_list_curves_PD1,first_index_PD1);
            index_use_PD1 =[first_index_PD1,second_index_PD1];
            color_flag= [ones(1,length(first_index_PD1)),zeros(1,length(second_index_PD1))];
            parse_csv_and_plot_curve_for_classes(path_annotation,phenotype_table_all,index_use_PD1,'All_kits_mode',class_name_list,'_positive_S3_PD1_panCK_mode_only','PD-1 panCK Mode',color_flag);
            
            column_index_list_curves_Tact=  index_list(and(contains(name_list_all,'Tact'),and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'panCK_mode'))))); %Tact in kit order
            first_index_Tact = [(1257+480):(1264+480),(1267+480)];
            second_index_Tact = setdiff(column_index_list_curves_Tact,first_index_Tact);
            index_use_Tact =[first_index_Tact,second_index_Tact];
            color_flag= [ones(1,length(first_index_Tact)),zeros(1,length(second_index_Tact))];
            parse_csv_and_plot_curve_for_classes(path_annotation,phenotype_table_all,index_use_Tact,'All_kits_mode',class_name_list,'_positive_S4_Tact_panCK_mode_only','T-act panCK Mode',color_flag);
            
            %CD45RO_mode
            column_index_list_curves=  index_list(and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'CD45RO_mode')))); %PD1 in kit order
            all_first_index = [(676+390):(681+390),(683+390),(686+390)];
            all_second_index = setdiff(column_index_list_curves,all_first_index);
            all_index_use = [all_first_index,all_second_index];
            color_flag= [ones(1,length(all_first_index)),zeros(1,length(all_second_index))];
            parse_csv_and_plot_curve_for_classes(path_annotation,phenotype_table_all,all_index_use,'All_kits_mode',class_name_list,'_positive_S3_PD1_CD45RO_mode_only','PD-1 CD45RO Mode',color_flag);
            
            %PD1_mode
            column_index_list_curves=  index_list(and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'PD1_mode')))); %PD1 in kit order
            all_first_index = [(676+420):(681+420),(683+420),(686+420)];
            all_second_index = setdiff(column_index_list_curves,all_first_index);
            all_index_use = [all_first_index,all_second_index];
            color_flag= [ones(1,length(all_first_index)),zeros(1,length(all_second_index))];
            parse_csv_and_plot_curve_for_classes(path_annotation,phenotype_table_all,all_index_use,'All_kits_mode',class_name_list,'_positive_S3_PD1_PD1_mode_only','PD-1 PD1 Mode',color_flag);
            
            
            %Ki67_mode
            column_index_list_curves_Tact=  index_list(and(contains(name_list_all,'Tact'),and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'Ki67_mode'))))); %Tact in kit order
            first_index_Tact = [(1257+390):(1264+390),(1267+390)];
            second_index_Tact = setdiff(column_index_list_curves_Tact,first_index_Tact);
            index_use_Tact =[first_index_Tact,second_index_Tact];
            color_flag= [ones(1,length(first_index_Tact)),zeros(1,length(second_index_Tact))];
            parse_csv_and_plot_curve_for_classes(path_annotation,phenotype_table_all,index_use_Tact,'All_kits_mode',class_name_list,'_positive_S4_Tact_Ki67_mode_only','T-act Ki67 Mode',color_flag);
            
            %GranB_mode
            column_index_list_curves_Tact=  index_list(and(contains(name_list_all,'Tact'),and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'GranB_mode'))))); %Tact in kit order
            first_index_Tact = [(1257+420):(1264+420),(1267+420)];
            second_index_Tact = setdiff(column_index_list_curves_Tact,first_index_Tact);
            index_use_Tact =[first_index_Tact,second_index_Tact];
            color_flag= [ones(1,length(first_index_Tact)),zeros(1,length(second_index_Tact))];
            parse_csv_and_plot_curve_for_classes(path_annotation,phenotype_table_all,index_use_Tact,'All_kits_mode',class_name_list,'_positive_S4_Tact_GranB_mode_only','T-act Granzyme B Mode',color_flag);
            
            
            %     CD3_mode All
            column_index_list_curves=  index_list(and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'CD3_mode')))); %All in kit order
            all_first_index = [(676+450):(681+450),(683+450),(686+450),(1257+450):(1264+450),(1267+450)];
            all_second_index = setdiff(column_index_list_curves,all_first_index);
            all_index_use = [all_first_index,all_second_index];
            color_flag= [ones(1,length(all_first_index)),zeros(1,length(all_second_index))];
            parse_csv_and_plot_curve_for_classes(path_annotation,phenotype_table_all,all_index_use,'All_kits_mode',class_name_list,'_positive_CD3_mode_only','All CD3 Mode',color_flag);
            
            
            %     CD3_mode PD1
            column_index_list_curves_PD1=  index_list(and(contains(name_list_all,'PD1'),and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'CD3_mode'))))); %PD1 in kit order
            first_index_PD1 = [(676+450):(681+450),(683+450),(686+450)];
            second_index_PD1 = setdiff(column_index_list_curves_PD1,first_index_PD1);
            index_use_PD1 = [first_index_PD1,second_index_PD1];
            color_flag= [ones(1,length(first_index_PD1)),zeros(1,length(second_index_PD1))];
            parse_csv_and_plot_curve_for_classes(path_annotation,phenotype_table_all,index_use_PD1,'All_kits_mode',class_name_list,'_positive_S3_PD1_CD3_mode_only','PD-1 CD3 Mode',color_flag);
            
            %     CD3_mode Tact
            column_index_list_curves_Tact=  index_list(and(contains(name_list_all,'Tact'),and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'CD3_mode'))))); %Tact in kit order
            first_index_Tact = [(1257+450):(1264+450),(1267+450)];
            second_index_Tact = setdiff(column_index_list_curves_Tact,first_index_Tact);
            index_use_Tact =[first_index_Tact,second_index_Tact];
            color_flag= [ones(1,length(first_index_Tact)),zeros(1,length(second_index_Tact))];
            parse_csv_and_plot_curve_for_classes(path_annotation,phenotype_table_all,index_use_Tact,'All_kits_mode',class_name_list,'_positive_S4_Tact_CD3_mode_only','T-act CD3 Mode',color_flag);
            %
            %Bar plots and t-tests
            fprintf('Bar plots and t tests...\n');
            %Bar plots
            column_index_list_bar=    index_list(or( contains(name_list_all,'mean_vector_mean'),or( contains(name_list_all,'count'),or( contains(name_list_all,'tissue'),or(contains(name_list_all,'percentage'),contains(name_list_all,'density'))))));
            parse_csv_and_bar_plot_across_classes(path_annotation,phenotype_table_all,column_index_list_bar,'All_kits_density');
            
            %All kits t-test
            column_index_list_all=    index_list( and(~contains(name_list_all,'Negative'),   contains(name_list_all,'density')));
            %     column_index_list_all=    index_list(  contains(name_list_all,'density')); %As we have correlation between percentage and density. We do t-test between density phenotype only.
            parse_csv_and_t_test(path_annotation,phenotype_table_all,column_index_list_all,'All_kits_density');
            
            %         All kits t-test: mean of mean cell intensity
            column_index_list_all=    index_list(and(~contains(name_list_all,'_DAPI_mean'),and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'_mean'))))); %Only  +ves and mean phenotypes
            parse_csv_and_t_test(path_annotation,phenotype_table_all,column_index_list_all,'All_kits_mean');
            
            %         All kits t-test: median of mean cell intensity
            column_index_list_all=    index_list(and(~contains(name_list_all,'_DAPI_median'),and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'_median'))))); %Only  +ves and median phenotypes
            parse_csv_and_t_test(path_annotation,phenotype_table_all,column_index_list_all,'All_kits_median');
            
            
            %         All kits t-test: median of mean cell intensity
            column_index_list_all=    index_list(and(~contains(name_list_all,'_DAPI_mode'),and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'_mode'))))); %Only  +ves and mode phenotypes
            parse_csv_and_t_test(path_annotation,phenotype_table_all,column_index_list_all,'All_kits_mode');
            
            
        end
        
        tEnd = toc(tStart_iter);
        fprintf('One set of Qupath feature analysis done for all images %d hours %d minutes and %2.2f seconds for slides.\n', floor(tEnd/3600),floor(rem(tEnd,3600)/60), rem(tEnd,60));
        close all;
        
    end
    close all;
    
    
end
close all;

tEnd = toc(tStart_iter);
fprintf('All Qupath feature analysis done for all images %d hours %d minutes and %2.2f seconds for slides.\n', floor(tEnd/3600),floor(rem(tEnd,3600)/60), rem(tEnd,60));
