%Script to plot significant t-test plots and consolidate all
% information for heatmaps for figure
% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020


clear all; close all; clc;


tStart = tic;

in_path= 'F:\OneDrive\tem\figure_plots\';
output_csv_file_name_consolidated_individual_list =strcat(in_path,'All_significant_count_consolidated_list.csv');




function_params.type='tophat';
function_params.disk_radius=27;
function_params.smooth=2;
table_header_names=["CSV","Detection_Name","Phenotype_Name","Type","Pair","Class_1","Class_2","N_class_1","Mean_class_1","Standard_Deviation_class_1","Standard_Error_class_1","N_class_2","Mean_class_2","Standard_Deviation_class_2","Standard_Error_class_2","P_value"];


if(~isfile(output_csv_file_name_consolidated_individual_list))
    consolidated_statistics_table = cell2table(cell(0,length(table_header_names)), 'VariableNames', table_header_names);
    
    in_folder_list= dir(in_path);
    for in_folder_index = 3:length(in_folder_list)
        
        
        
        path = strcat(in_path,filesep, in_folder_list(in_folder_index).name,filesep);
        if(isfolder(path))
            
            switch in_folder_list(in_folder_index).name
                case 'Manual_GMM'
                    detection_method_name = 'Original QPTIFF and Manual GMM: WSI';
                case 'TopHat_moments'
                    detection_method_name = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'Moments: WSI');
                case 'TopHat_moments_tri_first_non_zero'
                    detection_method_name = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'Moments Tri First Non Zero: WSI');
                case 'TopHat_mu_3sigma'
                    detection_method_name = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'\mu + 3\sigma: WSI');
                case 'TopHat_mu_3sigma_moderate'
                    detection_method_name = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'\mu + 3\sigma Moderate: WSI');
                case 'TopHat_mu_3sigma_strong'
                    detection_method_name = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'\mu + 3\sigma Strong: WSI');
                case 'TopHat_rosin_non_zero'
                    detection_method_name = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'Rosin Non Zero: WSI');
                    
                case 'TopHat_mu_3sigma_moderate_HE_G3'
                    detection_method_name = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'\mu + 3\sigma Moderate: HE G3');
                case 'TopHat_mu_3sigma_strong_HE_G3'
                    detection_method_name = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'\mu + 3\sigma Strong: HE G3');
                case 'TopHat_rosin_non_zero_HE_G3'
                    detection_method_name = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'Rosin Non Zero: HE G3');
                case 'TopHat_moments_HE_G3'
                    detection_method_name = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'Moments: HE G3');
                case 'TopHat_moments_tri_first_non_zero_HE_G3'
                    detection_method_name = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'Moments Tri First Non Zero: HE G3');
                case 'TopHat_mu_3sigma_HE_G3'
                    detection_method_name = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'\mu + 3\sigma: HE G3');
                case 'Manual_GMM_HE_G3'
                    detection_method_name = 'Original QPTIFF and Manual GMM: HE G3';
                    
                    
                case 'TopHat_mu_3sigma_moderate_HE_G4'
                    detection_method_name = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'\mu + 3\sigma Moderate: HE G4');
                case 'TopHat_mu_3sigma_strong_HE_G4'
                    detection_method_name = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'\mu + 3\sigma Strong: HE G4');
                case 'TopHat_rosin_non_zero_HE_G4'
                    detection_method_name = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'Rosin Non Zero: HE G4');
                case 'TopHat_moments_HE_G4'
                    detection_method_name = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'Moments: HE G4');
                case 'TopHat_moments_tri_first_non_zero_HE_G4'
                    detection_method_name = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'Moments Tri First Non Zero: HE G4');
                case 'TopHat_mu_3sigma_HE_G4'
                    detection_method_name = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'\mu + 3\sigma: HE G4');
                case 'Manual_GMM_HE_G4'
                    detection_method_name = 'Original QPTIFF and Manual GMM: HE G4';
                    
                case 'TopHat_mu_3sigma_moderate_HE_G5'
                    detection_method_name = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'\mu + 3\sigma Moderate: HE G5');
                case 'TopHat_mu_3sigma_strong_HE_G5'
                    detection_method_name = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'\mu + 3\sigma Strong: HE G5');
                case 'TopHat_rosin_non_zero_HE_G5'
                    detection_method_name = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'Rosin Non Zero: HE G5');
                case 'TopHat_moments_HE_G5'
                    detection_method_name = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'Moments: HE G5');
                case 'TopHat_moments_tri_first_non_zero_HE_G5'
                    detection_method_name = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'Moments Tri First Non Zero: HE G5');
                case 'TopHat_mu_3sigma_HE_G5'
                    detection_method_name = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'\mu + 3\sigma: HE G5');
                case 'Manual_GMM_HE_G5'
                    detection_method_name = 'Original QPTIFF and Manual GMM: HE G5';
                    
                case 'TopHat_mu_3sigma_moderate_HE_Stroma'
                    detection_method_name = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'\mu + 3\sigma Moderate: HE Stroma');
                case 'TopHat_mu_3sigma_strong_HE_Stroma'
                    detection_method_name = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'\mu + 3\sigma Strong: HE Stroma');
                case 'TopHat_rosin_non_zero_HE_Stroma'
                    detection_method_name = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'Rosin Non Zero: HE Stroma');
                case 'TopHat_moments_HE_Stroma'
                    detection_method_name = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'Moments: HE Stroma');
                case 'TopHat_moments_tri_first_non_zero_HE_Stroma'
                    detection_method_name = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'Moments Tri First Non Zero: HE Stroma');
                case 'TopHat_mu_3sigma_HE_Stroma'
                    detection_method_name = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'\mu + 3\sigma: HE Stroma');
                case 'Manual_GMM_HE_Stroma'
                    detection_method_name = 'Original QPTIFF and Manual GMM: HE Stroma';
                    
                case 'TopHat_mu_3sigma_moderate_HE_Normal'
                    detection_method_name = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'\mu + 3\sigma Moderate: HE Normal');
                case 'TopHat_mu_3sigma_strong_HE_Normal'
                    detection_method_name = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'\mu + 3\sigma Strong: HE Normal');
                case 'TopHat_rosin_non_zero_HE_Normal'
                    detection_method_name = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'Rosin Non Zero: HE Normal');
                case 'TopHat_moments_HE_Normal'
                    detection_method_name = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'Moments: HE Normal');
                case 'TopHat_moments_tri_first_non_zero_HE_Normal'
                    detection_method_name = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'Moments Tri First Non Zero: HE Normal');
                case 'TopHat_mu_3sigma_HE_Normal'
                    detection_method_name = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'\mu + 3\sigma: HE Normal');
                case 'Manual_GMM_HE_Normal'
                    detection_method_name = 'Original QPTIFF and Manual GMM: HE Normal';
            end
            
            
            
            folder_list= dir(path);
            for folder_index = 3:length(folder_list)
                folder_name = strcat(path,filesep, folder_list(folder_index).name,filesep);
                if(isfolder(folder_name))
                    csv_list= dir(folder_name);
                    for csv_index = 3:length(csv_list)
                        if(contains(csv_list(csv_index).name,'.csv'))
                            csv_name = strcat(folder_name,filesep, csv_list(csv_index).name);
                            fprintf('Reading file:%s\n',csv_name);
                            pvalue_phenotype_table = readtable(csv_name,'PreserveVariableNames',true);
                            [unit,phen_list,p_list,N_class_1,Mean_class_1,Standard_Deviation_class_1,Standard_Error_class_1,N_class_2,Mean_class_2,Standard_Deviation_class_2,Standard_Error_class_2, class_name_1, class_name_2] =parse_barplot_ttest(pvalue_phenotype_table);
                            for phen_index = 1:length(phen_list)
                                row_time{1} = csv_name; %csv_list(csv_index).name;
                                row_time{2} = detection_method_name;
                                row_time{3} = phen_list(phen_index);
                                row_time{4} = unit;
                                row_time{5} = strcat(class_name_1,'_',class_name_2);
                                row_time{6} = class_name_1;
                                row_time{7} = class_name_2;
                                row_time{8} = N_class_1(phen_index);
                                row_time{9} = Mean_class_1(phen_index);
                                row_time{10} = Standard_Deviation_class_1(phen_index);
                                row_time{11} = Standard_Error_class_1(phen_index);
                                row_time{12} = N_class_2(phen_index);
                                row_time{13} = Mean_class_2(phen_index);
                                row_time{14} = Standard_Deviation_class_2(phen_index);
                                row_time{15} = Standard_Error_class_2(phen_index);
                                row_time{16} = p_list(phen_index);
                                
                                temp_table = cell2table(row_time,'VariableNames',table_header_names);
                                consolidated_statistics_table = [consolidated_statistics_table;temp_table];
                                clear temp_table row_time
                                consolidated_statistics_table =sortrows(consolidated_statistics_table,"Pair",'ascend');
                                writetable(consolidated_statistics_table, output_csv_file_name_consolidated_individual_list);
                            end
                        end
                    end
                end
            end
            consolidated_statistics_table =sortrows(consolidated_statistics_table,"Pair",'ascend');
            writetable(consolidated_statistics_table, output_csv_file_name_consolidated_individual_list);
        end
        consolidated_statistics_table =sortrows(consolidated_statistics_table,"Pair",'ascend');
        writetable(consolidated_statistics_table, output_csv_file_name_consolidated_individual_list);
    end
    consolidated_statistics_table =sortrows(consolidated_statistics_table,"Pair",'ascend');
    writetable(consolidated_statistics_table, output_csv_file_name_consolidated_individual_list);
else
    consolidated_statistics_table = readtable(output_csv_file_name_consolidated_individual_list,'PreserveVariableNames',true);
end
parse_phenotype_information(consolidated_statistics_table,in_path);
close all;
tEnd = toc(tStart);
fprintf('Done. Time taken (hh:mm::ss) %s.\n', convert_tic_to_time(tEnd));