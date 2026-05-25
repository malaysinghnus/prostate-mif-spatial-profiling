%Script to consolidate initial set of qupath features from WSI
%Steps:
%1) Read the Mat file in the individual slide mat file.
%2) Read the qupath feature.
%3) Consolidate to one CSV and MAT files.

% All rights reserved, Malay Singh, A*STAR, IMCB-CBA 2019
%Most likely will not be used


clear all;clc;close all

tStart = tic;

folder_path = 'E:\codes\Multiplex_Ultivue\global_nuclei_mask\';

path_list = dir(folder_path); 
PDL1_names=["biopsy_resection_number","qptiff_name","kit_name", "PDL1_CD8_Density",...
    "PDL1_CD68_Density","PDL1_PDL1_Density","PDL1_panCK-SOX10_Density",...
    "PDL1_Pro-tumor_Macrophage_Density","PDL1_Immune_Evading_Carcinoma_Density"];
PDL1_phenotype_table = cell2table(cell(0,9), 'VariableNames', PDL1_names);

PD1_names=["biopsy_resection_number","qptiff_name","kit_name", "PD1_CD3_Density",...
    "PD1_CD45RO_Density","PD1_PD1_Density","PD1_panCK-SOX10_Density",...
    "PD1_Memory_T_Cells_Density","PD1_Exhausted_Memory_Cells_Density",...
    "PD1_Exhausted_T_Cells_Density","PD1_Exhausted_Memory_T_Cells_Density"];
PD1_phenotype_table = cell2table(cell(0,11), 'VariableNames', PD1_names);


Tact_names=["biopsy_resection_number","qptiff_name","kit_name",...
    "Tact_CD3_Density","Tact_Granzyme_B_Density","Tact_Ki67_Density",...
    "Tact_panCK-SOX10_Density","Tact_Cytotoxic_T_Cells_Density","Tact_Activated_T_Cells_Density",...
    "Tact_Activated_Cytotoxic_Lymphocytes_Density","Tact_Activated_Cytotoxic_T_Cells_Density","Tact_Proliferative_Tumor_Index_Density"];
Tact_phenotype_table = cell2table(cell(0,12), 'VariableNames', Tact_names);

% 
% mat_suffix='_qupath_feature.mat']; %20191011 data
% mat_suffix= '_qupath_feature_updated.mat']; %20191027 data
mat_suffix='_qupath_feature_updated_20191118.mat'; %20191118 data

%We have done for i=1 to 134. %
for i=3:263%length(path_list)
    infolder = strcat(path_list(i).folder,filesep,path_list(i).name);
    if(isfolder(infolder))
        %
        %         tStart_iter = tic;
        %
        
        
        fprintf('In Folder :  %s  i=%d\n', infolder,i);
        
        
        
        if(contains(infolder,'PDL1'))
            kit_name = 'pd-l1';
            qptiff_folder_path ='E:\codes\Multiplex_Ultivue\Prostate_PDL1_July_2019\';
            
            
            path_to_qptiff = strcat(qptiff_folder_path, path_list(i).name,filesep);
            output_mat_file_name = [path_to_qptiff path_list(i).name mat_suffix]; 
            
            if(isfile(output_mat_file_name))
                load(output_mat_file_name, 'qupath_feature','qptiff_name','kit_name');
                
                row_PDL1{1} = path_list(i).name;
                row_PDL1{2} = qptiff_name;
                row_PDL1{3}= kit_name;
                for j= 1:length(qupath_feature)
                    row_PDL1{j+3}= qupath_feature(j);
                end
                
                
                temp_table =cell2table(row_PDL1,'VariableNames',PDL1_names);
                PDL1_phenotype_table = [PDL1_phenotype_table;temp_table];
            else
                fprintf('Does not exist %s \n', output_mat_file_name);
            end
            
        end
        
        
        
        if(contains(infolder,'PD1'))
            kit_name = 'pd1';
            qptiff_folder_path ='E:\codes\Multiplex_Ultivue\Prostate_PD1_July_2019\';
            
            
            path_to_qptiff = strcat(qptiff_folder_path, path_list(i).name,filesep);
            
            output_mat_file_name = [path_to_qptiff path_list(i).name mat_suffix]; 
            
            if(isfile(output_mat_file_name))
                
                load(output_mat_file_name, 'qupath_feature','qptiff_name','kit_name');
                
                row_PD1{1} = path_list(i).name;
                row_PD1{2} = qptiff_name;
                row_PD1{3}= kit_name;
                for j= 1:length(qupath_feature)
                    row_PD1{j+3}= qupath_feature(j);
                end
                
                
                temp_table =cell2table(row_PD1,'VariableNames',PD1_names);
                PD1_phenotype_table = [PD1_phenotype_table;temp_table];
            else
                fprintf('Does not exist %s \n', output_mat_file_name);
            end
            
            
        end
        
        
        if(contains(infolder,'Tact'))
            kit_name = 'tact';
            qptiff_folder_path ='E:\codes\Multiplex_Ultivue\Prostate_Tact_July_2019\';
            
            path_to_qptiff = strcat(qptiff_folder_path, path_list(i).name,filesep);            
            output_mat_file_name = [path_to_qptiff path_list(i).name mat_suffix]; 
            if(isfile(output_mat_file_name))
                load(output_mat_file_name, 'qupath_feature','qptiff_name','kit_name');
                
                row_Tact{1} = path_list(i).name;
                row_Tact{2} = qptiff_name;
                row_Tact{3}= kit_name;
                for j= 1:length(qupath_feature)                    
                    row_Tact{j+3}= qupath_feature(j);
                end
                
                
                temp_table =cell2table(row_Tact,'VariableNames',Tact_names);
                Tact_phenotype_table = [Tact_phenotype_table;temp_table];
            else
                fprintf('Does not exist %s \n', output_mat_file_name);
            end
            
        end
        %         tEnd_iter_full = toc(tStart_iter);
        %         fprintf('Time taken for one image is %d hours %d minutes and %2.2f seconds for slides in %s \n', floor(tEnd_iter_full/3600),floor(rem(tEnd_iter_full,3600)/60), rem(tEnd_iter_full,60),qptiff_name);
        %
    end
end



PDL1_phenotype_table=sortrows(PDL1_phenotype_table,'biopsy_resection_number','ascend');
% output_csv_file_name ='E:\codes\Multiplex_Ultivue\Prostate_PDL1_July_2019\PDL1_phenotype_table.csv'; %20191011 data
% output_csv_file_name ='E:\codes\Multiplex_Ultivue\Prostate_PDL1_July_2019\PDL1_phenotype_table_updated.csv'; %20191027 data
output_csv_file_name ='E:\codes\Multiplex_Ultivue\Prostate_PDL1_July_2019\PDL1_phenotype_table_updated_20191118.csv'; %20191118 data
writetable(PDL1_phenotype_table, output_csv_file_name);

% output_mat_file_name = 'E:\codes\Multiplex_Ultivue\Prostate_PDL1_July_2019\PDL1_phenotype_table.mat'; %20191011 data
% output_mat_file_name = 'E:\codes\Multiplex_Ultivue\Prostate_PDL1_July_2019\PDL1_phenotype_table_updated.mat'; %20191027 data
output_mat_file_name = 'E:\codes\Multiplex_Ultivue\Prostate_PDL1_July_2019\PDL1_phenotype_table_updated_20191118.mat'; %20191118 data
save(output_mat_file_name, 'PDL1_phenotype_table','qptiff_folder_path','-v7.3');


PD1_phenotype_table=sortrows(PD1_phenotype_table,'biopsy_resection_number','ascend');
% output_csv_file_name ='E:\codes\Multiplex_Ultivue\Prostate_PD1_July_2019\PD1_phenotype_table.csv'; %20191011 data
% output_csv_file_name ='E:\codes\Multiplex_Ultivue\Prostate_PD1_July_2019\PD1_phenotype_table_updated.csv'; %20191027 data
output_csv_file_name ='E:\codes\Multiplex_Ultivue\Prostate_PD1_July_2019\PD1_phenotype_table_updated_20191118.csv'; %20191118 data
writetable(PD1_phenotype_table, output_csv_file_name);

% output_mat_file_name = 'E:\codes\Multiplex_Ultivue\Prostate_PD1_July_2019\PD1_phenotype_table.mat'; %20191011 data
% output_mat_file_name = 'E:\codes\Multiplex_Ultivue\Prostate_PD1_July_2019\PD1_phenotype_table_updated.mat'; %20191027 data
output_mat_file_name = 'E:\codes\Multiplex_Ultivue\Prostate_PD1_July_2019\PD1_phenotype_table_updated_20191118.mat'; %20191118 data
save(output_mat_file_name, 'PD1_phenotype_table','qptiff_folder_path','-v7.3');

Tact_phenotype_table=sortrows(Tact_phenotype_table,'biopsy_resection_number','ascend');
% output_csv_file_name ='E:\codes\Multiplex_Ultivue\Prostate_Tact_July_2019\Tact_phenotype_table.csv'; %20191011 data
% output_csv_file_name ='E:\codes\Multiplex_Ultivue\Prostate_Tact_July_2019\Tact_phenotype_table_updated.csv'; %20191027 data
output_csv_file_name ='E:\codes\Multiplex_Ultivue\Prostate_Tact_July_2019\Tact_phenotype_table_updated_20191118.csv'; %20191118 data
writetable(Tact_phenotype_table, output_csv_file_name);

% output_mat_file_name = 'E:\codes\Multiplex_Ultivue\Prostate_Tact_July_2019\Tact_phenotype_table.mat'; %20191011 data
% output_mat_file_name = 'E:\codes\Multiplex_Ultivue\Prostate_Tact_July_2019\Tact_phenotype_table_updated.mat'; %20191027 data
output_mat_file_name = 'E:\codes\Multiplex_Ultivue\Prostate_Tact_July_2019\Tact_phenotype_table_updated_20191118.mat'; %20191118 data
save(output_mat_file_name, 'Tact_phenotype_table','qptiff_folder_path','-v7.3');



tEnd = toc(tStart);

fprintf('Qupath feature consolidation done for all images %d hours %d minutes and %2.2f seconds for slides.\n', floor(tEnd/3600),floor(rem(tEnd,3600)/60), rem(tEnd,60));

% end