%Script to consolidate qupath quantification 
%Steps:
%1) Read the Mat file in the individual slide mat file.
%2) Read the qupath feature.
%3) Consolidate to one CSV and MAT files.


% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020
clear all;clc;close all

tStart = tic;

folder_path = 'E:\codes\Multiplex_Ultivue\global_nuclei_mask\';

path_list = dir(folder_path);
PDL1_names=["biopsy_resection_number","qptiff_name","kit_name", "PDL1_nuclei_count","PDL1_total_tissue_area_in_pixel","PDL1_total_tissue_area_in_mm",...
    "PDL1_DAPI_mean_vector_mean","PDL1_DAPI_mean_vector_std","PDL1_DAPI_mean_vector_std_err",...
    "PDL1_panCK_SOX10_mean_vector_mean","PDL1_panCK_SOX10_mean_vector_std","PDL1_panCK_SOX10_mean_vector_std_err"];
PDL1_phenotype_table = cell2table(cell(0,12), 'VariableNames', PDL1_names);

PD1_names=["biopsy_resection_number","qptiff_name","kit_name", "PD1_nuclei_count","PD1_total_tissue_area_in_pixel","PD1_total_tissue_area_in_mm",...
    "PD1_DAPI_mean_vector_mean","PD1_DAPI_mean_vector_std","PD1_DAPI_mean_vector_std_err",...
    "PD1_CD3_mean_vector_mean","PD1_CD3_mean_vector_std","PD1_CD3_mean_vector_std_err",...    
    "PD1_panCK_SOX10_mean_vector_mean","PD1_panCK_SOX10_mean_vector_std","PD1_panCK_SOX10_mean_vector_std_err"];
PD1_phenotype_table = cell2table(cell(0,15), 'VariableNames', PD1_names);


Tact_names=["biopsy_resection_number","qptiff_name","kit_name", "Tact_nuclei_count","Tact_total_tissue_area_in_pixel","Tact_total_tissue_area_in_mm",...
    "Tact_DAPI_mean_vector_mean","Tact_DAPI_mean_vector_std","Tact_DAPI_mean_vector_std_err",...
    "Tact_CD3_mean_vector_mean","Tact_CD3_mean_vector_std","Tact_CD3_mean_vector_std_err",...    
    "Tact_panCK_SOX10_mean_vector_mean","Tact_panCK_SOX10_mean_vector_std","Tact_panCK_SOX10_mean_vector_std_err"];
Tact_phenotype_table = cell2table(cell(0,15), 'VariableNames', Tact_names);


index_list_3_4_and_4_3 =unique([12:20,39:47,75:81,81:92,120:129,156:164,183:191,192:201,237:245,30:38,48:56,66:74,102:110,111:119,129:146,165:173,201:209,228:236]);

mat_prefix = '_qupath_nuclei_information_feature.mat';
%We have done for i=1 to 134. %
for i=3:263%index_list_3_4_and_4_3%3:254%length(path_list)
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
            output_mat_file_name = [path_to_qptiff path_list(i).name mat_prefix]; 
            
            if(isfile(output_mat_file_name))
                load(output_mat_file_name, 'nuclei_information','qptiff_name','kit_name');
                
                row_PDL1{1} = path_list(i).name;
                row_PDL1{2} = qptiff_name;
                row_PDL1{3}= nuclei_information.kit_name;
                row_PDL1{4}= nuclei_information.nuclei_count;
                row_PDL1{5}= nuclei_information.total_tissue_area_in_pixel;
                row_PDL1{6}= nuclei_information.total_tissue_area_in_mm;
                counter =7;
                
                for channel_index= nuclei_information.channel_index_list
                    row_PDL1{counter} =        nuclei_information.mean_vector_mean{channel_index} ;
                    row_PDL1{counter+1} =  nuclei_information.mean_vector_std{channel_index} ;
                    row_PDL1{counter+2} = nuclei_information.mean_vector_std_err{channel_index} ;
                    counter =counter+3;
                end
                
                
    
    
%                 for j= 1:length(qupath_feature)
%                     row_PDL1{j+3}= qupath_feature(j);
%                 end
%                 
                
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
            output_mat_file_name = [path_to_qptiff path_list(i).name mat_prefix]; 
            
            if(isfile(output_mat_file_name))
                
                load(output_mat_file_name, 'nuclei_information','qptiff_name','kit_name');
                
                row_PD1{1} = path_list(i).name;
                row_PD1{2} = qptiff_name;
                   row_PD1{3}= nuclei_information.kit_name;
                row_PD1{4}= nuclei_information.nuclei_count;
                row_PD1{5}= nuclei_information.total_tissue_area_in_pixel;
                row_PD1{6}= nuclei_information.total_tissue_area_in_mm;
                counter =7;
                
                for channel_index= nuclei_information.channel_index_list
                    row_PD1{counter} =        nuclei_information.mean_vector_mean{channel_index} ;
                    row_PD1{counter+1} =  nuclei_information.mean_vector_std{channel_index} ;
                    row_PD1{counter+2} = nuclei_information.mean_vector_std_err{channel_index} ;
                    counter =counter+3;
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
            
            output_mat_file_name = [path_to_qptiff path_list(i).name mat_prefix]; 
            if(isfile(output_mat_file_name))
                load(output_mat_file_name, 'nuclei_information','qptiff_name','kit_name');
                
                row_Tact{1} = path_list(i).name;
                row_Tact{2} = qptiff_name;
                      row_Tact{3}= nuclei_information.kit_name;
                row_Tact{4}= nuclei_information.nuclei_count;
                row_Tact{5}= nuclei_information.total_tissue_area_in_pixel;
                row_Tact{6}= nuclei_information.total_tissue_area_in_mm;
                counter =7;
                
                for channel_index= nuclei_information.channel_index_list
                    row_Tact{counter} =        nuclei_information.mean_vector_mean{channel_index} ;
                    row_Tact{counter+1} =  nuclei_information.mean_vector_std{channel_index} ;
                    row_Tact{counter+2} = nuclei_information.mean_vector_std_err{channel_index} ;
                    counter =counter+3;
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
output_csv_file_name ='E:\codes\Multiplex_Ultivue\Prostate_PDL1_July_2019\PDL1_qupath_quantification_20191118.csv'; %20191118 data
writetable(PDL1_phenotype_table, output_csv_file_name);


output_mat_file_name = 'E:\codes\Multiplex_Ultivue\Prostate_PDL1_July_2019\PDL1_qupath_quantification_20191118.mat'; %20191118 data
save(output_mat_file_name, 'PDL1_phenotype_table','qptiff_folder_path','-v7.3');


PD1_phenotype_table=sortrows(PD1_phenotype_table,'biopsy_resection_number','ascend');
output_csv_file_name ='E:\codes\Multiplex_Ultivue\Prostate_PD1_July_2019\PD1_qupath_quantification_20191118.csv'; %20191118 data
writetable(PD1_phenotype_table, output_csv_file_name);

output_mat_file_name = 'E:\codes\Multiplex_Ultivue\Prostate_PD1_July_2019\PD1_qupath_quantification_20191118.mat'; %20191118 data
save(output_mat_file_name, 'PD1_phenotype_table','qptiff_folder_path','-v7.3');

Tact_phenotype_table=sortrows(Tact_phenotype_table,'biopsy_resection_number','ascend');
output_csv_file_name ='E:\codes\Multiplex_Ultivue\Prostate_Tact_July_2019\Tact_qupath_quantification_20191118.csv'; %20191118 data
writetable(Tact_phenotype_table, output_csv_file_name);


output_mat_file_name = 'E:\codes\Multiplex_Ultivue\Prostate_Tact_July_2019\Tact_qupath_quantification_20191118.mat'; %20191118 data
save(output_mat_file_name, 'Tact_phenotype_table','qptiff_folder_path','-v7.3');



tEnd = toc(tStart);

fprintf('Qupath feature consolidation done for all images %d hours %d minutes and %2.2f seconds for slides.\n', floor(tEnd/3600),floor(rem(tEnd,3600)/60), rem(tEnd,60));

% end