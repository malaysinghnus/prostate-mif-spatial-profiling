%Script  to convert global tissue mask dat to json format to be read by
%qupath for nuclei/cell segmentation . 
% xxx_boundary_data.mat :--> xxx_boundary_data_qupath.json
% Need to run run_to_combine_qupath_output_and_save_channel_vector() after this for qupath feature computation.

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

clear all;clc;close all

tStart = tic;
kit_name = 'Multiplex';
folder_path = 'E:\codes\Multiplex_Ultivue\global_nuclei_mask\';

ImageType= 'Multiplex';
MagnificationIndex =1;
path_list = dir(folder_path);
index_list = sort([181,188,581,65,156,152,109,90,219]);
% index_list = sort([219]);
for i=index_list%3:length(path_list)
    
    if(contains(path_list(i).name,'boundary_data.mat'))
        tStart_iter = tic;
        fprintf('Processing  %s \n', path_list(i).name);
        
        input_mat_file_name = [path_list(i).folder filesep path_list(i).name];
        load(input_mat_file_name);
        output_json_file_name = [input_mat_file_name(1:end-18) '_boundary_data_qupath.json'];
        
        for k = 1:length(boundary_data)            
            Qupath{k}    =  struct('name',strcat('ROI ',num2str(k)),    'vertices', [boundary_data{k}(:,2),boundary_data{k}(:,1)]);            
        end
        
        txt_1=savejson('QupathData',Qupath);
        % txt_2=savejson('QupathData',Qupath,'ArrayIndent',0,'FloatFormat','\t%.5g');
        dlmwrite(output_json_file_name,txt_1,'delimiter','');
        
        tEnd_iter = toc(tStart_iter);
        fprintf('Done for one image in done in %d hours %d minutes and %2.2f seconds for slides in %s \n', floor(tEnd_iter/3600),floor(rem(tEnd_iter,3600)/60), rem(tEnd_iter,60),folder_path);
    end    
end

tEnd = toc(tStart);
fprintf('Boundary data generation and saving done in %d hours %d minutes and %2.2f seconds for slides in %s \n', floor(tEnd/3600),floor(rem(tEnd,3600)/60), rem(tEnd,60),folder_path);