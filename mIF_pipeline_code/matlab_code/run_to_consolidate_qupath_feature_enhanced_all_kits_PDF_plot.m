%Script to consolidate and plot qupath  PDF features after computing features into
%individual mat files inside WSI
%Steps:
%1) Read the Mat file in the individual slide mat file.
%2) Read the qupath PDF feature.
%3) Consolidate and Plot
% Uses parse_feature_pdf()

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020


% clear all;clc;close all;

tStart = tic;

folder_path = 'D:\codes\Multiplex_Ultivue\global_nuclei_mask_Nov_2019\';

path_list = dir(folder_path);



%Define mean, median, PDF based metric

mat_suffix='_qupath_feature_enhanced_20200602.mat'; %20200602 data

root_folder ='D:\codes\Multiplex_Ultivue\';

for index=3:length(path_list)
    
    tStart_iter = tic;
    
    infolder = strcat(path_list(index).folder,filesep,path_list(index).name);
    if(isfolder(infolder))
        clear qupath_feature  qptiff_name  nuclei_information;
        fprintf('In Folder :  %s  i=%d\n', infolder,index);
        
        if(contains(infolder,'PDL1'))
            kit_name = 'pd-l1';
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
                parse_feature_pdf(nuclei_information,qupath_feature_enhanced,path_to_qptiff,kit_name,path_list(index).name);
            else
                fprintf('Does not exist---- %s \n', output_mat_file_name);
            end
        end
        
        if(contains(infolder,'PD1'))
            kit_name = 'pd1';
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
                parse_feature_pdf(nuclei_information,qupath_feature_enhanced,path_to_qptiff,kit_name,path_list(index).name);
                
            else
                fprintf('Does not exist---- %s \n', output_mat_file_name);
            end
        end
        
        
        if(contains(infolder,'Tact'))
            kit_name = 'tact';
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
                parse_feature_pdf(nuclei_information,qupath_feature_enhanced,path_to_qptiff,kit_name,path_list(index).name);
            else
                fprintf('Does not exist---- %s \n', output_mat_file_name);
            end
        end
    end
    tEnd_iter = toc(tStart_iter);
    
    fprintf('\nQupath feature PDF plots done for one image %d hours %d minutes and %2.2f seconds for slides.\n', floor(tEnd_iter/3600),floor(rem(tEnd_iter,3600)/60), rem(tEnd_iter,60));
    
end
tEnd = toc(tStart);

fprintf('\nQupath feature PDF plots done for all images %d hours %d minutes and %2.2f seconds for slides.\n', floor(tEnd/3600),floor(rem(tEnd,3600)/60), rem(tEnd,60));
