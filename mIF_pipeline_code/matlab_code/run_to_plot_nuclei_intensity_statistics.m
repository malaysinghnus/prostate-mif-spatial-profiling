%Script to plot nuclei intensity statistics.
%Uses plot_nuclei_measurements(), plot_nuclei_measurements_threshold(),
%plot_nuclei_measurements_2(), plot_nuclei_measurements_scatter()
% Steps:
%1) Read the Mat file
%2) Use plot_nuclei_measurements(), plot_nuclei_measurements_threshold(), plot_nuclei_measurements_2()
%3) Plot 
% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020
%clear all;clc;close all
clc;close all;

tStart = tic;

folder_path = 'D:\codes\Multiplex_Ultivue\global_nuclei_mask\';
out_folder_path_watershed = 'D:\codes\Multiplex_Ultivue\global_nuclei_mask_watershed';
out_folder_path_combined = 'D:\codes\Multiplex_Ultivue\global_nuclei_mask_combined';

path_list = dir(folder_path);


%We have done for i=1 to 134. %
for i=36:134%length(path_list)
    infolder = strcat(path_list(i).folder,filesep,path_list(i).name);
    if(isfolder(infolder))
        
        tStart_iter = tic;
        
        outfolder = strcat(out_folder_path_watershed,filesep,path_list(i).name);
        outfolder_combined=strcat(out_folder_path_combined,filesep,path_list(i).name);
        
        
        fprintf('In Folder :  %s \n i=%d\n', infolder,i);
        fprintf('Out Watershed Folder :  %s \n',outfolder);
        fprintf('Out Combined Folder :  %s \n',outfolder_combined);
        
        
        
        if(contains(outfolder_combined,'PDL1'))
            kit_name = 'pd-l1';
            qptiff_folder_path ='D:\codes\Multiplex_Ultivue\Prostate_PDL1_July_2019\';
            
        end
        if(contains(outfolder_combined,'PD1'))
            kit_name = 'pd-1';
            qptiff_folder_path ='D:\codes\Multiplex_Ultivue\Prostate_PD1_July_2019\';
        end
        
        if(contains(outfolder_combined,'Tact'))
            kit_name = 't-act';
            qptiff_folder_path ='D:\codes\Multiplex_Ultivue\Prostate_Tact_July_2019\';
        end
        %
        
        path_to_qptiff = strcat(qptiff_folder_path, path_list(i).name,filesep);
        slideID = path_list(i).name;
        output_mat_file_name = [path_to_qptiff path_list(i).name '_nuclei_measurements.mat'];
        
        fprintf('Reading  %s \n',output_mat_file_name);
        
        load(output_mat_file_name);
%         fprintf('Loaded variables %s \n',output_mat_file_name);
%         whos;
             fprintf('Loaded mat file data  i=%d \n',i);

        %plot_nuclei_measurements_scatter(path_to_qptiff,path_list(i).name, nuclei_Measurements,channel_names);
        plot_nuclei_measurements_threshold(path_to_qptiff,path_list(i).name, nuclei_Measurements,channel_names);
%         plot_nuclei_measurements_2(path_to_qptiff,path_list(i).name, nuclei_Measurements,channel_names);
        
        
        tEnd_iter_full = toc(tStart_iter);
        fprintf('Time taken for one image is %d hours %d minutes and %2.2f seconds for slides in %s \n', floor(tEnd_iter_full/3600),floor(rem(tEnd_iter_full,3600)/60), rem(tEnd_iter_full,60),qptiff_name);
        %         end
    end
end

tEnd = toc(tStart);
fprintf('Watershed and combination done for all images %d hours %d minutes and %2.2f seconds for slides.\n', floor(tEnd/3600),floor(rem(tEnd,3600)/60), rem(tEnd,60));