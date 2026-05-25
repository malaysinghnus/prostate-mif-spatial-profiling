%Function to parse the input pvalue table and plot bar-plots/line-plots
%INPUT:
%input_folder: Path to csv files folder_name
%folder_name:folder_name

%OUTPUT
%All pvalues plots are saved in grading pair folders  according to class name pairs

%This script just cleans the plot andmay not be needed  unless we change
%plot design 

% plot design is defined in plot_pvalue_based_graph()

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function  parse_csv_and_clean_t_test_pvalue_plot(input_folder,folder_name)

    full_path=strcat(input_folder,filesep,folder_name);
    path_list = dir(full_path);
    for folder_index=1:length(path_list)
        folder_root= strcat(full_path,filesep,path_list(folder_index).name,filesep);
        if(contains(folder_root,'_vs_'))
            tStart_clean= tic;
            fprintf('Cleaning plots in\n%s\n..\n',folder_root)
            output_mat_file_list  = dir(folder_root);
            for index=1:length(output_mat_file_list)
                if(contains(output_mat_file_list(index).name,'.mat'))
                    output_mat_file_name=strcat(folder_root,output_mat_file_list(index).name);
                    load(output_mat_file_name, 'Phenotype_p_value_table','folder_root','class_filename_1','class_filename_2','kit_name');
                    output_pvalue_plot_file_name =strcat(folder_root,'\Plot_phenotype_p_value_', kit_name,'_',class_filename_1,'_vs_',class_filename_2);
                    output_pvalue_plot_file_name=strrep(output_pvalue_plot_file_name,'__','_');
                    %Plot the p-value based signature plot:
                    %Mean and std error based barplot
                    plot_pvalue_based_graph (Phenotype_p_value_table,output_pvalue_plot_file_name);
                end
            end
            tEnd_clean = toc(tStart_clean);
            fprintf('\nCleaning done in %d hours %d minutes and %2.2f seconds\n', floor(tEnd_clean/3600),floor(rem(tEnd_clean,3600)/60), rem(tEnd_clean,60));
        end
    end
end
