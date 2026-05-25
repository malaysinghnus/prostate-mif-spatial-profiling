% Function to parse and plot PDF feature
% Converts all the mat data to vecotrs for plot
% INPUT
% nuclei_information: Nuclei informatin for this QPTIFF file
% qupath_feature_enhanced: Qupath feature
% qptiff_name: Name of QPTIFF
% kit_name: Name of Kit
% slideID: slide ID
% OUTPUT
%Plots are saved according to path_qptiff.

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function     parse_feature_pdf(nuclei_information,qupath_feature_enhanced,path_to_qptiff,kit_name,slideID)

    output_folder_path = [path_to_qptiff filesep 'output_phenotype_plots'];
    if(~isfolder(output_folder_path))
        mkdir(output_folder_path);
    end

    file_prefix_PDF = [output_folder_path filesep slideID '_phenotype_PDF_mean_intensity_'];
    file_prefix_hist = [output_folder_path filesep slideID '_phenotype_hist_mean_intensity_'];

    
    %Define mean, median, PDF based metric
    global_f_ch_2 = nuclei_information.density{2};
    global_f_ch_3 = nuclei_information.density{3};
    global_f_ch_4 = nuclei_information.density{4};
    global_f_ch_5 = nuclei_information.density{5};

    
    global_h_ch_2 = nuclei_information.histogram{2};
    global_h_ch_3 = nuclei_information.histogram{3};
    global_h_ch_4 = nuclei_information.histogram{4};
    global_h_ch_5 = nuclei_information.histogram{5};
    
    channel_names{1} = strcat(strrep(nuclei_information.channel_names{2},'_',' '),':',32,'[',num2str(nuclei_information.mean_vector_min{2},'%2.2f'),',',num2str(nuclei_information.mean_vector_max{2},'%2.2f'),'], Mode:',32,num2str(nuclei_information.mean_vector_mode{2},'%2.2f'));
    channel_names{2} = strcat(strrep(nuclei_information.channel_names{3},'_',' '),':',32,'[',num2str(nuclei_information.mean_vector_min{3},'%2.2f'),',',num2str(nuclei_information.mean_vector_max{3},'%2.2f'),'], Mode:',32,num2str(nuclei_information.mean_vector_mode{3},'%2.2f'));
    channel_names{3} = strcat(strrep(nuclei_information.channel_names{4},'_',' '),':',32,'[',num2str(nuclei_information.mean_vector_min{4},'%2.2f'),',',num2str(nuclei_information.mean_vector_max{4},'%2.2f'),'], Mode:',32,num2str(nuclei_information.mean_vector_mode{4},'%2.2f'));
    channel_names{4} = strcat(strrep(nuclei_information.channel_names{5},'_',' '),':',32,'[',num2str(nuclei_information.mean_vector_min{5},'%2.2f'),',',num2str(nuclei_information.mean_vector_max{5},'%2.2f'),'], Mode:',32,num2str(nuclei_information.mean_vector_mode{5},'%2.2f'));

    plot_phenotype_distribution(global_f_ch_2,global_f_ch_3,global_f_ch_4,global_f_ch_5,channel_names,file_prefix_PDF,'All_Nuclei',slideID,[0:255],'PDF','Mean Cell Intensity');
    plot_phenotype_distribution(global_h_ch_2,global_h_ch_3,global_h_ch_4,global_h_ch_5,channel_names,file_prefix_hist,'All_Nuclei',slideID,[0:254],'Count','Mean Cell Intensity');

    
    phenotype_name = get_phenotype_name(kit_name);

    for phenotype_iterator= 1:length(nuclei_information.phenotype)
        if(qupath_feature_enhanced(phenotype_iterator)>0)


            channel_names{1} = strcat(strrep(nuclei_information.channel_names{2},'_',' '),':',32,'[',num2str(nuclei_information.phenotype{phenotype_iterator}.mean_vector_min{2},'%2.2f'),',',num2str(nuclei_information.phenotype{phenotype_iterator}.mean_vector_max{2},'%2.2f'),'], Mode:',32,num2str(nuclei_information.phenotype{phenotype_iterator}.mean_vector_mode{2},'%2.2f'));
            channel_names{2} = strcat(strrep(nuclei_information.channel_names{3},'_',' '),':',32,'[',num2str(nuclei_information.phenotype{phenotype_iterator}.mean_vector_min{3},'%2.2f'),',',num2str(nuclei_information.phenotype{phenotype_iterator}.mean_vector_max{3},'%2.2f'),'], Mode:',32,num2str(nuclei_information.phenotype{phenotype_iterator}.mean_vector_mode{3},'%2.2f'));
            channel_names{3} = strcat(strrep(nuclei_information.channel_names{4},'_',' '),':',32,'[',num2str(nuclei_information.phenotype{phenotype_iterator}.mean_vector_min{4},'%2.2f'),',',num2str(nuclei_information.phenotype{phenotype_iterator}.mean_vector_max{4},'%2.2f'),'], Mode:',32,num2str(nuclei_information.phenotype{phenotype_iterator}.mean_vector_mode{4},'%2.2f'));
            channel_names{4} = strcat(strrep(nuclei_information.channel_names{5},'_',' '),':',32,'[',num2str(nuclei_information.phenotype{phenotype_iterator}.mean_vector_min{5},'%2.2f'),',',num2str(nuclei_information.phenotype{phenotype_iterator}.mean_vector_max{5},'%2.2f'),'], Mode:',32,num2str(nuclei_information.phenotype{phenotype_iterator}.mean_vector_mode{5},'%2.2f'));

            phenotype_f_ch_2 = nuclei_information.phenotype{phenotype_iterator}.density{2};
            phenotype_f_ch_3 = nuclei_information.phenotype{phenotype_iterator}.density{3};
            phenotype_f_ch_4 = nuclei_information.phenotype{phenotype_iterator}.density{4};
            phenotype_f_ch_5 = nuclei_information.phenotype{phenotype_iterator}.density{5};


            phenotype_h_ch_2 = nuclei_information.phenotype{phenotype_iterator}.histogram{2};
            phenotype_h_ch_3 = nuclei_information.phenotype{phenotype_iterator}.histogram{3};
            phenotype_h_ch_4 = nuclei_information.phenotype{phenotype_iterator}.histogram{4};
            phenotype_h_ch_5 = nuclei_information.phenotype{phenotype_iterator}.histogram{5};
            
            plot_phenotype_distribution(phenotype_f_ch_2,phenotype_f_ch_3,phenotype_f_ch_4,phenotype_f_ch_5,channel_names,file_prefix_PDF,phenotype_name{phenotype_iterator},slideID,[0:255],'PDF','Mean Cell Intensity');           
            plot_phenotype_distribution(phenotype_h_ch_2,phenotype_h_ch_3,phenotype_h_ch_4,phenotype_h_ch_5,channel_names,file_prefix_hist,phenotype_name{phenotype_iterator},slideID,[0:254],'Count','Mean Cell Intensity');
            clear channel_names;
        end
    end
end
