%Function to plot ultivue detection from saved detection files.
%INPUT
% qupath_feature_enhanced: Qupath feature according to manual GMM
% nuclei_information: Parse nuclei information from compute_qupath_feature_enhanced()
% nuclei_Measurements: Nuclei measurements
% threshold_type: Thresholding Method
%OUTPUT
% Scatter plot are saved to location same as original qptiff.

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function plot_qupath_feature_enhanced(qupath_feature_enhanced,nuclei_information,nuclei_Measurements,threshold_type)


    DAPI_centroids = double(cat(1,nuclei_Measurements{1}.Centroid)); %

    switch lower(nuclei_information.kit_name)
        case{'pd-l1','pdl1'}
            kit_name_print = 'PD-L1';

        case{'pd-1','pd1'}
            kit_name_print = 'PD-1';

        case{'t-act','tact'}
            kit_name_print = 'T-act';

    end


    %DAPI plot using phenotype idx
    close all;
    tStart_dapi_fig = tic;

    non_ultivue_count = nuclei_information.nuclei_count;


    for spatial_phenotype_index_i =1:nuclei_information.spatial_phenotype_count+1
        legend_char{spatial_phenotype_index_i} = 'Not_assigned';
    end
    nf = java.text.DecimalFormat;   
    for spatial_phenotype_index_i =1:nuclei_information.spatial_phenotype_count
        phenotype_i_centroid_count = qupath_feature_enhanced(nuclei_information.spatial_phenotype_index_list(spatial_phenotype_index_i));
        if(phenotype_i_centroid_count >0)
            str_count = char(nf.format(phenotype_i_centroid_count));
            legend_char{spatial_phenotype_index_i+1} = strcat(strrep(nuclei_information.phenotype_name{nuclei_information.spatial_phenotype_index_list(spatial_phenotype_index_i)},'_',' '),', Count=',str_count,'; %age=',num2str((100*phenotype_i_centroid_count/nuclei_information.nuclei_count),'%2.2f'));
        end
        non_ultivue_count = non_ultivue_count-phenotype_i_centroid_count;
    end
    if(non_ultivue_count>0)
        str_count = char(nf.format(non_ultivue_count));
        legend_char{1} = strcat('Non Ultivue, Count=',str_count,'; %age=',num2str((100*non_ultivue_count/nuclei_information.nuclei_count),'%2.2f'));
    end
    %     nuclei_information.idx_ultivue=idx_ultivue;
    %plotting ultivue

    [newDefaultColors_gradient,~]=colorGradient([1 0 1 ],[0 0.5 0.5],nuclei_information.spatial_phenotype_count-4);
    ultivue_color_map = [0 0 0 ; 0 1 0 ; 1 1 0 ;1 0 0 ; 0 1 1 ;newDefaultColors_gradient];  % Black, Green, Yellow, Red, Cyan, Magenta to Faint Cyan
    output_fig_file_name = [nuclei_information.path_to_qptiff  nuclei_information.slideID '_plot_ultivue.jpg'];

    %check for phenotypes with no detection. update the colormap and
    %legend accordingly.
    legend_index=1;
    clear ultivue_color_map_updated legend_char_updated
    for spatial_phenotype_index_i =1:nuclei_information.spatial_phenotype_count+1
        if(~contains(legend_char{spatial_phenotype_index_i},'Not_assigned'))
            legend_char_updated{legend_index} = char(legend_char{spatial_phenotype_index_i});
            ultivue_color_map_updated(legend_index,:) = ultivue_color_map(spatial_phenotype_index_i,:);
            legend_index = legend_index+1;

            %     else
            %         fprintf('Dont use %d\n',spatial_phenotype_index_i);
            %         ultivue_color_map(spatial_phenotype_index_i,:)
        end
    end
    legend_char = legend_char_updated;
    ultivue_color_map=ultivue_color_map_updated;
    clear ultivue_color_map_updated legend_char_updated legend_index

    %define the inclusive information
    inclusive_spatial_phenotype_index_list = [1:15,30];
    inclusive_spatial_phenotype_count = length(inclusive_spatial_phenotype_index_list);
    
    for inclusive_spatial_phenotype_index_i =1:inclusive_spatial_phenotype_count
        inclusive_legend_char{inclusive_spatial_phenotype_index_i} = 'Not_assigned';
    end
    
    for inclusive_spatial_phenotype_index_i =1:inclusive_spatial_phenotype_count
        phenotype_i_centroid_count = qupath_feature_enhanced(inclusive_spatial_phenotype_index_list(inclusive_spatial_phenotype_index_i));
        if(phenotype_i_centroid_count >0)
            
            str_count = char(nf.format(phenotype_i_centroid_count));
            inclusive_legend_char{inclusive_spatial_phenotype_index_i} = strcat(strrep(nuclei_information.phenotype_name{inclusive_spatial_phenotype_index_list(inclusive_spatial_phenotype_index_i)},'_',' '),', Count=',str_count,'; %age=',num2str((100*phenotype_i_centroid_count/nuclei_information.nuclei_count),'%2.2f'));
        end
        
    end
    
    %check for phenotypes with no detection. update the inclusive_legend accordingly.
    inclusive_legend_index=1;
    clear ultivue_color_map_updated inclusive_legend_char_updated
    for inclusive_spatial_phenotype_index_i =1:inclusive_spatial_phenotype_count
        if(~contains(inclusive_legend_char{inclusive_spatial_phenotype_index_i},'Not_assigned'))
            inclusive_legend_char_updated{inclusive_legend_index} = char(inclusive_legend_char{inclusive_spatial_phenotype_index_i});
            inclusive_legend_index = inclusive_legend_index+1;
        end
    end
    inclusive_legend_char = inclusive_legend_char_updated;
    plot_ultivue_phenotypes(output_fig_file_name,nuclei_information.slideID,DAPI_centroids,nuclei_information.idx_ultivue,ultivue_color_map,nuclei_information.nuclei_count,kit_name_print,legend_char,inclusive_legend_char,threshold_type);


    tEnd_dapi_fig = toc(tStart_dapi_fig);
    fprintf('DAPI Ultivue plot %d hours %d minutes and %2.2f seconds\n', floor(tEnd_dapi_fig/3600),floor(rem(tEnd_dapi_fig,3600)/60), rem(tEnd_dapi_fig,60));


%
end
