%Function  compute all exhaustive phenotypes using given nuclei
%measurements and threshold list

%INPUT
%nuclei_Measurements: all channel mean cell intensity
%threshold_list: channel wise threshold.

%OUTPUT
% phenotype_index: phenotype id for all 30 phenotypes

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2021
function phenotype_index = compute_all_phenotype_id(nuclei_Measurements,threshold_list,phenotype_name)

    channel_data_2 = [nuclei_Measurements{2}.MeanIntensity];
    channel_data_3 = [nuclei_Measurements{3}.MeanIntensity];
    channel_data_4 = [nuclei_Measurements{4}.MeanIntensity];
    channel_data_5 = [nuclei_Measurements{5}.MeanIntensity];

    %     nuclei_count = length(channel_data_2);
    
%     idx_inclusive = uint8(zeros(nuclei_count,1));  %Default is all cells are not assigned
%     idx_exclusive = uint8(zeros(nuclei_count,1));  %Default is all cells are not assigned

%     phenotype_index_list = [1:30];


%     phenotype_count = length(phenotype_index_list);



    index_vector_automated{1} = channel_data_2 >threshold_list(2);
    index_vector_automated{2} = channel_data_3 >threshold_list(3);
    index_vector_automated{3} = channel_data_4 >threshold_list(4);
    index_vector_automated{4} = channel_data_5 >threshold_list(5);


    %Define phenotypes in binary
    %Inclusive single +ve
    phenotype_index{1} = index_vector_automated{1};
    phenotype_index{2} = index_vector_automated{2};
    phenotype_index{3} = index_vector_automated{3};
    phenotype_index{4} = index_vector_automated{4};

    %Inclusive double +ve
    phenotype_index{5} = and(index_vector_automated{1},index_vector_automated{2});
    phenotype_index{6} = and(index_vector_automated{1},index_vector_automated{3});
    phenotype_index{7} = and(index_vector_automated{1},index_vector_automated{4});
    phenotype_index{8} = and(index_vector_automated{2},index_vector_automated{3});
    phenotype_index{9} = and(index_vector_automated{2},index_vector_automated{4});
    phenotype_index{10} = and(index_vector_automated{3},index_vector_automated{4});

    %Inclusive triple +ve
    phenotype_index{11} = and(phenotype_index{5},index_vector_automated{3});
    phenotype_index{12} = and(phenotype_index{5},index_vector_automated{4});
    phenotype_index{13} = and(phenotype_index{8},index_vector_automated{4});
    phenotype_index{14} = and(phenotype_index{6},index_vector_automated{4});

    %Quadrauple +ve
    phenotype_index{15} = and(phenotype_index{5},phenotype_index{10});

    %Exclusive single +ve
    phenotype_index{16} = and(phenotype_index{1},~(or(index_vector_automated{2},or(index_vector_automated{3},index_vector_automated{4}))));
    phenotype_index{17} = and(phenotype_index{2},~(or(index_vector_automated{1},or(index_vector_automated{3},index_vector_automated{4}))));
    phenotype_index{18} = and(phenotype_index{3},~(or(index_vector_automated{1},or(index_vector_automated{2},index_vector_automated{4}))));
    phenotype_index{19} = and(phenotype_index{4},~(or(index_vector_automated{1},or(index_vector_automated{2},index_vector_automated{3}))));

    %Exclusive double +ve
    phenotype_index{20} = and(phenotype_index{5},~(or(index_vector_automated{3},index_vector_automated{4})));
    phenotype_index{21} = and(phenotype_index{6},~(or(index_vector_automated{2},index_vector_automated{4})));
    phenotype_index{22} = and(phenotype_index{7},~(or(index_vector_automated{2},index_vector_automated{3})));
    phenotype_index{23} = and(phenotype_index{8},~(or(index_vector_automated{1},index_vector_automated{4})));
    phenotype_index{24} = and(phenotype_index{9},~(or(index_vector_automated{1},index_vector_automated{3})));
    phenotype_index{25} = and(phenotype_index{10},~(or(index_vector_automated{1},index_vector_automated{2})));

    %Exclusive triple +ve
    phenotype_index{26} = and(phenotype_index{11},~(index_vector_automated{4}));
    phenotype_index{27} = and(phenotype_index{12},~(index_vector_automated{3}));
    phenotype_index{28} = and(phenotype_index{13},~(index_vector_automated{1}));
    phenotype_index{29} = and(phenotype_index{14},~(index_vector_automated{2}));

    %All negative cells
    phenotype_index{30} = and(true(size(index_vector_automated{1})),~(or(index_vector_automated{1},(or(index_vector_automated{2},or(index_vector_automated{3},index_vector_automated{4}))))));

% 
%     phenotype_count_index =zeros(length(phenotype_index),1);
%     for phenotype_iterator=1:length(phenotype_index)
%         phenotype_count_index(phenotype_iterator) =sum(phenotype_index{phenotype_iterator});
%     end
%     phenotype_count_index =phenotype_count_index';
% 
% 
% 
%     qupath_feature_enhanced = phenotype_count_index;
% 
%     %
%     %
%     % %     non_ultivue_count = nuclei_count;
%     %
%     %
%     %     for spatial_phenotype_index_i =1:phenotype_count
%     %         legend_char{spatial_phenotype_index_i} = 'Not_assigned';
%     %     end
% 
%     %     nf = java.text.DecimalFormat;
%     for phenotype_index_i =1:phenotype_count
%         phenotype_i_centroid_count = qupath_feature_enhanced(phenotype_index_list(phenotype_index_i));
%         if(phenotype_i_centroid_count >0)
%             if(phenotype_index_i>15)            
%                 idx_exclusive(phenotype_index{phenotype_index_list(phenotype_index_i)}) =phenotype_index_i ;
%             else
%                 idx_inclusive(phenotype_index{phenotype_index_list(phenotype_index_i)}) =phenotype_index_i ;
%             end
%             %             str_count = char(nf.format(phenotype_i_centroid_count));
%             %
%             %             legend_char{spatial_phenotype_index_i} =   strcat(strrep(phenotype_name{phenotype_index_list(spatial_phenotype_index_i)},'_',' '),...
%             %                 ', Count=',str_count,...
%             %                 '; %age=',num2str((100*phenotype_i_centroid_count/nuclei_count),'%2.2f'));
%         end
%     end
    %
    %     %check for phenotypes with no detection. update the colormap and
    %     %legend accordingly.
    %     legend_index=1;
    %
    %     for spatial_phenotype_index_i =1:phenotype_count
    %         if(~contains(legend_char{spatial_phenotype_index_i},'Not_assigned'))
    %             legend_char_updated{legend_index} = char(legend_char{spatial_phenotype_index_i});
    %             legend_index = legend_index+1;
    %         end
    %     end
    %     legend_char = legend_char_updated;
    %
    %     legend_char = legend_char';
%     if(~min(idx_inclusive(:)))
%         error('Phenotype not computed correctly. Each cell should have assigned phenotype. First Phenotype to identify the kit: %s\n',phenotype_name{1});
%     end
%     clear ultivue_color_map_updated legend_char_updated legend_index


end
