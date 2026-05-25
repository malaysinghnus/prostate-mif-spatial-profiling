%Function to plot spatial feature map
%INPUT
% slideID: Slide ID
% path_to_qptiff: Path to QPTIFF file
% kit_name: Name of kit
% qupath_feature_enhanced: Qupath feature
% nuclei_information: Nuclei informatin for this QPTIFF File

%OUTPUT
%Plot are saved to disk according to path_to_qptiff

%This code is not used 

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function plot_spatial_feature_map(slideID,path_to_qptiff,kit_name,qupath_feature_enhanced,nuclei_information)

    fprintf('slideID: %s\n',slideID);
    fprintf('Path to qptiff: %s\n',path_to_qptiff);
    fprintf('Kit: %s\n',kit_name);
    fprintf('#Spatial Features: %d\n',nuclei_information.spatial_phenotype_count);
    
    
    for spatial_index = 1:nuclei_information.spatial_phenotype_count
        
        map_input=  nuclei_information.spatial_field_map{spatial_index};
        map_1 = imgaussfilt(map_input,0.1);
        [Ly,Lx]=size(map_1);
        fprintf('Lx: %d, Ly: %d\n',Lx,Ly);
        
        
        phenotype_index = nuclei_information.spatial_phenotype_index_list(spatial_index);
        phenotype_name  = cell2mat(nuclei_information.spatial_phenotype_name_list(spatial_index));
        phenotype_count = qupath_feature_enhanced(phenotype_index);
        
        map_1_low_res = imresize(imadjust(mat2gray(map_1)),0.25);
        
        [Ly_low_res,Lx_low_res]=size(map_1_low_res);
        
        
        
        fig_spatial=figure(1);
        
        
        imagesc(imadjust(map_1_low_res));
        %     imshow(map_1_low_res);
        
        fprintf('SlideID= %s\nPhenotype Name: %s\nPhenotype Count: %d\n',slideID, phenotype_name,phenotype_count);
        fprintf('Low res spatial map 1, Lx=%d,Ly=%d',Lx_low_res,Ly_low_res);
        
        title(strcat('SlideID:',strrep(slideID,'_','-'),', Index:',num2str(spatial_index,'%d')));
        
        
        colorbar;
        colormap('jet');
        
        suffix = strcat('Spatial_feature_map_',slideID,'_',phenotype_name);
        
%         saveas(fig_spatial, strcat(path_to_qptiff,suffix,'.fig'));
        print(fig_spatial, '-djpeg',strcat(path_to_qptiff,suffix,'.jpg'), '-r400');
        
        close all;
        
    end
    
    
    
    
    


end
