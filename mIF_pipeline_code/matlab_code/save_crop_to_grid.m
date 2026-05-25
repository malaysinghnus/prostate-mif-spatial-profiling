%Function to save single channel detection pairs for visulization
% INPUT
% output_grid_prefix: Output folder
% slideID: Slide ID

% phen_name: Phenotype Name
% method_name: Detection Method Name
% crop_file_list: List of image  to be saved to grid

% OUTPUT
% Data is saved according to output_folder

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2021
function save_crop_to_grid (slideID,crop_file_list, phen_name, method_name, output_grid_prefix)


    phen_name = strrep(phen_name,'_',' ');
    slideID = strrep(slideID,'_',' ');
    function_params.type='tophat';
    function_params.disk_radius=27;
    function_params.smooth=2;

    switch(method_name)
        case 'manual_gmm'
            method_name_title = 'Manual GMM on Original Image';
        case 'top_hat_27_moments'
            method_name_title = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'Moments');
        case 'top_hat_27_moments_tri_first_non_zero'
            method_name_title = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'Moments Tri First');
        case 'top_hat_27_mu_3sigma'
            method_name_title = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'\mu + 3\sigma');
        case 'top_hat_27_mu_3sigma_moderate'
            method_name_title = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'\mu + 3\sigma Moderate');
        case 'top_hat_27_rosin_non_zero'
            method_name_title = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'Rosin Non Zero');
        case 'top_hat_27_mu_3sigma_strong'
            method_name_title = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'\mu + 3\sigma Strong');
        otherwise
            error('Undefined method name: %s',method_name);
    end
    num_images = length(crop_file_list);
%     n_rows = num_images/5;
    info = imfinfo(crop_file_list(1));
    string_title = {strcat(slideID,':',32, phen_name);strcat(method_name_title,':',32,num2str( info.Height,'%d'),32,'x',32,num2str(info.Width,'%d'),32,' images')};
    
    
    output_plot_name = strcat(output_grid_prefix,'.jpg');
    output_image_name = strcat(output_grid_prefix,'.tif');

    fprintf('SlideID: %s\n', slideID);
    fprintf('Phenotype Name : %s\n', phen_name);
    fprintf('Method Name: %s\n', method_name_title);
    fprintf('Saving to:\n%s and \n%s\n', output_plot_name, output_image_name);
    fprintf('Num Images: %d.\nBlock Size: %d x %d\n',num_images, info.Height,info.Width);

    tiled_image = imtile(crop_file_list, 'BorderSize', 2, 'BackgroundColor', 'b','GridSize',[NaN 5]);
    
    %Adding Scale Bar
    size_block = size(tiled_image);
    tiled_image(((size_block(1)-20): (size_block(1)-18)),15:55,:) = 255;
    tiled_image = insertText(tiled_image,[35, (size_block(1)-10)],'20um','AnchorPoint','center','boxopacity',0,'textcolor','white','FontSize',10);    
    
    %Saving
    imwrite(tiled_image,output_image_name);
    
    fig_tile= figure(1);
    imshow(tiled_image);
    title(string_title);
    print(fig_tile, '-djpeg',output_plot_name, '-r400');   
    close all;
    
    
end