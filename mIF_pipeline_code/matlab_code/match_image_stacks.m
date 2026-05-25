%Function to match the image stacks using histograms
%INPUT
% path_batch_ref_prefix: reference batch path
% path_batch_to_match_prefix: batch to match path
% path_batch_matched_prefix: path to save the matched images
% channel_list: List of channels
% kit_folder: name of folder
% batch_ref_name: Name of reference batch
% batch_to_match_name: Name of batch to be matched.
%OUTPUT
% Data is stored in as per "path_batch_matched_prefix"

% Steps:
% 1)Read reference batch
% 2)Read batch to match
% 3)Remove background 
% 4)Save matched and improved image with histograms

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020
function match_image_stacks(path_batch_ref_prefix,path_batch_to_match_prefix, path_batch_matched_prefix,channel_list,kit_folder,batch_ref_name, batch_to_match_name)

    tStart_all =tic;
    function_params.type='tophat';
    function_params.disk_radius=27;
    function_params.smooth=2;



    for channel_index = 1:length(channel_list)
        tStart_iter =tic;

        path_batch_to_match = char( strcat(path_batch_to_match_prefix,char(kit_folder), filesep, channel_list(channel_index),filesep));
        path_batch_ref  = char(strcat(path_batch_ref_prefix, char(kit_folder), filesep, channel_list(channel_index),filesep));
        path_batch_matched = char( strcat(path_batch_matched_prefix,char(kit_folder), filesep, channel_list(channel_index),filesep));

        if(~isfolder(path_batch_matched))
            mkdir(path_batch_matched);
        end

        path_list = dir([path_batch_to_match '*.tif']);


        for index =1:length(path_list)
            file_name = strcat(path_batch_to_match,path_list(index).name);
            fprintf('Reading: %s\n',path_list(index).name);
            images_2D{index} = imread(file_name);
            D_batch_to_match(:,:,index) = images_2D{index};

            list_path_batch_matched{index} = strcat(path_batch_matched,path_list(index).name);
            list_path_batch_matched_fig{index} = strcat(path_batch_matched,extractBefore(path_list(index).name,'.tif'),'_fig.jpg');
            list_path_batch_matched_improved{index} = strcat(path_batch_matched,extractBefore(path_list(index).name,'.tif'),'_improved.tif');
            fprintf('Will save to : %s\n',char(list_path_batch_matched{index}));

        end

        clear images_2D path_list;




        path_list = dir([path_batch_ref '*.tif']);


        for index =1:length(path_list)
            file_name = strcat(path_batch_ref,path_list(index).name);
            fprintf('Reading: %s\n',path_list(index).name);
            images_2D{index} = imread(file_name);
            D_batch_ref(:,:,index) = images_2D{index};
        end

        clear images_2D path_list;



        D_matched = imhistmatchn(D_batch_to_match,D_batch_ref);



        for index =1:length(list_path_batch_matched)

            image_to_save = D_matched(:,:,index);
            image_original = D_batch_to_match(:,:,index);

            image_to_save_improved = remove_background(image_to_save,function_params);
            image_original_improved = remove_background(image_original,function_params);


            close all;
            fig= figure(1);
            subplot(2,5,1);
            imshow(image_original); title('Original');
            subplot(2,5,2);
            imshow(imadjust(image_original)); title('imadjust() Original');
            subplot(2,5,3);
            histogram(image_original,'BinLimits',[0 255],'BinWidth',1);
            min_image = min(image_original(:));
            max_image = max(image_original(:));
            mean_image = mean(image_original(:));
            %             title(strcat('Original Histogram,[',num2str(min_image,'%d'),',',num2str(max_image,'%d'),'], Mean:',32,num2str(mean_image,'%1.2f')));
            title({'Original Histogram';strcat('[',num2str(min_image,'%d'),',',num2str(max_image,'%d'),'], Mean:',32,num2str(mean_image,'%1.2f'))});
            xlabel('Pixel Intensity');
            ylabel('Count');

            subplot(2,5,4);
            %             imshow(histeq(image_original_improved)); title('histeq() Original after background removal');
            imshow(imadjust(image_original_improved)); title({'imadjust()';' Original after background removal'});

            subplot(2,5,5);
            histogram(image_original_improved,'BinLimits',[0 255],'BinWidth',1);
            min_image = min(image_original_improved(:));
            max_image = max(image_original_improved(:));
            mean_image = mean(image_original_improved(:));
            %             title(strcat('Original after background removal Histogram,[',num2str(min_image,'%d'),',',num2str(max_image,'%d'),'], Mean:',32,num2str(mean_image,'%1.2f')));
            title({'Original after background removal Histogram';strcat('[',num2str(min_image,'%d'),',',num2str(max_image,'%d'),'], Mean:',32,num2str(mean_image,'%1.2f'))});
            xlabel('Pixel Intensity');
            ylabel('Count');

            subplot(2,5,6);
            imshow(image_to_save); title('Matched Image');
            subplot(2,5,7);
            imshow(imadjust(image_to_save)); title('imadjust() Matched Image');
            subplot(2,5,8);
            histogram(image_to_save,'BinLimits',[0 255],'BinWidth',1);
            title('Matched Image Histogram');
            min_image = min(image_to_save(:));
            max_image = max(image_to_save(:));
            mean_image = mean(image_to_save(:));
            %             title(strcat('Matched Image  Histogram,[',num2str(min_image,'%d'),',',num2str(max_image,'%d'),'], Mean:',32,num2str(mean_image,'%1.2f')));
            title({'Matched Image  Histogram';strcat('[',num2str(min_image,'%d'),',',num2str(max_image,'%d'),'], Mean:',32,num2str(mean_image,'%1.2f'))});
            xlabel('Pixel Intensity');
            ylabel('Count');


            subplot(2,5,9);
            %             imshow(histeq(image_to_save_improved)); title('histeq() Matched Image after background removal');
            imshow(imadjust(image_to_save_improved)); title({'imadjust() ';'Matched Image after background removal'});

            subplot(2,5,10);
            histogram(image_to_save_improved,'BinLimits',[0 255],'BinWidth',1);
            min_image = min(image_to_save_improved(:));
            max_image = max(image_to_save_improved(:));
            mean_image = mean(image_to_save_improved(:));
            %             title(strcat('Matched Image after background removal Histogram,[',num2str(min_image,'%d'),',',num2str(max_image,'%d'),'], Mean:',32,num2str(mean_image,'%1.2f')));
            title({'Matched Image after background removal Histogram';strcat('[',num2str(min_image,'%d'),',',num2str(max_image,'%d'),'], Mean:',32,num2str(mean_image,'%1.2f'))});
            xlabel('Pixel Intensity');
            ylabel('Count');



            image_name = strrep(extractAfter(extractBefore(char(list_path_batch_matched_fig{index}),'_fig'),strcat(channel_list(channel_index), filesep)),'_',' ');
            sgtitle({sprintf(' Histogram and image in  %s  matched to %s, channel: %s',batch_to_match_name,batch_ref_name,extractAfter(channel_list(channel_index),'_'));image_name});

            set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
            fprintf('Saving to : %s,\n%s\nand\n %s\n',char(list_path_batch_matched_fig{index}),char(list_path_batch_matched{index}),char(list_path_batch_matched_improved{index}));

            print(fig, '-djpeg', char(list_path_batch_matched_fig{index}), '-r400');
            imwrite(image_to_save,char(list_path_batch_matched{index}));

            imwrite(image_to_save_improved,char(list_path_batch_matched_improved{index}));
            close all;


        end
        close all;
        clear         list_path_batch_matched list_path_batch_matched_fig  list_path_batch_matched_improved


        fig_1=figure(1);
        montage(D_batch_ref,'DisplayRange',[])
        title(sprintf('%s data as reference, channel: %s',batch_ref_name,extractAfter(channel_list(channel_index),'_')));
        set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
        output_fig_path = strcat(path_batch_matched_prefix,char(kit_folder), filesep, channel_list(channel_index),'_ref_image_montage.jpg');
        print(fig_1, '-djpeg',output_fig_path, '-r400');

        fig_2=figure(2);
        montage(D_batch_to_match,'DisplayRange',[])
        title(sprintf('%s data to be matched, channel: %s',batch_to_match_name,extractAfter(channel_list(channel_index),'_')));
        set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
        output_fig_path = strcat(path_batch_matched_prefix,char(kit_folder), filesep, channel_list(channel_index),'_to_match_image_montage.jpg');
        print(fig_2, '-djpeg',output_fig_path, '-r400');

        fig_3= figure(3);
        montage(D_matched,'DisplayRange',[])
        title(sprintf('%s data matched to %s, channel: %s',batch_to_match_name,batch_ref_name,extractAfter(channel_list(channel_index),'_')));
        set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
        output_fig_path = strcat(path_batch_matched_prefix,char(kit_folder), filesep, channel_list(channel_index),'_matched_image_montage.jpg');
        print(fig_3, '-djpeg',output_fig_path, '-r400');



        close all;

        tEnd_iter = toc(tStart_iter);
        fprintf('Time taken for saving and plotting is %s (hh:mm:ss).\n',convert_tic_to_time(tEnd_iter));
    end
    tEnd_all = toc(tStart_all);
    fprintf('This Stack time taken for saving and plotting is %s (hh:mm:ss).\n', convert_tic_to_time(tEnd_all));

end
