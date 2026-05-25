%Function to combine Qupath segmentation output tiles into one high
%resolution Image. 
%INPUT
%infolder: Folder containing all output tiles.
%outfolder:Path to save the combined image in TIF format. Images greater
%than 2^31 are returned and not saved to disk.
%imgtype: 1 for logical, 2 for uint8
%colormap: colormap for RGB images. colormap = [1 1 1] ; %For logical
%
%OUTPUT
%image: Combined high resolution image
%output_file_name: Full path to high resolution image in disk.
% Steps:
% 1) Load the tiles one by one.
% 2) Copy the tile information into high resolution image
% 3) Save to disk if <2^31
% 4) Return the variable.

% All rights reserved, Malay Singh and Longjie Li, A*STAR, IMCB-CMPL 2020


function [image,output_file_name ]= combine_tile_to_image(infolder,outfolder,imgtype,colormap)
    if ~strcmp(infolder(end),'\')
        infolder = [infolder '\'];
    end

    if ~strcmp(outfolder(end),'\')
        outfolder = [outfolder '\'];
    end
    
    if(~isfolder(outfolder))
        mkdir(outfolder);
    end
    files = dir(infolder);

    if length(files) == 3

        imginfo = textread([infolder files(3).name],'%s');
        commal = strfind(imginfo{1},',');
        dotl = strfind(imginfo{1},'.');
        image_Width = str2double(imginfo{1}(commal(2)+1:commal(3)-1));
        image_Height = str2double(imginfo{1}(commal(3)+1:end-1));

        if imgtype == 1
            image = false(image_Height,image_Width);
        elseif imgtype == 2
            image = zeros(image_Height,image_Width,'uint8');
        end

        imwrite(image,[outfolder imginfo{1}(1:dotl(1)) 'png']);
        imwrite(image,[outfolder imginfo{1}(1:dotl(1)) 'tiff']);
        save([outfolder imginfo{1}(1:dotl(1)) 'mat'],'image');

        return
    end

    for i = 1:length(files)
        if ~files(i).isdir
            imginfo = files(i).name;
            break
        end
    end

    commal = strfind(imginfo,',');
    bracketl = strfind(imginfo,')');
    dotl = strfind(imginfo,'.');

    image_Width = str2double(imginfo(commal(6)+1:commal(7)-1));
    image_Height = str2double(imginfo(commal(7)+1:bracketl-1));

    image = zeros(image_Height,image_Width,'uint8');


    for i = 1:length(files)

        if (files(i).isdir || strcmp(files(i).name(end-2:end),'txt')||contains(files(i).name,'.db'))
            continue
        end

        blockimg = imread([infolder files(i).name]);

        commaloc = strfind(files(i).name,',');

        Xloc = str2double(files(i).name(commaloc(2)+1:commaloc(3)-1));
        Yloc = str2double(files(i).name(commaloc(3)+1:commaloc(4)-1));
        blockW = str2double(files(i).name(commaloc(4)+1:commaloc(5)-1));
        blockH = str2double(files(i).name(commaloc(5)+1:commaloc(6)-1));

        image(Yloc+1:Yloc+blockH,Xloc+1:Xloc+blockW) = blockimg;

    end
    output_file_name = [outfolder imginfo(1:dotl(1)) 'tiff'];



    if imgtype == 1
        image = logical(image);
        if(image_Height * image_Width < (2^31 ))
            %save(output_file_name, 'image','-v7.3');
            imwrite(image,output_file_name);
        end
        
    elseif imgtype == 2
        if(image_Height * image_Width < 4631040000)
            %save(output_file_name, 'image','-v7.3');
            imwrite(image,output_file_name);
        end
    end
end