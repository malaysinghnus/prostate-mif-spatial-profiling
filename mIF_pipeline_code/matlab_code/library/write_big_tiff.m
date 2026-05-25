%Function to write big TIFF files
%INPUT
% image: image to save
% dest_filename: path to save the image
% number_of_channel: number of channels in the image. 1 or 3
%OUTPUT
%The images is saved to dest_filename

% All rights reserved, Laurent Gole,Xinmi Huo,Malay Singh A*STAR, IMCB-CMPL 2020

function write_big_tiff(image, dest_filename,number_of_channel)

    t = Tiff(dest_filename,'w');


    tagstruct.ImageLength = size(image,1);
    tagstruct.ImageWidth = size(image,2);
    if number_of_channel==1
        tagstruct.Photometric = Tiff.Photometric.MinIsBlack;
        tagstruct.BitsPerSample = 1;
        tagstruct.Compression         = Tiff.Compression.CCITTFax3;
    else
        tagstruct.Photometric   = Tiff.Photometric.RGB;
        tagstruct.BitsPerSample = 8;
        tagstruct.Compression   = Tiff.Compression.JPEG;
    end

    tagstruct.SamplesPerPixel = number_of_channel;
    tagstruct.TileWidth       = 128;
    tagstruct.TileLength      = 128;
    tagstruct.PlanarConfiguration = Tiff.PlanarConfiguration.Chunky;
    tagstruct.Software = 'MATLAB';
    setTag(t,tagstruct);
    write(t,image);
    close(t);
end
