% Function to read binary mask for all nuclei and single channel phenotypes
% and compute all possible phenotypes to save them in binary TIF format.
%INPUT:
% slide_name: name of slide
% input_folder: path to input files
% output_folder: path to output folder to save the phenotype in binary
% format.
% kit_name: Name of Kit

%OUTPUT
% All binary files are saved in TIF format
% Phenotype_count information is saved in mat format for future use.

% %Steps:
% 1) Read the DAPI mask and corresponding 4 single channel positive mask
% 2) Compute the binary mask for all 30 phenotypes. 31 phenotype is DAPI_mask itself
% 3) Generate phenotype names
% 4) Save the binary mask

% All rights reserved, Malay Singh, A*STAR, IMCB-CBA 2020


function read_mask_and_save_phenotypes_mask (slide_name,input_folder,output_folder,kit_name)
    tStart_write = tic;

    fprintf('Slide Name: %s\n',slide_name);
    fprintf('Input Folder: %s\n',input_folder);
    fprintf('Output Folder: %s\n',output_folder);
    fprintf('Kit: %s\n',kit_name);

    %Defining input file names
    switch lower(kit_name)
        case{'pd-l1','pdl1'}
            path_to_binary_tiff = strcat(output_folder,'Prostate_S2_PDL1');
            slideID = strcat(slide_name,'_S2_PDL1_20x');
            input_file_name_channel_1 = strcat(input_folder,'Prostate_S2_PDL1',filesep,slideID,filesep,slideID,'_CD8_positive.tif');
            input_file_name_channel_2 = strcat(input_folder,'Prostate_S2_PDL1',filesep,slideID,filesep,slideID,'_CD68_positive.tif');
            input_file_name_channel_3 = strcat(input_folder,'Prostate_S2_PDL1',filesep,slideID,filesep,slideID,'_PDL1_positive.tif');
            input_file_name_channel_4 = strcat(input_folder,'Prostate_S2_PDL1',filesep,slideID,filesep,slideID,'_panCK-Sox10_positive.tif');
            input_file_name_DAPI = strcat(input_folder,'Prostate_S2_PDL1',filesep,slideID,filesep,slideID,'_All_Nuclei.tif');

        case{'pd-1','pd1'}
            path_to_binary_tiff = strcat(output_folder,'Prostate_S3_PD1');
            slideID = strcat(slide_name,'_S3_PD1_20x');
            input_file_name_channel_1 = strcat(input_folder,'Prostate_S3_PD1',filesep,slideID,filesep,slideID,'_CD45RO_positive.tif');
            input_file_name_channel_2 = strcat(input_folder,'Prostate_S3_PD1',filesep,slideID,filesep,slideID,'_PD1_positive.tif');
            input_file_name_channel_3 = strcat(input_folder,'Prostate_S3_PD1',filesep,slideID,filesep,slideID,'_CD3_positive.tif');
            input_file_name_channel_4 = strcat(input_folder,'Prostate_S3_PD1',filesep,slideID,filesep,slideID,'_panCK-Sox10_positive.tif');
            input_file_name_DAPI = strcat(input_folder,'Prostate_S3_PD1',filesep,slideID,filesep,slideID,'_All_Nuclei.tif');

        case{'t-act','tact'}
            path_to_binary_tiff = strcat(output_folder,'Prostate_S4_Tact');
            slideID = strcat(slide_name,'_S4_Tact_20x');
            input_file_name_channel_1 = strcat(input_folder,'Prostate_S4_Tact',filesep,slideID,filesep,slideID,'_Ki67_positive.tif');
            input_file_name_channel_2 = strcat(input_folder,'Prostate_S4_Tact',filesep,slideID,filesep,slideID,'_Granzyme_B_positive.tif');
            input_file_name_channel_3 = strcat(input_folder,'Prostate_S4_Tact',filesep,slideID,filesep,slideID,'_CD3_positive.tif');
            input_file_name_channel_4 = strcat(input_folder,'Prostate_S4_Tact',filesep,slideID,filesep,slideID,'_panCK-Sox10_positive.tif');
            input_file_name_DAPI = strcat(input_folder,'Prostate_S4_Tact',filesep,slideID,filesep,slideID,'_All_Nuclei.tif');

        otherwise
            fprintf('Kit: %s not defined\n',kit_name);
            return
    end

    %Reading binary images
    DAPI_mask = imread(input_file_name_DAPI);
    binary_channels{1} = imread(input_file_name_channel_1);
    binary_channels{2} = imread(input_file_name_channel_2);
    binary_channels{3} = imread(input_file_name_channel_3);
    binary_channels{4} = imread(input_file_name_channel_4);

    %Computing phenotype binary masks
    [phenotype_name,phenotype_binary_mask, phenotype_count] = compute_phenotype_with_masks(DAPI_mask, binary_channels, kit_name);


    %Saving binary TIFs
    output_folder_path = strcat(path_to_binary_tiff,filesep,slideID); %Slide specific folder
    if(~isfolder(output_folder_path))
        mkdir(output_folder_path);
    end
    
    output_mat_file_name = [output_folder_path filesep slideID '_phenotype_information.mat'];
    save(output_mat_file_name,'slideID','phenotype_name','phenotype_count','-v7.3');

    fprintf('Phenotype and names saved to:\n%s\n',output_mat_file_name);

    fprintf('Writing to Binary Phenotype TIFs:\n');

    for phenotype_index = 1:length(phenotype_name)
        output_tif_file_name = [output_folder_path filesep slideID '_',phenotype_name{phenotype_index},'.tif'];

        fprintf('Writing to Binary TIF:\n %s\n',output_tif_file_name);

        updated_mask = phenotype_binary_mask{phenotype_index};
        mem = whos('updated_mask'); %Checking if we have to use write_big_tiff() or not.
        if(mem.bytes>(2^31-1))
            write_big_tiff(updated_mask,output_tif_file_name,1);
        else
            imwrite(updated_mask, output_tif_file_name) ;
        end
        clear updated_mask;
    end

    tEnd_write = toc(tStart_write);
    fprintf('Time taken to read Nuclei mask, phenotype mask and\n then compute and save individual phenotype binary TIFs:- %d hours %d minutes and %2.2f seconds. \n', floor(tEnd_write/3600),floor(rem(tEnd_write,3600)/60), rem(tEnd_write,60));

end
