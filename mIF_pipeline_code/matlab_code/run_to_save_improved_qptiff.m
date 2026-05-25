%Function to do background removal and save qptiff
%INPUT
% min_index and max_index: Range of the slides to be processed
% root_folder: folder will all the working data
%batch_id: Batch ID for the data
% function_params: background removal method params
%OUTPUT
% Features are saved to location same as original qptiff.

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function run_to_save_improved_qptiff(min_index,max_index,root_folder,batch_id,function_params)
    close all;

    tStart = tic;

    switch batch_id
        case {1,2}
            fprintf("Batch ID: %d\n",batch_id);
            folder_path = [root_folder 'global_nuclei_mask_Nov_2019'];
            out_folder_path_watershed = [root_folder  'global_nuclei_mask_watershed_Nov_2019'];
            out_folder_path_combined = [root_folder 'global_nuclei_mask_combined_Nov_2019'];
        case 3
            fprintf("Batch ID: %d\n",batch_id);
            folder_path = [root_folder 'global_nuclei_mask_July_2020'];
            out_folder_path_watershed = [root_folder  'global_nuclei_mask_watershed_July_2020'];
            out_folder_path_combined = [root_folder 'global_nuclei_mask_combined_July_2020'];
        otherwise
            fprintf("Batch ID not defined. Exiting\n");
            return;
    end


    path_list = dir(folder_path);
    % save_qptiff = false;
    % save_binary_tif = false;

    path_list_table = struct2table(path_list);
    name_list = table2array(path_list_table(1:end,1));

    %     pattern = ["1023_17","3703_16","960_18","P7775_A17","P8720_A11","P7884_A16"];
    pattern = ["1023_17_S2_PDL1","3703_16_S2_PDL1","960_18_S2_PDL1","P7775_A17_S2_PDL1","P9734_A17_S2_PDL1","P8364_A12_S2_PDL1"];

    all_index = 1:length(path_list);
    index_list =  all_index(contains(name_list(:),pattern));
    max_index = max(index_list);



    for index=index_list %min_index:max_index %index_list  %min_index:max_index %index_list%min_index:max_index %length(path_list)
        infolder_from_qupath = strcat(path_list(index).folder,filesep,path_list(index).name);

        if(isfolder(infolder_from_qupath))

            tStart_iter = tic;

            outfolder_watershed = strcat(out_folder_path_watershed,filesep,path_list(index).name);
            outfolder_tile_combined=strcat(out_folder_path_combined,filesep,path_list(index).name);

            fprintf('In Folder :  %s  index=%d/%d\n', infolder_from_qupath,index,min(max_index,length(path_list)));
            fprintf('Out Watershed Folder :  %s \n',outfolder_watershed);
            fprintf('Out Combined Folder :  %s \n',outfolder_tile_combined);


            switch batch_id
                case {1,2}
                    fprintf("Batch ID: %d\n",batch_id);
                    if(contains(outfolder_tile_combined,'PDL1'))
                        %                 threshold_list = [20,7,13,11,16]; %As per manual observation with both PDFs using all images and merged pdf
                        threshold_list = [20,16,18,7,16]; %As per manual observation with both PDFs using all images and merged pdf
                        kit_name = 'pd-l1';
                        qptiff_folder_path =[root_folder  'Prostate_S2_PDL1_Nov_2019\'];

                    end
                    if(contains(outfolder_tile_combined,'PD1'))
                        %                 threshold_list = [20,6,4,10,20]; %As per manual observation with both PDFs using all images and merged pdf
                        threshold_list = [20,20,10,5,16]; %As per manual observation with both PDFs using all images and merged pdf
                        kit_name = 'pd-1';
                        qptiff_folder_path =[root_folder  'Prostate_S3_PD1_Nov_2019\'];
                    end

                    if(contains(outfolder_tile_combined,'Tact'))
                        %                 threshold_list = [20,25,8,10,16]; %As per manual observation with both PDFs using all images and merged pdf
                        threshold_list = [20,26,18,5,12]; %As per manual observation with both PDFs using all images and merged pdf
                        kit_name = 't-act';
                        qptiff_folder_path =[root_folder  'Prostate_S4_Tact_Nov_2019\'];
                    end
                case 3
                    fprintf("Batch ID: %d\n",batch_id);

                    if(contains(outfolder_tile_combined,'PDL1'))
                        threshold_list = [20,10,10,4,12]; %As per manual observation with both PDFs using all images and merged pdf
                        kit_name = 'pd-l1';
                        qptiff_folder_path =[root_folder  'Prostate_S2_PDL1_July_2020\'];

                    end
                    if(contains(outfolder_tile_combined,'PD1'))
                        threshold_list = [20,13,3,7,8]; %As per manual observation with both PDFs using all images and merged pdf
                        kit_name = 'pd-1';
                        qptiff_folder_path =[root_folder  'Prostate_S3_PD1_July_2020\'];
                    end

                    if(contains(outfolder_tile_combined,'Tact'))
                        threshold_list = [20,23,16,2,19]; %As per manual observation with both PDFs using all images and merged pdf
                        kit_name = 't-act';
                        qptiff_folder_path =[root_folder  'Prostate_S4_Tact_July_2020\'];
                    end
                otherwise
                    fprintf("Batch ID not defined. Exiting\n");
                    return;
            end

            path_to_qptiff = strcat(qptiff_folder_path, path_list(index).name,filesep);
            slideID = path_list(index).name;


            outputpathname = [path_to_qptiff filesep 'output' filesep slideID '_qupath_improved.qptiff'];


            if(~isfile(outputpathname))
                clear improved_gray_image updated_channel_name
                tStart_load = tic;
                fprintf('Running background removal\n');

                MagnificationIndex =1;
                fprintf('Reading QPTIFF with %s kit in folder:\n%s\n' , kit_name, path_to_qptiff);
                imds = imageDatastore(path_to_qptiff,'FileExtensions', {'.qptiff'}) ;


                qptiff_name =imds.Files{1};

                fprintf('QPTIFF Name  %s\n' , qptiff_name);

                VPIO = VectraPolarisIO(qptiff_name) ;
                VPIO.Filters.Markers = VPIO.filter2marker(kit_name,VPIO.Filters.Name) ;

                %DAPI
                channel_index =1;
                IDX = VPIO.Indexes.Channels{channel_index}(MagnificationIndex);
                channel_names{channel_index} = VPIO.Filters.Markers{channel_index};
                updated_channel_name{channel_index} ='DAPI'; %channel_names{channel_index};

                fprintf('Reading QPTIFF at index: %d for channel id: %d name: %s \n' ,IDX, channel_index,channel_names{channel_index});
                improved_gray_image{channel_index}=VPIO.read(IDX);

                tmppath = VPIO.createTif(VPIO.ImSize) ;

                for channel_index=2:VPIO.Filters.Nchannel-1

                    IDX = VPIO.Indexes.Channels{channel_index}(MagnificationIndex);
                    channel_names{channel_index} = VPIO.Filters.Markers{channel_index};
                    updated_channel_name{channel_index} = char(strcat(channel_names{channel_index},32,function_params.type));

                    fprintf('Reading QPTIFF at index: %d for channel id: %d name: %s \n' ,IDX, channel_index,channel_names{channel_index});

                    tStart_removal = tic;
                    block_patch_size = [1024 1024] ; %By LG

                    if(contains(function_params.type,'tophat'))

                        [AppliedFPath,VPIO] = VPIO.patch_applyfunc(IDX,tmppath,block_patch_size,@remove_background,function_params,'Background_Removal_Top_Hat');

                    end
                    if(contains(function_params.type,'adaptive'))

                        [AppliedFPath,VPIO] = VPIO.patch_applyfunc(IDX,tmppath,block_patch_size,@remove_background,function_params,'Background_Removal');
                    end
                    improved_gray_image{channel_index} =  imread(AppliedFPath);

                    tEnd_removal = toc(tStart_removal);
                    fprintf('Time taken  for background removal in one channel is %d hours %d minutes and %2.2f seconds for slides. \n', floor(tEnd_removal/3600),floor(rem(tEnd_removal,3600)/60), rem(tEnd_removal,60));
                end
                
                
                %panCK
                channel_index =VPIO.Filters.Nchannel;
                IDX = VPIO.Indexes.Channels{channel_index}(MagnificationIndex);
                channel_names{channel_index} = VPIO.Filters.Markers{channel_index};
                updated_channel_name{channel_index} ='panCK'; %channel_names{channel_index};

                fprintf('Reading QPTIFF at index: %d for channel id: %d name: %s \n' ,IDX, channel_index,channel_names{channel_index});
                improved_gray_image{channel_index}=VPIO.read(IDX);

                write_QPTIFF_after_background_removal(outputpathname, qptiff_name, improved_gray_image, updated_channel_name, kit_name);
                clear improved_gray_image;

                tEnd_load= toc(tStart_load);
                fprintf('Time taken to do background removal and save qptiff  %d hours %d minutes and %2.2f seconds\n', floor(tEnd_load/3600),floor(rem(tEnd_load,3600)/60), rem(tEnd_load,60));

            else
                fprintf('Background removal already done\n');

            end
        end

        tEnd_iter_full = toc(tStart_iter);
        fprintf('Time taken for one image is %d hours %d minutes and %2.2f seconds for slide %s\n\n', floor(tEnd_iter_full/3600),floor(rem(tEnd_iter_full,3600)/60), rem(tEnd_iter_full,60),qptiff_name);
        %     clear nuclei_Measurements DAPI_mask;

    end

    tEnd = toc(tStart);
    fprintf('Qupath feature computation done for all images %d hours %d minutes and %2.2f seconds for slides.\n', floor(tEnd/3600),floor(rem(tEnd,3600)/60), rem(tEnd,60));

end
