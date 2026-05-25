% VectraPolaris Image Reader for Matlab
% PROPERTIES OF VectraPolarisIO CLASS ARE:
%    #  Filename   % path to the QPtiff file of interest
%    #  Info       % contains all pages metadata
%    #  Indexes    % CONTAINS useful pages indexes
%    #  MetaData   % contains 1st age metadata with ScanProfile
%    #  ImSize     % size of the high resolution image (X and Y)
%    #  ThumbnailImage % extract Thumbnail image
%    #  LabelImage  % extract Label Image
%    #  OverviewImage % overview small fluo image
%    #  Filters     % CONTAINS useful information abt the filters name and page indexes
%    #  Channels_path % output path of the Parextract Function
%    #  Patches_path % output paths for the Patch Generator function
%    #  Analysis_path % output path for the user defined patch apply function
%    #  Output_path % output path for the 2Channel QPTIFF generation
%    #  ScanProfile % ScanProfile Metadata
%    #  ImRange     % Pixel intensity range in the high resolution image (min and max) usually it is [0 255]
% METHODS OF VectraPolarisIO CLASS  are :
%    # PARextract % to extract a highres tif image of a single channel grayscale (optional)
%    # CreateTif  % ( necessary for all Blockprocess function )
%    # patch_generation % save individual Tif Tiles of the images a
% threshold option is possible to extract only tiles that contains
% enough intensity signal
%    # patch_stitcher % (optional ) can put back together into 1 image tiles
% extracted by the patch Generation function
%    # patch_applyfunc %  Apply a function by block ,
% e.g: considering a user define function F such that ImB = F(ImA,Params{})
%    # Gen_2Channel_QPtiff % considering a qptiff and a user created
% Tiff image, this function combined them together into a new QPtiff
% all rights reserved, Laurent Gole, A*STAR, IMCB-CBA 2019
% Addition functions by Malay Singh, A*STAR, IMCB-CMPL 2020

classdef VectraPolarisIO < ImageAdapter
    
    properties
        Filename   % path to the QPtiff file of interest
        Info       % contains all pages metadata
        Indexes    % CONTAINS useful pages indexes
        MetaData   % contains 1st age metadata with ScanProfile
        ImSize     % size of the high resolution image (X and Y)
        ThumbnailImage % extract Thumbnail image
        LabelImage  % extract Label Image
        OverviewImage % overview small fluo image
        Filters     % CONTAINS useful information abt the filters name and page indexes
        Channels_path % output path of the Parextract Function
        Patches_path % output paths for the Patch Generator function
        Analysis_path % output path for the user defined patch apply function
        Output_path % output path for the 2Channel QPTIFF generation
        ScanProfile % ScanProfile Metadata
        ImRange % Pixel intensity range in the high resolution image (min and max) usually it is [0 255]
        Collapsed_path % output paths for the Collapser function in each channel
        Tchannel_Path % output paths for the Collapser function for collapsed channel
    end
    
    methods
        %%
        % *************************************************************************
        % ************************INITIALISATION OF VPIO OBJECT********************
        % *************************************************************************
        function obj        = VectraPolarisIO(filename)
            obj.Filename    = filename;
            obj.Info        = imfinfo(filename);
            
            % *************************************************************************
            % ************************read VectraPolaris metadata**********************
            % *************************************************************************
            % general information:_________________________________________
            SlideID(1) = MextractImageDescriptionInfo( obj.Info  ,1,'SlideID');
            Objective(1) = MextractImageDescriptionInfo( obj.Info  ,2,'Objective');
            AcquisitionSoftware = MextractImageDescriptionInfo( obj.Info  ,1,'AcquisitionSoftware');
            UniqueID = MextractImageDescriptionInfo( obj.Info  ,1,'Identifier') ;
            PixelSizeMicrons = MextractImageDescriptionInfo( obj.Info  ,1,'PixelSizeMicrons') ;
            PixelSizeMicrons = PixelSizeMicrons(1) ;
            Magnification = MextractImageDescriptionInfo( obj.Info  ,1,'Magnification') ;
            Magnification = Magnification(1) ;
            Binning = MextractImageDescriptionInfo( obj.Info  ,1,'Binning') ;
            Binning = Binning(2) ;
            FrameAverageCount = MextractImageDescriptionInfo( obj.Info  ,1,'FrameAverageCount') ;
            AcquisitionDate = obj.Info(1).DateTime ;
            
            %imageTypes and size________________________________
            for m = 1:numel(obj.Info)
                ImageType(m) = MextractImageDescriptionInfo( obj.Info  ,m,'ImageType');
            end
            FresIndex = find(contains(ImageType,'FullResolution')) ;
            RresIndex = find(contains(ImageType,'ReducedResolution')) ;
            ThumbIndex = find(contains(ImageType,'Thumbnail')) ;
            OverviewIndex = find(contains(ImageType,'Overview')) ;
            LabelIndex = find(contains(ImageType,'Label')) ;
            ImageWidth  = unique([obj.Info(FresIndex).Width]);
            ImageHeight  = unique([obj.Info(FresIndex).Height]);
            ImSize = [ImageHeight ImageWidth  3] ;
            %PyramidWidth  = unique([obj.Info(RresIndex).Width]);
            %PyramidHeight = unique([obj.Info(RresIndex).Height]);
            ScanProfile = MextractImageDescriptionInfo(obj.Info,1,'ScanProfile') ;
            
            %filters information:_________________________________
            % only if multiple channels
            for fr = FresIndex
                tmpa = MextractImageDescriptionInfo( obj.Info  ,fr,'Name') ;
                tmpb = MextractImageDescriptionInfo( obj.Info  ,fr,'ExposureTime') ;
                FilterName(fr) =  tmpa(1) ;
                exposureTime(fr) = str2double(tmpb{1})./1000;
                if numel(FresIndex)>1
                    tmpc = MextractImageDescriptionInfo( obj.Info  ,fr,'Color') ;
                    Color{fr} = str2num([strrep(tmpc{1},',',' ')]) ;
                else
                    Color{fr} = [1 1 1] ;
                end
            end
            
            %smallimagesReading:_________________________
            ThumbnailImage = imread(filename,ThumbIndex) ;
            LabelImage = imread(filename,LabelIndex) ;
            OverviewImage = imread(filename,OverviewIndex) ;
            
            %list of all channels :
            Nchannel = numel(FresIndex) ;
            for i = 1:Nchannel
                Channelidx{i} = [FresIndex(i),   RresIndex(i:Nchannel:end)] ;
                
            end
            % store info into obj sturcture:
            obj.ThumbnailImage = ThumbnailImage ;
            obj.LabelImage   =LabelImage  ;
            obj.OverviewImage =OverviewImage ;
            obj.Indexes.HighResolution =  FresIndex ;
            obj.Indexes.RresIndex =  RresIndex ;
            obj.Indexes.ThumbIndex = ThumbIndex ;
            obj.Indexes.OverviewIndex = OverviewIndex ;
            obj.Indexes.LabelIndex = LabelIndex ;
            obj.Indexes.Channels = Channelidx ;
            obj.Filters.Nchannel = Nchannel ;
            obj.MetaData.SlideID = SlideID ;
            obj.MetaData.UniqueID = UniqueID ;
            obj.MetaData.AcquisitionSoftware = AcquisitionSoftware;
            obj.MetaData.AcquisitionDate = AcquisitionDate ;
            obj.MetaData.NumPages = numel(obj.Info);
            %obj.MetaData.Objective = Objective ;
            obj.MetaData.Magnification = Magnification ;
            obj.MetaData.PixelSizeMicrons = PixelSizeMicrons ;
            obj.MetaData.Binning = Binning ;
            obj.MetaData.FrameAverageCount = FrameAverageCount ;
            obj.ScanProfile = ScanProfile ;
            obj.ImSize= ImSize ;
            obj.Filters.Name=   FilterName;
            obj.Filters.exposureTime =   exposureTime ;
            obj.Filters.Color =  Color ;
            obj.Filters.Markers = obj.filter2marker('default',obj.Filters.Name) ;
        end
        
        
        %%
        % *************************************************************************
        % ************************FUNCTIONS DEFINITIONS****************************
        % *************************************************************************
        
        % Fct to create a tif template useful for further blockproc functions******
        % ***return the path of the created tmp file ******************************
        function tmppath = createTif(obj,filesize)
            tmppath = strrep(obj.Filename,'.qptiff','_tmp.tif') ;
            if isfile(tmppath)
                tmpinfo = imfinfo(tmppath) ;
                if tmpinfo.Height==filesize(1) && tmpinfo.Width==filesize(2)
                    disp('tmpfile already exist')
                    return
                end
            end
            % THIS PART ONLY WORK WITH TIF AND NOT WITH BIGTIFF ( EDIT IF
            % NECESSARY)% seems ok anyway ?
            t = Tiff(tmppath, 'w8');
            disp('writing tmp tif image');
            tagstruct.ImageLength = filesize(1);
            tagstruct.ImageWidth = filesize(2);
            tagstruct.Photometric = Tiff.Photometric.MinIsBlack;
            tagstruct.SampleFormat = Tiff.SampleFormat.UInt;
            tagstruct.Compression = Tiff.Compression.None;
            tagstruct.BitsPerSample = 8;
            tagstruct.SamplesPerPixel = 1;
            tagstruct.RowsPerStrip = 160000 ; % why constant ? why not...
            tagstruct.PlanarConfiguration = Tiff.PlanarConfiguration.Chunky;
            tagstruct.Software = 'MATLAB';
            t.setTag(tagstruct);
            %               outFileWriter   = bigTiffWriter(tmp ,obj.ImSize(1),obj.ImSize(2),1024,1024,'uint8')                 ;
            %     fun             = @(bs) bs.data;
            %     blockproc(tmp,[1024 1024],fun,'Useparallel',true,'DisplayWaitbar',false,'Destination',outFileWriter) ;
            %     outFileWriter.close() ;
            t.write(uint8(zeros(filesize(1:2))));
            t.close();
        end
        
        % Fct to create a tif template useful for further blockproc functions******
        % ***return the path of the created tmp file ******************************
        function tmppath = createBigTif(obj,filesize)
            tmppath = strrep(obj.Filename,'.qptiff','_big_tmp.tif') ;
            if isfile(tmppath)
                tmpinfo = imfinfo(tmppath) ;
                if tmpinfo.Height==filesize(1) && tmpinfo.Width==filesize(2)
                    disp('Big tmp file already exist')
                    return
                end
            end
            t = Tiff(tmppath,'w');
            disp('writing big tmp tif image');
            tagstruct.ImageLength =filesize(1);
            tagstruct.ImageWidth =filesize(2);
            
            tagstruct.Photometric = Tiff.Photometric.MinIsBlack;
            tagstruct.BitsPerSample = 1;
            tagstruct.Compression         = Tiff.Compression.CCITTFax3;
            
            tagstruct.SamplesPerPixel = 1;
            tagstruct.TileWidth           = 128;
            tagstruct.TileLength          = 128;
            tagstruct.PlanarConfiguration = Tiff.PlanarConfiguration.Chunky;
            tagstruct.Software = 'MATLAB';
            setTag(t,tagstruct);
            t.write(logical(zeros(filesize(1:2))));
            close(t);
        end
        
        
        %%
        % function that extract and save on DISK a particular Channel
        % return the path of the created Tif image
        function  [SchannelPath,obj] = parextract(obj,ImageFilterIndex,tmppath)
            
            P = strsplit(obj.Filename,filesep) ;
            P{end} = 'Channels' ;
            P = join(P,filesep) ;
            P = P{1} ;
            if ~exist(P,'dir')
                mkdir(P)
            end
            obj.Channels_path{ImageFilterIndex} = [P filesep obj.MetaData.SlideID{1} '_' obj.Filters.Name{ImageFilterIndex} '.tif'] ;
            SchannelPath = obj.Channels_path{ImageFilterIndex} ;
            fun_imread = @(block_struct) block_imread(obj.Filename,block_struct,ImageFilterIndex) ;
            blockproc(tmppath,min(4096,bestblk([obj.ImSize],max(obj.ImSize)./16)),fun_imread,...
                'DisplayWaitbar',false,...
                'UseParallel',true,...
                'Destination',obj.Channels_path{ImageFilterIndex})    ;
        end
        %******************************************************************
        
        %% to extract Tiles from image and save those patches as individual tif file
        % return the path to the folder containing all the tiles
        function [TchannelPath,obj] = patch_generation(obj,ImageFilterIndex,tmppath,patchSize,ImThreshold)
            % set to zero saves all blocks
            %ImThreshold = [0 1[ ;
            P = strsplit(obj.Filename,filesep) ;
            P{end} = 'Patches' ;
            P = join(P,filesep) ;
            P = P{1} ;
            P = [P filesep obj.Filters.Name{ImageFilterIndex}] ;
            if ~exist(P,'dir')
                mkdir(P)
            end
            SlideID = obj.MetaData.SlideID{1};
            obj.Patches_path{ImageFilterIndex} = [P] ;
            TchannelPath =  obj.Patches_path{ImageFilterIndex};
            fun_patch_generator = @(block_struct) block_patchGenerator(obj.Filename,block_struct,ImageFilterIndex,TchannelPath,SlideID,ImThreshold) ;
            blockproc(tmppath,[patchSize(1) patchSize(2)],fun_patch_generator,...
                'PadPartialBlocks',true,'BorderSize',[0 0],...
                'DisplayWaitbar',false,...
                'UseParallel',true...
                )    ;
            
        end
        %******************************************************************
        
        function [obj] = collapsed_patch_sampler(obj,ImageFilterIndex_List,tmppath,patchSize,fraction)
            % set to zero saves all blocks
            %ImThreshold = [0 1[ ;
            P = strsplit(obj.Filename,filesep) ;
            P{end} = 'Collapser' ;
            P = join(P,filesep) ;
            P = P{1} ;
            
            SlideID = obj.MetaData.SlideID{1};
            obj.Collapsed_path = [P] ;
            %             obj.Tchannel_Path =  obj.Patches_path{ImageFilterIndex_List};
            for ImageFilterIndex=ImageFilterIndex_List
                
                P_T = [P filesep obj.Filters.Name{ImageFilterIndex}] ;
                if ~exist(P_T,'dir')
                    mkdir(P_T)
                end
                obj.Analysis_path{ImageFilterIndex} = [P_T ];
            end
            
            
            
            P_T = [P filesep 'Collapser'] ;
            if ~exist(P_T,'dir')
                mkdir(P_T)
            end
            obj.Tchannel_Path = P_T;
            
            fun_patch_generator = @(block_struct) block_collapsed_patch_sampler(obj.Filename,block_struct,ImageFilterIndex_List,obj.Tchannel_Path,obj.Analysis_path, SlideID,fraction) ;
            
            blockproc(tmppath,[patchSize(1) patchSize(2)],fun_patch_generator,...
                'PadPartialBlocks',true,'BorderSize',[0 0],...
                'DisplayWaitbar',false,...
                'UseParallel',true)    ;
            obj.Tchannel_Path = [obj.Tchannel_Path filesep];
        end
        %******************************************************************
        %******************************************************************
        
        function [obj] = collapsed_patch_sampler_non_zero(obj,ImageFilterIndex_List,tmppath,patchSize,fraction)
            % set to zero saves all blocks
            %ImThreshold = [0 1[ ;
            P = strsplit(obj.Filename,filesep) ;
            P{end} = 'Collapser_without_zero' ;
            P = join(P,filesep) ;
            P = P{1} ;
            
            SlideID = obj.MetaData.SlideID{1};
            obj.Collapsed_path = [P] ;
            %             obj.Tchannel_Path =  obj.Patches_path{ImageFilterIndex_List};
            for ImageFilterIndex=ImageFilterIndex_List
                
                P_T = [P filesep obj.Filters.Name{ImageFilterIndex}] ;
                if ~exist(P_T,'dir')
                    mkdir(P_T)
                end
                obj.Analysis_path{ImageFilterIndex} = [P_T ];
            end
            
            
            
            P_T = [P filesep 'Collapser'] ;
            if ~exist(P_T,'dir')
                mkdir(P_T)
            end
            obj.Tchannel_Path = P_T;
            
            fun_patch_generator = @(block_struct) block_collapsed_patch_sampler_non_zero(obj.Filename,block_struct,ImageFilterIndex_List,obj.Tchannel_Path,obj.Analysis_path, SlideID,fraction) ;
            
            blockproc(tmppath,[patchSize(1) patchSize(2)],fun_patch_generator,...
                'PadPartialBlocks',true,'BorderSize',[0 0],...
                'DisplayWaitbar',false,...
                'UseParallel',true)    ;
            obj.Tchannel_Path = [obj.Tchannel_Path filesep];
        end
        
        
        
        %% toget the Tiles from a folder image and stitch them back based on Filename Location
        % return the path to the folder containing all the tiles
        function [patchpath,obj] = patch_stitcher(obj,ImageFilterIndex,tmppath,patchSize)
            P = strsplit(obj.Filename,filesep) ;
            P{end} = 'Patches' ;
            P = join(P,filesep) ;
            patchpath = obj.Patches_path{ImageFilterIndex} ;
            slideID = obj.MetaData.SlideID{1} ;
            
            fun = @(block_struct) block_patchStitcher(patchpath,block_struct,slideID)  ;
            blockproc(tmppath,[patchSize(1) patchSize(2)],fun,...
                'PadPartialBlocks',true,'BorderSize',[0 0],...
                'DisplayWaitbar',false,...
                'UseParallel',true,...
                'Destination',[P{1} filesep  slideID '_' obj.Filters.Name{ImageFilterIndex} '.tif'])    ;
            patchpath = [P{1} filesep  slideID '_' obj.Filters.Name{ImageFilterIndex} '.tif'] ;
        end
        %******************************************************************
        
        
        
        %% PATCH APPLY a user defined function using TIF file destination. May not with BiGTiff output
        % By Laurent Gole        
        function [AchannelPath,obj] = patch_applyfunc(obj,ImageFilterIndex,tmppath,patchSize,fun_handle,parameters,functionName)
            
            P = strsplit(obj.Filename,filesep) ;
            P{end} = ['Analysis_' functionName] ;
            P = [P obj.Filters.Name{ImageFilterIndex} ];
            P = join(P,filesep) ;
            P = P{1} ;
            if ~exist(P,'dir')
                mkdir(P)
            end
            obj.Analysis_path{ImageFilterIndex} = [P filesep obj.MetaData.SlideID{1} '_' obj.Filters.Name{ImageFilterIndex} '.tif'];
            AchannelPath =  obj.Analysis_path{ImageFilterIndex};
            
            parameters.path_to_save = P;
            parameters.SlideID = obj.MetaData.SlideID{1};
            parameters.pathimage = obj.Filename;
            
            fun_patchapply = @(block_struct) block_patchapply(obj.Filename,block_struct,ImageFilterIndex,fun_handle,parameters) ;
            
            blockproc(tmppath,[patchSize(1) patchSize(2)],fun_patchapply,...
                'PadPartialBlocks',true,...
                'BorderSize',[0 0],...
                'DisplayWaitbar',false,....
                'UseParallel',true,...
                'Destination',obj.Analysis_path{ImageFilterIndex});
            
%             % Check following code before commit
%             output_image = blockproc(tmppath,[patchSize(1) patchSize(2)],fun_patchapply,...
%                 'PadPartialBlocks',true,...
%                 'BorderSize',[0 0],...
%                 'DisplayWaitbar',false,....
%                 'UseParallel',true);
%             
%             mem = whos('output_image');
%             if(mem.bytes>(2^31-1))
%                 write_big_tiff(output_image,AchannelPath,1);
%             else
%                 imwrite(output_image, AchannelPath) ;
%             end
%             
%             clear output_image;
             
        end
        %******************************************************************
        
        
        %% PATCH APPLY a user defined function using in memory destination
        % eg: such that ImageOut = function(ImageIn,SomeParameter) ; ImageIn will be the blocks
        function output_image = patch_applyfunc_image(obj,ImageFilterIndex,tmppath,patchSize,fun_handle,parameters,functionName)
            
            P = strsplit(obj.Filename,filesep) ;
            P{end} = ['Analysis_' functionName] ;
            P = [P obj.Filters.Name{ImageFilterIndex} ];
            P = join(P,filesep) ;
            P = P{1} ;
            if ~exist(P,'dir')
                mkdir(P)
            end
            obj.Analysis_path{ImageFilterIndex} = [P filesep obj.MetaData.SlideID{1} '_' obj.Filters.Name{ImageFilterIndex} '.tif'];
            
            parameters.path_to_save = P;
            parameters.SlideID = obj.MetaData.SlideID{1};
            parameters.pathimage = obj.Filename;
            
            fun_patchapply = @(block_struct) block_patchapply(obj.Filename,block_struct,ImageFilterIndex,fun_handle,parameters) ;
            output_image = blockproc(tmppath,[patchSize(1) patchSize(2)],fun_patchapply,...
                'PadPartialBlocks',true,...
                'BorderSize',[0 0],...
                'DisplayWaitbar',false,....
                'UseParallel',true);
        end
        %******************************************************************
        
        %% PATCH APPLY a user defined function
        % eg: such that ImageOut = function(ImageIn,SomeParameter) ; ImageIn will be the blocks
        function [AchannelPath,obj] = patch_applyfunc_collapsed(obj,tmppath,patchSize,fun_handle,parameters,functionName)
            
            P = strsplit(obj.Filename,filesep) ;
            P{end} = ['Analysis_' functionName] ;
            P = [P 'Collapsed' ];
            P = join(P,filesep) ;
            P = P{1} ;
            if ~exist(P,'dir')
                mkdir(P)
            end
            for ImageFilterIndex = 1:obj.Filters.Nchannel
                obj.Analysis_path{ImageFilterIndex} = [P filesep strrep(obj.MetaData.SlideID{1},' ','_') '_collapsed.tif'];
                AchannelPath =  obj.Analysis_path{ImageFilterIndex};
            end
            %             ImagePageIndex =parameters.Index_list(1); % The value is not used. It is a place holder.
            ImagePageIndex =1; % The value is not used. It is a place holder.
            
            parameters.path_to_save = P;
            parameters.SlideID = obj.MetaData.SlideID{1};
            parameters.pathimage = obj.Filename;
            %             parameters.MarkerList = obj.MarkerList;
            
            fun_patchapply = @(block_struct) block_patchapply(obj.Filename,block_struct,ImagePageIndex,fun_handle,parameters) ;
            blockproc(tmppath,[patchSize(1) patchSize(2)],fun_patchapply,...
                'PadPartialBlocks',true,...
                'BorderSize',[0 0],...
                'DisplayWaitbar',false,....
                'UseParallel',true,...
                'Destination',obj.Analysis_path{ImageFilterIndex});
        end
        %******************************************************************
        
        
        %% Collate all MATLAB files with extracted images
        % eg: such that ImageOut = function(ImageIn,SomeParameter) ; ImageIn will be the blocks
        function [AchannelPath,obj] = collate_extracted_blocks_from_mat_collapsed(obj,tmppath,patchSize,parameters,functionName)
            
            P = strsplit(obj.Filename,filesep) ;
            P{end} = ['Analysis_' functionName] ;
            P = [P 'Collapsed' ];
            P = join(P,filesep) ;
            P = P{1} ;
            %             for ImageFilterIndex = 1:obj.Filters.Nchannel
            %                 obj.Analysis_path{ImageFilterIndex} = [P filesep obj.MetaData.SlideID{1} '_collapsed.tif'];
            %                 AchannelPath =  obj.Analysis_path{ImageFilterIndex};
            %             end
            ImageFilterIndex =1; % The value is not used. It is a place holder.
            
            parameters.path_to_save = P;
            parameters.SlideID = obj.MetaData.SlideID{1};
            parameters.pathimage = obj.Filename;
            
            
            %Now merge all masked_block files
            FolderList= dir(P);
            %Merging the sampled pixels
            fprintf("Merging mat files\n");
            masked_pixel_list = [];
            all_pixel_list = [];
            dapi_pixel_list = [];
            for i= 1:length(FolderList) %Only mat files
                file = string(FolderList(i).name);
                if(contains(file,'masked_image.mat')) %Only mat files for the given channel
                    full_file_path = strcat(P,'\',file);
                    
                    load(full_file_path,'masked_block','all_block','dapi_block');
                    masked_pixel_list= [masked_pixel_list;masked_block(:)];
                    all_pixel_list= [all_pixel_list;all_block(:)];
                    dapi_pixel_list= [dapi_pixel_list;dapi_block(:)];
                    
                    
                end
            end
            
            
            masked_h =histogram(masked_pixel_list, 'BinLimits',[0,255],'BinWidth',1);
            masked_pixel_histogram = masked_h.Values;
            masked_pixel_count = length(masked_pixel_list);
            masked_mean_val = mean(masked_pixel_list);
            masked_mode_val = mode(masked_pixel_list);
            masked_median_val = median(masked_pixel_list);
            masked_std_dev_val = std(double(masked_pixel_list));
            masked_std_err_val = masked_std_dev_val/sqrt(masked_pixel_count);
            
            
            dapi_h =histogram(dapi_pixel_list, 'BinLimits',[0,255],'BinWidth',1);
            dapi_pixel_histogram = dapi_h.Values;
            dapi_pixel_count = length(dapi_pixel_list);
            dapi_mean_val = mean(dapi_pixel_list);
            dapi_mode_val = mode(dapi_pixel_list);
            dapi_median_val = median(dapi_pixel_list);
            dapi_std_dev_val = std(double(dapi_pixel_list));
            dapi_std_err_val = dapi_std_dev_val/sqrt(dapi_pixel_count);
            
            
            all_h =histogram(all_pixel_list, 'BinLimits',[0,255],'BinWidth',1);
            all_pixel_histogram = all_h.Values;
            all_pixel_count = length(all_pixel_list);
            all_mean_val = mean(all_pixel_list);
            all_mode_val = mode(all_pixel_list);
            all_median_val = median(all_pixel_list);
            all_std_dev_val = std(double(all_pixel_list));
            all_std_err_val = all_std_dev_val/sqrt(all_pixel_count);
            
            
            
            close all;
            
            AchannelPath = strcat(P,'\',parameters.SlideID,'_masked_image_statistics.mat');
            save(AchannelPath, ...
                'masked_pixel_histogram','masked_mean_val','masked_mode_val','masked_median_val' , 'masked_std_dev_val','masked_std_err_val','masked_pixel_count',...
                'dapi_pixel_histogram','dapi_mean_val','dapi_mode_val','dapi_median_val' , 'dapi_std_dev_val','dapi_std_err_val','dapi_pixel_count',...
                'all_pixel_histogram','all_mean_val','all_mode_val','all_median_val' , 'all_std_dev_val','all_std_err_val','all_pixel_count',...
                '-v7.3');
        end
        
        
        %******************************************************************
        
        
        
        
        
        %% QPTIF 2CHANNEL GENERATOR (1st channel is original channel of interest(COI) | 2nd channel is processed COI
        %******************************************************************
        function [QPpath,obj] = Gen_2Channel_QPtiff(obj,ImageFilterIndex,New_im_size,maskimagepath,Cindex,Cname,suffix)
            fprintf("Writing to QPTiff\n");
            P = strsplit(obj.Filename,filesep) ;
            P{end} = ['Result_output' suffix] ;
            P = join(P,filesep) ;
            P = P{1} ;
            if ~exist(P,'dir')
                mkdir(P)
            end
            obj.Output_path{ImageFilterIndex} = [P filesep obj.MetaData.SlideID{1} '_' obj.Filters.Name{ImageFilterIndex} '_2channels.qptiff'];
            QPpath =  obj.Output_path{ImageFilterIndex};
            write_new_QPTIF(obj,New_im_size,obj.Output_path{ImageFilterIndex},maskimagepath,Cindex,Cname)
            
            
        end
        
        
        %%
        function MarkerPanel = filter2marker(obj,Stainingkit,filterslist)
            % define the list of antibodies and marker based on the staining kit used:
            %list of Ultivue KITS: Stainingkit=
            %'PD-L1'
            %'PD-1'
            %'T-act'
            %'APC'
            %others
            %list of filters: filters= ( filters list is input from polaris metadata:
            %1 is DAPI
            %2 is FITC
            %3 is Cy3
            %3 is TRITC
            %4 is Texas Red
            %4 is Cy5
            %5 is Cy7
            
            switch lower(Stainingkit)
                case{'pd-l1','pdl1'}
                    MarkerList ={'DNA', 'CD8', 'CD68', 'PD-L1','panCK-SOX10'};
                case{'pd-1','pd1'}
                    MarkerList ={'DNA', 'CD45RO', 'PD-1', 'CD3','panCK-SOX10'};
                case{'apc'}
                    MarkerList ={'DNA', 'CD20', 'CD68-CD163', 'CD11c','MHC_Class_II'};
                case{'t-act','tact'}
                    MarkerList ={'DNA', 'Ki67', 'Granzyme_B', 'CD3','panCK-SOX10'};
                case{'h&e','he'}
                    MarkerList ={'H&E', ' ', ' ', ' ',' '};
                case {'default'}
                    MarkerList ={'Channel_1', 'Channel_2', 'Channel_3', 'Channel_4','Channel_5'};
                otherwise
                    MarkerList ={'DNA', ' ', ' ', ' ',' '};
                    disp('Unknown kit')
            end
            
            for i = 1:numel(filterslist)
                switch lower(filterslist{i})
                    case {'dapi','dapi ultivue'}
                        MarkerPanel{i} = MarkerList{1} ;

                    case {'fitc', 'fitc ultivue', 'cd8 tophat_27','cd45ro tophat_27','cd20 tophat_27','ki67 tophat_27'}
                        MarkerPanel{i} = MarkerList{2} ;

                    case {'tritc','cy3','tritc ultivue','cd68 tophat_27','pd-1 tophat_27','cd68-cd163 tophat_27','granzyme_b tophat_27'}
                        MarkerPanel{i} = MarkerList{3} ;

                    case {'texas red','cy5', 'cy5 ultivue','pd-l1 tophat_27', 'cd3 tophat_27','cd11c tophat_27'}
                        MarkerPanel{i} = MarkerList{4} ;

                    case {'cy7','cy7 ultivue','panck-sox10 tophat_27','mhc_class_ii tophat_27'}
                        MarkerPanel{i} = MarkerList{5} ;
                        
                    case {'he_20x','20x'}
                        MarkerPanel{i} = MarkerList{1} ;
                    
                    otherwise
                        disp('unknown filter')
                        MarkerPanel{i} = ' ' ;
                end
            end
        end
        
        
        
        
        %% MISC  basic FUNCTIONS
        
        % READ FULL IMAGE ( 1 page )
        % read a full channel image must specify index:
        function result = read(obj,ImageFilterIndex)
            result = imread(obj.Filename,'Index',ImageFilterIndex);
        end
        
        % simple resize of an input image
        function result = resize(obj,ImageFilterIndex,resizefactor)
            result = imresize(imread(obj.Filename,'Index',ImageFilterIndex),resizefactor);
        end
        
        function result = readRegion(obj,start,count,ImageFilterIndex)
            result = imread(obj.Filename,'Index',ImageFilterIndex,...
                'Info',obj.Info,'PixelRegion', ...
                {[start(1), start(1) + count(1) - 1], ...
                [start(2), start(2) + count(2) - 1]});
        end
        
        function result = resizeRegion(obj,start,count,ImageFilterIndex)
            result = imread(obj.Filename,'Index',ImageFilterIndex,...
                'Info',obj.Info,'PixelRegion', ...
                {[start(1),step, start(1) + count(1) - 1], ...
                [start(2),step, start(2) + count(2) - 1]});
        end
        
        %%
        % function that extract  range of pixel intesities
        % return the path of the created Tif image
        function  obj = find_range(obj,ImageFilterIndex,tmppath)
            
            P = strsplit(obj.Filename,filesep) ;
            P{end} = 'Channels' ;
            P = join(P,filesep) ;
            P = P{1} ;
            if ~exist(P,'dir')
                mkdir(P)
            end
            
            
            fun_find_range = @(block_struct) block_find_range(obj.Filename,block_struct,ImageFilterIndex,P,obj.MetaData.SlideID{1},obj.Filters.Name{ImageFilterIndex}) ;
            blockproc(tmppath,min(4096,bestblk([obj.ImSize],max(obj.ImSize)./16)),fun_find_range,...
                'DisplayWaitbar',false,'UseParallel',true)    ;
            
            
            %Now merge all range files to save return the range
            FolderList= dir(P);
            %Merging the sampled pixels
            fprintf("Merging mat files\n");
            min_val = 255;
            max_val = 0;
            for i= 1:length(FolderList) %Only mat files
                file = string(FolderList(i).name);
                %
                %                 if(mod(i,1000)==0)
                %                     fprintf("At Channel %s  i=%d/%d\n",obj.Filters.Name{ImageFilterIndex},i,length(FolderList));
                %
                %                 end
                if(and(contains(file,obj.Filters.Name{ImageFilterIndex}), contains(file,'.mat'))) %Only mat files for the given channel
                    full_file_path = strcat(P,'\',file);
                    
                    load(full_file_path,'block_min_val','block_max_val');
                    
                    min_val = min(min_val,block_min_val);
                    max_val = max(max_val,block_max_val);
                end
                
            end
            obj.ImRange{ImageFilterIndex}= [double(min_val),double(max_val)];
        end
        %******************************************************************
        
        % *************************************************************************
        % ******************************CLOSE OBJECT ******************************
        % *************************************************************************
        function close(obj)
            obj.Filename = [] ;
            obj.Info = [] ;
            obj.MetaData = [] ;
            obj.Indexes = [];
            obj.ImSize = [] ;
            obj.Filters= [] ;
            obj.ThumbnailImage = [] ;
            obj.LabelImage = [] ;
            obj.OverviewImage = [] ;
        end        
    end   
end

% *************************************************************************
% ******************************TEMPLATE***********************************
% *************************************************************************
