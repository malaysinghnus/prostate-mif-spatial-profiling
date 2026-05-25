%Function to write N channel QPTIFF that contains all phenotypes along with original channel information.
%INPUT
%outputpathname: Path to output QPTIFF
%qptiff_name: path to the original QPTIFF. This file is needed to create
%new QPTIFF. All the metadata information is copied from this original
%QPTIFF
%improved_gray_image: List of gray images for channels 1 to 5.
% updated_channel_name: new channel names
%kit_name: Name of kit as  'pd-l1', or 'pd-1' or 'apc' or 't-act'.
%
%OUTPUT
%The N channel QPTIFF is saved to drive at outputpathname

% Steps:
% 1) Load the original Image saved at qptiff_name. Duplicate it for new
% QPTIFF object
% 2) Add the layers in the new object
% 3) Save to outputpathname


% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function write_QPTIFF_after_background_removal(outputpathname, qptiff_name,improved_gray_image,updated_channel_name,kit_name)

    tStart_save_qpttiff = tic;

    VPIO=VectraPolarisIO(qptiff_name);
    VPIO.Filters.Markers = VPIO.filter2marker(kit_name,VPIO.Filters.Name) ;
    New_im_size=VPIO.Filters.Nchannel;


    %Update channel names
    for channel_index=1:VPIO.Filters.Nchannel
        channel_names{channel_index} =        updated_channel_name{channel_index};
        CNAME{channel_index} =      updated_channel_name{channel_index};

    end

    %     for k=(VPIO.Filters.Nchannel+1):New_im_size
    %         CNAME{k} = updated_channel_name{k-VPIO.Filters.Nchannel};
    %     end

    %
    %     % Colormap Definition
    Col = round(255.*[0 0 1 ; 0 1 0 ; 1 1 0 ;1 0 0 ; 0 1 1]); % Blue, Green, Yellow, Red, Cyan; Ultivue kit color
    for k = 1:New_im_size
        CCOLOR{k} =  [{ strcat(num2str(Col(k,1)),',',num2str(Col(k,2)),',',num2str(Col(k,3))  )} ] ;
    end

    Obj = VPIO;



    %  numberof subresolution per file:
    N_sub_res = numel(Obj.Indexes.Channels{1})-1 ;
    % total number of pages for the new image
    New_Ntot = ((N_sub_res+1)*New_im_size) +3 ;
    % define indexes for each images:
    New_idx.Highres = [1:New_im_size] ;
    New_idx.Thumbnail = New_im_size+1 ;
    for j = 1:New_im_size
        New_idx.Channels{j} = [j,  j+New_im_size+1:New_im_size:((N_sub_res+1)*(New_im_size))+j ] ;
    end
    New_idx.Overview =New_im_size*(1+N_sub_res)+2 ;
    New_idx.Label = New_idx.Overview+1 ;
    New_idx.Rres = [New_idx.Thumbnail+1:New_idx.Overview-1] ;

    %
    %     % total number of pages for the orig image:
    %     Old_Ntot =Obj.MetaData.NumPages;
    %     % index of the channel we want to keep ?
    %     Channel_idx = 0;
    %     % always put mask in second position ? all
    %     Replace_idx = Obj.Indexes.Channels{2} ;
    %
    %

    % INSTANTIATE THE NEW QPTIFF TIFF OBJECT :
    nt = Tiff([outputpathname],'w8');
    % instanciating Tiff Object of original image:
    t = Tiff(Obj.Filename) ;
    % REAL WRITING LOOP :
    %FIRST READ THE MASK :


    k = 1 ;
    for j = 1:New_Ntot
        fprintf("Saving QPTiff at level %d/%d\n",j,New_Ntot);
        nt.currentDirectory ;
        if j>1
            nt.writeDirectory();
        end

        %extract the scan profile information first ;
        if j ==1
            ScanProf = extractBetween(t.getTag('ImageDescription'),'<ScanProfile>','</ScanProfile>','Boundaries','inclusive') ;
            try ScanProf = ScanProf{1} ;
            catch
                ScanProf = '' ;
            end
        end

        % find the current K it s working on :
        Cdex= [] ;
        for kk = 1:New_im_size
            Cdex(kk)=ismember(j,[New_idx.Channels{kk}]) ;
        end
        k = find(Cdex==1) ;



        if ismember(j,[New_idx.Channels{:}])

            switch   lower(kit_name)
                case {'he','h&e'} %HE Image
                    TmpIndex = Obj.Indexes.Channels{1}((New_idx.Channels{k}==j)) ;
                otherwise % Mulitplex Image
                    % always take FITC channel of existing image as template ???
                    % lets use channel 2 ftm ....
                    TmpIndex = Obj.Indexes.Channels{2}((New_idx.Channels{k}==j)) ;
            end
            t.setDirectory(TmpIndex);

            if(k<=VPIO.Filters.Nchannel)
                %                 IMG{k}= improved_gray_image{k-VPIO.Filters.Nchannel};
                %                 fprintf('Accessing Phenotype at index %d, name: %s \n' , k-VPIO.Filters.Nchannel, cell2mat(updated_channel_name(k-VPIO.Filters.Nchannel)));
                %             else
                %                 IDX = VPIO.Indexes.Channels{k}(1);
                %                 fprintf('Reading QPTIFF at index: %d for channel id: %d name: %s \n' ,IDX, k,channel_names{k});
                %                 IMG{k} = VPIO.read(IDX);
                IMG{k}= improved_gray_image{k};
                fprintf('Accessing  improved grayscale  channel id: %d name: %s \n' , k,channel_names{k});

               
            end

            % this is were i write in my mask i guess:
            Rfacotr = 1/2.^(find(New_idx.Channels{k}==j)-1) ;
            if max( IMG{k}(:))==1
                tmpimg = 255.*(imresize(IMG{k},( Rfacotr))) ;
            else
                tmpimg = (imresize(IMG{k},( Rfacotr))) ;
            end
        end

        if ismember(j,New_idx.Thumbnail)
            t.setDirectory(Obj.Indexes.ThumbIndex)
            tmpimg = read(t);
        end
        if ismember(j,New_idx.Overview)
            t.setDirectory(Obj.Indexes.OverviewIndex)
            tmpimg = read(t);
        end
        if ismember(j,New_idx.Label)
            t.setDirectory(Obj.Indexes.LabelIndex)
            tmpimg = read(t);
        end

        % FOR THE METADATA WRITINGS
        tagstruct = t.getTagNames ;
        % copy all the tags from existing qptiff file to new tiff file
        % apparnetly need to set the photometric tag first
        setTag(nt,'Photometric',t.getTag('Photometric'))
        for ts = 1:numel(tagstruct)
            try
                nt.setTag(tagstruct{ts}, t.getTag(tagstruct{ts}));
            catch
            end
        end

        % insert the scanprofile info inside the first new channel image
        if j ==1
            STR = nt.getTag('ImageDescription');
            STR =     insertBefore(STR,'<ValidationCode>',ScanProf);
            nt.setTag('ImageDescription',STR)
        end

        if ismember(j,[New_idx.Channels{:}])
            STR = nt.getTag('ImageDescription') ;
            STR =replaceBetween(STR,['<Name>'],['</Name>'],CNAME{k}) ;
            STR =replaceBetween(STR,['<Color>'],['</Color>'],CCOLOR{k}) ;
            nt.setTag('ImageDescription',STR);
        end

        nt.currentDirectory;
        if  isa(tmpimg,'uint8')
            nt.write(tmpimg);
        else
            tmpimg = uint8(tmpimg) ;
            nt.write(tmpimg);
        end
    end
    % close the old and new QPTIFF files
    nt.close();
    t.close();
    tEnd_region_prop = toc(tStart_save_qpttiff);
    fprintf('Time taken to save QPTIFF with all improved grayscale %d hours %d minutes and %2.2f seconds \n', floor(tEnd_region_prop/3600),floor(rem(tEnd_region_prop,3600)/60), rem(tEnd_region_prop,60));
end