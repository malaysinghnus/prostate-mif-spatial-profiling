%QPTIFF 2Channel Writer
% input :
% #Obj: VPIO class Object
% #New_im_size: New image Size ( locked to 2 channel atm) New_im_size = 2 ;
% #outputpathname: output path to the new created Qtiff image
% #maskimagepath: Path to the User created processed tiff image ( high resolution)
% #Cindex: index of the Corresponding Channel to bind the image with
% #Cname: name of the user defined processed channel ( e.g: Mask_DAPI or
% Processed_CD68 etc etc )
% all rights reserved, Laurent Gole, A*STAR, IMCB-CBA 2019

function write_new_QPTIF(Obj,New_im_size,outputpathname,maskimagepath,Cindex,Cname)
    %% QPTIFF 2Channel Writer
    % input :
    % # VPIO class Object
    % # New image Size ( locked to 2 channel atm) New_im_size = 2 ;
    % # output path to the new created Qtiff image
    % # Path to the User created processed tiff image ( high resolution)
    % # index of the Corresponding Channel to bind the image with
    % # name of the user defined processed channel ( e.g: Mask_DAPI or
    % Processed_CD68 etc etc )
    % all rights reserved, Laurent Gole, A*STAR, IMCB-CBA 2019


    %  numberof subresolution per file:
    N_sub_res = numel(Obj.Indexes.Channels{1})-1 ;
    % total number of pages for the new image
    New_Ntot = ((N_sub_res+1)*New_im_size) +3 ;
    % define indexes for each images:
    New_idx.Highres = [1:New_im_size] ;
    New_idx.Thumbnail = New_im_size+1 ;
    for i = 1:New_im_size
        New_idx.Channels{i} = [i,  i+New_im_size+1:New_im_size:(N_sub_res+i)*2  ] ;
    end
    New_idx.Overview =New_im_size*(1+N_sub_res)+2 ;
    New_idx.Label = New_idx.Overview+1 ;
    New_idx.Rres = [New_idx.Thumbnail+1:New_idx.Overview-1] ;


    % total number of pages for the orig image:
    Old_Ntot =Obj.MetaData.NumPages;
    % index of the channel we want to keep ?
    Channel_idx = Obj.Indexes.Channels{Cindex} ;
    % always put mask in second position ?
    Replace_idx = Obj.Indexes.Channels{2} ;






    % INSTANTIATE THE NEW QPTIFF TIFF OBJECT :
    nt = Tiff([outputpathname],'w8');
    % instanciating Tiff Object of original image:
    t = Tiff(Obj.Filename) ;
    % REAL WRITING LOOP :
    %FIRST READ THE MASK :
    try FMASK = imread(maskimagepath) ;
        FMASK = rgb2gray(FMASK);
    catch
        FMASK = maskimagepath;
    end  


    for i = 1:New_Ntot
        fprintf("Saving QPTiff at level %d\n",i);
        
    %     i
        nt.currentDirectory ;
        if i>1
            nt.writeDirectory();
        end

        %extract the scan profile information first ;
        if i ==1
            ScanProf = extractBetween(t.getTag('ImageDescription'),'<ScanProfile>','</ScanProfile>','Boundaries','inclusive') ;
            ScanProf = ScanProf{1} ;
        end

        if ismember(i,New_idx.Channels{1})
            t.setDirectory( Obj.Indexes.Channels{Cindex}((New_idx.Channels{1}==i)))
            tmpimg = read(t);
        end

        if ismember(i,New_idx.Channels{2})
            t.setDirectory( Obj.Indexes.Channels{2}((New_idx.Channels{2}==i)))
            % this is were i write in my mask i guess:
            Rfacotr = 1/2.^(find(New_idx.Channels{2}==i)-1) ;
            if max(FMASK(:))==1
                tmpimg = 255.*(imresize(FMASK,( Rfacotr))) ;
            else
                tmpimg = (imresize(FMASK,( Rfacotr))) ;
            end
        end

        if ismember(i,New_idx.Thumbnail)
            t.setDirectory(Obj.Indexes.ThumbIndex)
            tmpimg = read(t);
        end

        if ismember(i,New_idx.Overview)
            t.setDirectory(Obj.Indexes.OverviewIndex)
            tmpimg = read(t);
        end

        if ismember(i,New_idx.Label)
            t.setDirectory(Obj.Indexes.LabelIndex)
            tmpimg = read(t);
        end


        tagstruct = t.getTagNames ;
        % copy all the tags from existing qptiff file to new tiff file
        % apparnetly need to set the photometric tag first
        setTag(nt,'Photometric',t.getTag('Photometric'))
        for k = 1:numel(tagstruct)
            try
                nt.setTag(tagstruct{k}, t.getTag(tagstruct{k}));
            catch
            end
        end

        % insert the scanprofile info inside the first new channel image
        if i ==1
            STR = nt.getTag('ImageDescription');
            STR =     insertBefore(STR,'<ValidationCode>',ScanProf);
            nt.setTag('ImageDescription',STR)
        end

        % do that only if index correspond to channel 1 index ?
        if ismember(i,New_idx.Channels{1})
            STR = nt.getTag('ImageDescription') ;
            STR = replace(STR,Obj.Filters.Name{1},Cname) ;
            nt.setTag('ImageDescription',STR);
        end

        if ismember(i,New_idx.Channels{2})
            STR = nt.getTag('ImageDescription') ;
            STR = replace(STR,Obj.Filters.Name{2},strcat(Cname,'_processed')) ;
            STR =replaceBetween(STR,['<Color>'],['</Color>'],[{'128,128,128'}]) ;
            nt.setTag('ImageDescription',STR);
        end

        nt.currentDirectory;
        if  isa(tmpimg,'uint8')
            nt.write((tmpimg));
        else
            tmpimg = uint8(tmpimg) ;
            nt.write(rgb2gray(tmpimg));
        end

    end

    % close the old and new QPTIFF files
    nt.close()
    t.close()
end